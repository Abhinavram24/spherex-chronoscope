from __future__ import annotations

from pathlib import Path
from typing import Any
import hashlib
import io

import httpx
import numpy as np
from astropy.io.votable import parse_single_table

from app.benchmark_generator import (
    ensure_benchmark_target_fits,
    ensure_custom_patch_fits,
)
from app.config import (
    get_cache_dir,
    get_collections,
    get_targets,
    load_config,
)
from app.fits_processor import (
    AlignedEpochCube,
    build_target_wcs,
    load_and_align_mef_epoch,
)


def _safe_col(row: Any, colnames: list[str], name: str, default: str = "") -> str:
    if name not in colnames:
        return default
    try:
        val = row[name]
        if val is None or np.ma.is_masked(val):
            return default
        if isinstance(val, bytes):
            return val.decode("utf-8", errors="ignore")
        return str(val)
    except Exception:
        return default


def _find_nearest_benchmark_target(ra_deg: float, dec_deg: float, max_sep_deg: float = 0.25) -> dict[str, Any] | None:
    cos_dec = max(np.cos(np.deg2rad(dec_deg)), 0.1)
    best_target = None
    best_sep = max_sep_deg
    for t in get_targets():
        dra = (float(t["ra_deg"]) - ra_deg) * cos_dec
        ddec = float(t["dec_deg"]) - dec_deg
        sep = float(np.hypot(dra, ddec))
        if sep <= best_sep:
            best_sep = sep
            best_target = t
    return best_target


def _resolve_fits_download_url(client: httpx.Client, access_url: str, access_format: str) -> str | None:
    fmt = (access_format or "").lower()
    if "datalink" in fmt:
        try:
            dl_resp = client.get(access_url)
            if dl_resp.status_code != 200:
                return None
            dl_tbl = parse_single_table(io.BytesIO(dl_resp.content)).to_table()
            cols = list(dl_tbl.colnames)
            for row in dl_tbl:
                semantics = _safe_col(row, cols, "semantics").lower()
                ctype = _safe_col(row, cols, "content_type").lower()
                dl_url = _safe_col(row, cols, "access_url")
                if dl_url and ("#this" in semantics or "cutout" in semantics) and "fits" in ctype:
                    return dl_url
            for row in dl_tbl:
                if "fits" in _safe_col(row, cols, "content_type").lower():
                    return _safe_col(row, cols, "access_url") or None
            return None
        except Exception:
            return None
    return access_url


def _query_live_irsa_collection(
    sia_url: str,
    ra_deg: float,
    dec_deg: float,
    radius_deg: float,
    collection: str,
    epoch_id: str,
    timeout: float,
    max_downloads: int,
) -> tuple[list[Path], dict[str, Any], bool]:
    pos_str = f"CIRCLE {ra_deg:.6f} {dec_deg:.6f} {radius_deg:.5f}"
    log: dict[str, Any] = {
        "epoch_id": epoch_id,
        "collection": collection,
        "sia_endpoint": sia_url,
        "query_pos": pos_str,
        "status": "pending",
        "rows_found": 0,
        "files_downloaded": 0,
    }
    cache_dir = get_cache_dir()
    downloaded_paths: list[Path] = []

    try:
        strict_timeout = httpx.Timeout(timeout, connect=min(timeout, 2.5))
        with httpx.Client(timeout=strict_timeout, follow_redirects=True) as client:
            resp = client.get(
                sia_url,
                params={"POS": pos_str, "COLLECTION": collection},
            )
            resp.raise_for_status()
            tbl = parse_single_table(io.BytesIO(resp.content)).to_table()
            n_rows = len(tbl)
            log["rows_found"] = n_rows
            if n_rows == 0:
                log["status"] = "empty_fallback"
                return [], log, True

            cols = list(tbl.colnames)
            step = max(1, n_rows // max_downloads)
            selected_indices = list(range(0, n_rows, step))[:max_downloads]

            for idx in selected_indices:
                row = tbl[idx]
                raw_url = _safe_col(row, cols, "access_url")
                if not raw_url:
                    continue
                fmt = _safe_col(row, cols, "access_format")
                fits_url = _resolve_fits_download_url(client, raw_url, fmt)
                if not fits_url:
                    continue

                url_hash = hashlib.md5(fits_url.encode()).hexdigest()[:10]
                out_file = cache_dir / f"irsa_{collection}_{epoch_id}_{idx}_{url_hash}.fits"
                if not out_file.exists():
                    f_resp = client.get(fits_url)
                    if f_resp.status_code == 200 and len(f_resp.content) > 2880:
                        out_file.write_bytes(f_resp.content)
                    else:
                        continue
                downloaded_paths.append(out_file)

        log["files_downloaded"] = len(downloaded_paths)
        log["status"] = "live_irsa_ok" if downloaded_paths else "download_empty_fallback"
        return downloaded_paths, log, True
    except (httpx.TimeoutException, httpx.ConnectError, httpx.NetworkError) as exc:
        log["status"] = f"fast_fallback ({type(exc).__name__})"
        log["error"] = str(exc)[:140]
        return [], log, False
    except Exception as exc:
        log["status"] = f"fallback ({type(exc).__name__})"
        log["error"] = str(exc)[:140]
        return [], log, True


def fetch_and_align_epochs(
    ra_deg: float,
    dec_deg: float,
    fov_arcmin: float,
    mode: str = "auto",
) -> tuple[list[AlignedEpochCube], dict[str, Any], list[dict[str, Any]]]:
    cfg = load_config()
    sia_url = str(cfg["irsa"]["sia_url"])
    timeout = min(float(cfg["irsa"]["timeout_seconds"]), 3.5)
    max_dl = int(cfg["irsa"]["max_downloads_per_epoch"])
    pixel_scale = float(cfg["instrument"]["pixel_scale_arcsec"])
    collections = get_collections()

    target_wcs, shape_out = build_target_wcs(ra_deg, dec_deg, fov_arcmin, pixel_scale)
    radius_deg = (fov_arcmin / 60.0) * 0.6

    benchmark_target = _find_nearest_benchmark_target(ra_deg, dec_deg)
    benchmark_map: dict[str, Path] = {}
    custom_map: dict[str, Path] = {}

    if benchmark_target is not None:
        b_paths = ensure_benchmark_target_fits(benchmark_target)
        for ep, p in zip(collections, b_paths):
            benchmark_map[ep["epoch_id"]] = p

    aligned_epochs: list[AlignedEpochCube] = []
    irsa_logs: list[dict[str, Any]] = []
    irsa_reachable = True

    for ep in collections:
        ep_id = ep["epoch_id"]
        coll_name = ep["collection"]
        files_to_load: list[Path] = []
        source_mode = "benchmark_fits"

        if mode in ("auto", "live") and irsa_reachable:
            live_files, log, reachable = _query_live_irsa_collection(
                sia_url=sia_url,
                ra_deg=ra_deg,
                dec_deg=dec_deg,
                radius_deg=radius_deg,
                collection=coll_name,
                epoch_id=ep_id,
                timeout=timeout,
                max_downloads=max_dl,
            )
            irsa_logs.append(log)
            if not reachable:
                irsa_reachable = False
            if live_files:
                files_to_load = live_files
                source_mode = "live_irsa"
        elif mode in ("auto", "live"):
            irsa_logs.append(
                {
                    "epoch_id": ep_id,
                    "collection": coll_name,
                    "sia_endpoint": sia_url,
                    "query_pos": f"CIRCLE {ra_deg:.6f} {dec_deg:.6f} {radius_deg:.5f}",
                    "status": "skipped_host_unreachable",
                    "rows_found": 0,
                    "files_downloaded": 0,
                }
            )
        else:
            irsa_logs.append(
                {
                    "epoch_id": ep_id,
                    "collection": coll_name,
                    "sia_endpoint": sia_url,
                    "query_pos": f"CIRCLE {ra_deg:.6f} {dec_deg:.6f} {radius_deg:.5f}",
                    "status": "skipped_benchmark_mode",
                    "rows_found": 0,
                    "files_downloaded": 0,
                }
            )

        if not files_to_load:
            if ep_id in benchmark_map:
                files_to_load = [benchmark_map[ep_id]]
                source_mode = "benchmark_fits"
            else:
                if not custom_map:
                    for c_ep, c_path in ensure_custom_patch_fits(ra_deg, dec_deg):
                        custom_map[c_ep["epoch_id"]] = c_path
                files_to_load = [custom_map[ep_id]]
                source_mode = "synthetic_fallback"

        aligned = load_and_align_mef_epoch(
            fits_paths=files_to_load,
            epoch_meta=ep,
            target_wcs=target_wcs,
            shape_out=shape_out,
            source_mode=source_mode,
        )
        aligned_epochs.append(aligned)

    grid_info = {
        "wcs": target_wcs,
        "nx": shape_out[1],
        "ny": shape_out[0],
        "pixel_scale_arcsec": pixel_scale,
        "matched_target": benchmark_target,
    }
    return aligned_epochs, grid_info, irsa_logs