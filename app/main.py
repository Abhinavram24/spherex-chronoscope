from __future__ import annotations

from typing import Any
import re

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import FileResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from app.catalog_client import query_gaia_and_wise
from app.config import (
    ROOT_DIR,
    add_or_update_collection,
    get_band_table,
    get_collections,
    get_targets,
    load_config,
    match_target_by_name,
)
from app.fits_processor import (
    build_export_fits_bytes,
    coadd_arrays,
    compute_epoch_subtraction,
    compute_multi_epoch_coadd,
    decode_flags_summary,
    extract_spectrum_at_pixel,
)
from app.irsa_client import fetch_and_align_epochs

STATIC_DIR = ROOT_DIR / "static"

app = FastAPI(
    title="SPHEREx Chronoscope API",
    description="Time-Domain 102-Band Near-Infrared Discovery Engine for NASA Space Apps Planet X & SPHEREx",
    version="1.0.0",
)

app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")


class CollectionCreate(BaseModel):
    epoch_id: str = Field(..., min_length=2, max_length=16)
    collection: str = Field(..., min_length=3, max_length=64)
    label: str = Field(..., min_length=3, max_length=80)
    mjd: float = Field(..., gt=50000.0)
    date_obs: str = Field(..., min_length=8, max_length=32)


def _clean_2d_array(arr: np.ndarray, decimals: int = 4) -> list[list[float | None]]:
    out: list[list[float | None]] = []
    for row in arr:
        out.append([None if not np.isfinite(val) else round(float(val), decimals) for val in row])
    return out


def _clean_int_2d(arr: np.ndarray) -> list[list[int]]:
    return [[int(val) for val in row] for row in arr]


def _parse_single_coord(ra_str: str, dec_str: str) -> SkyCoord:
    r = ra_str.strip()
    d = dec_str.strip()
    is_ra_decimal = bool(re.fullmatch(r"[+-]?\d+(\.\d+)?", r))
    is_dec_decimal = bool(re.fullmatch(r"[+-]?\d+(\.\d+)?", d))
    if is_ra_decimal and is_dec_decimal:
        return SkyCoord(ra=float(r) * u.deg, dec=float(d) * u.deg, frame="icrs")
    if ":" in r or " " in r or "h" in r.lower():
        if "h" in r.lower() or "d" in d.lower():
            return SkyCoord(r, d, frame="icrs")
        return SkyCoord(r, d, unit=(u.hourangle, u.deg), frame="icrs")
    return SkyCoord(r, d, unit=(u.deg, u.deg), frame="icrs")


def resolve_sky_position(
    query: str | None = None,
    ra: str | None = None,
    dec: str | None = None,
) -> tuple[SkyCoord, str | None]:
    if query and query.strip():
        q = query.strip()
        matched = match_target_by_name(q)
        if matched is not None:
            return (
                SkyCoord(ra=float(matched["ra_deg"]) * u.deg, dec=float(matched["dec_deg"]) * u.deg, frame="icrs"),
                matched["name"],
            )
        cleaned = q.replace(",", " ")
        tokens = cleaned.split()
        if len(tokens) == 2:
            try:
                return _parse_single_coord(tokens[0], tokens[1]), None
            except Exception:
                pass
        elif len(tokens) == 6:
            try:
                return _parse_single_coord(" ".join(tokens[:3]), " ".join(tokens[3:])), None
            except Exception:
                pass
        try:
            return SkyCoord.from_name(q), q
        except Exception as exc:
            raise HTTPException(status_code=400, detail=f"Could not resolve target or coordinates '{q}': {exc}")

    if ra is not None and dec is not None and ra.strip() and dec.strip():
        try:
            coord = _parse_single_coord(ra, dec)
            return coord, None
        except Exception as exc:
            raise HTTPException(status_code=400, detail=f"Invalid RA/Dec coordinates ({ra}, {dec}): {exc}")

    default_t = match_target_by_name("WISE 0855") or get_targets()[0]
    return (
        SkyCoord(ra=float(default_t["ra_deg"]) * u.deg, dec=float(default_t["dec_deg"]) * u.deg, frame="icrs"),
        default_t["name"],
    )


@app.get("/")
def serve_index() -> FileResponse:
    return FileResponse(STATIC_DIR / "index.html")


@app.get("/api/health")
def health_check() -> dict[str, Any]:
    return {"status": "ok", "collections": len(get_collections()), "bands": len(get_band_table())}


@app.get("/api/targets")
def list_targets() -> dict[str, Any]:
    return {"targets": get_targets()}


@app.get("/api/collections")
def list_collections() -> dict[str, Any]:
    cfg = load_config()
    return {"collections": get_collections(), "sia_url": cfg["irsa"]["sia_url"]}


@app.post("/api/collections")
def register_collection(payload: CollectionCreate) -> dict[str, Any]:
    updated = add_or_update_collection(payload.model_dump(), persist=True)
    return {"status": "ok", "collections": updated}


@app.get("/api/explore")
def explore_sky_patch(
    query: str | None = Query(default=None),
    ra: str | None = Query(default=None),
    dec: str | None = Query(default=None),
    fov: float = Query(default=5.0, ge=1.0, le=20.0),
    array: str = Query(default="all"),
    mode: str = Query(default="auto"),
    epoch_a: str = Query(default="DR1"),
    epoch_b: str = Query(default="QR3"),
    diff_alpha: float = Query(default=1.0, ge=0.1, le=2.0),
) -> dict[str, Any]:
    coord, resolved_name = resolve_sky_position(query=query, ra=ra, dec=dec)
    ra_deg = float(coord.ra.deg)
    dec_deg = float(coord.dec.deg)

    epochs, grid_info, irsa_logs = fetch_and_align_epochs(
        ra_deg=ra_deg,
        dec_deg=dec_deg,
        fov_arcmin=fov,
        mode=mode,
    )

    coadds: dict[str, dict[str, Any]] = {}
    epoch_payloads: list[dict[str, Any]] = []

    for ep in epochs:
        ca = coadd_arrays(ep, array_selection=array)
        coadds[ep.epoch_id] = ca
        flags_summary = decode_flags_summary(ca["flag_mask"], ep.zodi_2d)

        finite_vals = ca["image"][np.isfinite(ca["image"])]
        p_low = float(np.percentile(finite_vals, 5.0)) if finite_vals.size > 0 else 0.0
        p_high = float(np.percentile(finite_vals, 99.6)) if finite_vals.size > 0 else 1.0

        epoch_payloads.append(
            {
                "epoch_id": ep.epoch_id,
                "label": ep.label,
                "collection": ep.collection,
                "mjd": ep.mjd,
                "date_obs": ep.date_obs,
                "source_mode": ep.source_mode,
                "image": _clean_2d_array(ca["image"]),
                "flag_mask": _clean_int_2d(ca["flag_mask"]),
                "p_low": round(p_low, 4),
                "p_high": round(max(p_high, p_low + 0.05), 4),
                "snr_gain": ca["snr_gain"],
                "flags_summary": flags_summary,
                "header_meta": ep.header_meta,
            }
        )

    id_a = epoch_a if epoch_a in coadds else epochs[0].epoch_id
    id_b = epoch_b if epoch_b in coadds else epochs[-1].epoch_id
    sub_res = compute_epoch_subtraction(coadds[id_a], coadds[id_b], alpha=diff_alpha)
    stack_res = compute_multi_epoch_coadd([coadds[ep.epoch_id] for ep in epochs])

    allow_live_cat = mode in ("auto", "live")
    catalogs = query_gaia_and_wise(
        ra_deg=ra_deg,
        dec_deg=dec_deg,
        fov_arcmin=fov,
        wcs_2d=grid_info["wcs"],
        target_epoch_year=2026.0,
        allow_live=allow_live_cat,
    )

    first_ca = coadds[epochs[0].epoch_id]
    matched_target = grid_info.get("matched_target")
    est_mb = round((grid_info["nx"] * grid_info["ny"] * 102 * 4 * len(epochs)) / (1024 * 1024), 2)

    return {
        "target_info": {
            "ra_deg": round(ra_deg, 6),
            "dec_deg": round(dec_deg, 6),
            "ra_hms": coord.ra.to_string(unit=u.hourangle, sep="hms", precision=3),
            "dec_dms": coord.dec.to_string(unit=u.deg, sep="dms", precision=2, alwayssign=True),
            "matched_name": resolved_name or (matched_target["name"] if matched_target else "Custom Sky Patch"),
            "notes": matched_target["notes"] if matched_target else "Custom coordinate query aligned onto North-up TAN WCS.",
            "fov_arcmin": fov,
            "pixel_scale_arcsec": grid_info["pixel_scale_arcsec"],
            "nx": grid_info["nx"],
            "ny": grid_info["ny"],
            "est_transfer_mb": est_mb,
        },
        "array_info": {
            "selection": array,
            "label": first_ca["label"],
            "lambda_min_um": first_ca["lambda_min_um"],
            "lambda_max_um": first_ca["lambda_max_um"],
            "n_channels": first_ca["n_channels"],
            "snr_gain": first_ca["snr_gain"],
        },
        "epochs": epoch_payloads,
        "subtraction": {
            "epoch_a": id_a,
            "epoch_b": id_b,
            "alpha": diff_alpha,
            "image": _clean_2d_array(sub_res["image"]),
            "symmetric_limit": sub_res["symmetric_limit"],
        },
        "coadd_all_epochs": {
            "image": _clean_2d_array(stack_res["image"]),
            "snr_gain": stack_res["snr_gain"],
            "n_epochs": stack_res["n_epochs"],
        },
        "catalogs": catalogs,
        "irsa_logs": irsa_logs,
        "bands_meta": get_band_table(),
    }


@app.get("/api/spectrum")
def get_pixel_spectrum(
    ra: float = Query(...),
    dec: float = Query(...),
    fov: float = Query(default=5.0, ge=1.0, le=20.0),
    x: int = Query(...),
    y: int = Query(...),
    aperture: int = Query(default=1, ge=0, le=3),
    mode: str = Query(default="auto"),
) -> dict[str, Any]:
    epochs, _, _ = fetch_and_align_epochs(ra_deg=ra, dec_deg=dec, fov_arcmin=fov, mode=mode)
    spec_data = extract_spectrum_at_pixel(epochs, x=x, y=y, aperture_radius=aperture)
    px_coord = SkyCoord(
        ra=spec_data["pixel"]["ra_deg"] * u.deg,
        dec=spec_data["pixel"]["dec_deg"] * u.deg,
        frame="icrs",
    )
    spec_data["pixel"]["ra_hms"] = px_coord.ra.to_string(unit=u.hourangle, sep="hms", precision=2)
    spec_data["pixel"]["dec_dms"] = px_coord.dec.to_string(unit=u.deg, sep="dms", precision=2, alwayssign=True)
    return spec_data


@app.get("/api/export-fits")
def export_cutout_fits(
    ra: float = Query(...),
    dec: float = Query(...),
    fov: float = Query(default=5.0, ge=1.0, le=20.0),
    epoch: str = Query(default="DR1"),
    array: str = Query(default="all"),
    mode: str = Query(default="auto"),
    epoch_a: str = Query(default="DR1"),
    epoch_b: str = Query(default="QR3"),
    diff_alpha: float = Query(default=1.0),
) -> Response:
    epochs, grid_info, _ = fetch_and_align_epochs(ra_deg=ra, dec_deg=dec, fov_arcmin=fov, mode=mode)
    ep_map = {ep.epoch_id: ep for ep in epochs}

    if epoch.upper() == "DIFF":
        ca = coadd_arrays(ep_map.get(epoch_a, epochs[0]), array_selection=array)
        cb = coadd_arrays(ep_map.get(epoch_b, epochs[-1]), array_selection=array)
        diff = compute_epoch_subtraction(ca, cb, alpha=diff_alpha)
        img_2d = diff["image"]
        flg_2d = ca["flag_mask"] | cb["flag_mask"]
        ep_label = f"{epoch_b}_minus_{epoch_a}"
    else:
        chosen = ep_map.get(epoch, epochs[0])
        ca = coadd_arrays(chosen, array_selection=array)
        img_2d = ca["image"]
        flg_2d = ca["flag_mask"]
        ep_label = chosen.epoch_id

    fits_bytes = build_export_fits_bytes(
        image_2d=img_2d,
        wcs_2d=grid_info["wcs"],
        metadata={
            "object": grid_info["matched_target"]["name"] if grid_info["matched_target"] else "SkyCutout",
            "epoch_id": ep_label,
            "array_selection": array,
        },
        flag_mask_2d=flg_2d,
    )
    fname = f"spherex_{ep_label}_arr{array}_{ra:.3f}_{dec:.3f}.fits"
    return Response(
        content=fits_bytes,
        media_type="application/fits",
        headers={"Content-Disposition": f'attachment; filename="{fname}"'},
    )