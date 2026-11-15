from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any
import gc
import io

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

from app.config import get_band_table, load_config

FATAL_FLAG_MASK = 1 | 2 | 4  # BAD_PIXEL | SATURATED | COSMIC_RAY

FLAG_DEFINITIONS = {
    1: "BAD_PIXEL",
    2: "SATURATED",
    4: "COSMIC_RAY",
    8: "PERSISTENCE",
    16: "ZODI_HIGH",
    32: "STRAY_LIGHT",
    64: "BLENDED_SOURCE",
}


@dataclass
class AlignedEpochCube:
    epoch_id: str
    label: str
    collection: str
    mjd: float
    date_obs: str
    source_mode: str
    wcs_2d: WCS
    flux_cube: np.ndarray      # (102, ny, nx)
    var_cube: np.ndarray       # (102, ny, nx)
    flag_cube: np.ndarray      # (102, ny, nx) int32
    zodi_2d: np.ndarray        # (ny, nx)
    header_meta: dict[str, Any]


def build_target_wcs(
    ra_deg: float,
    dec_deg: float,
    fov_arcmin: float,
    pixel_scale_arcsec: float = 6.2,
) -> tuple[WCS, tuple[int, int]]:
    fov_arcmin = float(np.clip(fov_arcmin, 1.0, 20.0))
    n_pix = int(round((fov_arcmin * 60.0) / pixel_scale_arcsec))
    n_pix = max(18, min(220, n_pix))
    scale_deg = pixel_scale_arcsec / 3600.0

    w = WCS(naxis=2)
    w.wcs.crpix = [n_pix / 2.0 + 0.5, n_pix / 2.0 + 0.5]
    w.wcs.crval = [float(ra_deg), float(dec_deg)]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.cunit = ["deg", "deg"]
    w.wcs.cdelt = [-scale_deg, scale_deg]
    return w, (n_pix, n_pix)


def _reproject_2d(
    data_2d: np.ndarray,
    in_wcs: WCS,
    target_wcs: WCS,
    shape_out: tuple[int, int],
    order: int = 1,
    fill_value: float = np.nan,
) -> np.ndarray:
    ny_out, nx_out = shape_out
    yy_out, xx_out = np.mgrid[0:ny_out, 0:nx_out]
    ra_grid, dec_grid = target_wcs.all_pix2world(xx_out, yy_out, 0)
    xx_in, yy_in = in_wcs.all_world2pix(ra_grid, dec_grid, 0)

    clean_data = np.nan_to_num(data_2d.astype(np.float64), nan=0.0)
    sampled = map_coordinates(
        clean_data,
        [yy_in, xx_in],
        order=order,
        mode="constant",
        cval=fill_value,
        prefilter=(order > 1),
    )
    if np.isnan(data_2d).any() and order > 0:
        valid_mask = (~np.isnan(data_2d)).astype(np.float64)
        valid_sampled = map_coordinates(
            valid_mask, [yy_in, xx_in], order=0, mode="constant", cval=0.0
        )
        sampled = np.where(valid_sampled > 0.5, sampled, fill_value)
    return sampled


def _reproject_3d_vectorized(
    cube_3d: np.ndarray,
    in_wcs: WCS,
    target_wcs: WCS,
    shape_out: tuple[int, int],
    order: int = 1,
    fill_value: float = np.nan,
) -> np.ndarray:
    _, h_in, w_in = cube_3d.shape
    ny_out, nx_out = shape_out
    yy_out, xx_out = np.mgrid[0:ny_out, 0:nx_out]
    ra_grid, dec_grid = target_wcs.all_pix2world(xx_out, yy_out, 0)
    xx_in, yy_in = in_wcs.all_world2pix(ra_grid, dec_grid, 0)

    if order == 0:
        yn = np.rint(yy_in).astype(np.int32)
        xn = np.rint(xx_in).astype(np.int32)
        inside = (yn >= 0) & (yn < h_in) & (xn >= 0) & (xn < w_in)
        ync = np.clip(yn, 0, max(h_in - 1, 0))
        xnc = np.clip(xn, 0, max(w_in - 1, 0))
        gathered = cube_3d[:, ync, xnc]
        return np.where(inside[None, :, :], gathered, fill_value)

    y0 = np.floor(yy_in).astype(np.int32)
    x0 = np.floor(xx_in).astype(np.int32)
    wy = (yy_in - y0)[None, :, :].astype(np.float32)
    wx = (xx_in - x0)[None, :, :].astype(np.float32)
    inside = (y0 >= 0) & (y0 < h_in - 1) & (x0 >= 0) & (x0 < w_in - 1)
    y0c = np.clip(y0, 0, max(h_in - 2, 0))
    x0c = np.clip(x0, 0, max(w_in - 2, 0))
    y1c = np.clip(y0c + 1, 0, max(h_in - 1, 0))
    x1c = np.clip(x0c + 1, 0, max(w_in - 1, 0))

    c00 = cube_3d[:, y0c, x0c]
    c01 = cube_3d[:, y0c, x1c]
    c10 = cube_3d[:, y1c, x0c]
    c11 = cube_3d[:, y1c, x1c]
    interp = (
        (1.0 - wy) * (1.0 - wx) * c00
        + (1.0 - wy) * wx * c01
        + wy * (1.0 - wx) * c10
        + wy * wx * c11
    )
    return np.where(inside[None, :, :], interp, fill_value).astype(np.float32)


def _extract_2d_wcs(header: fits.Header) -> WCS:
    w = WCS(header)
    return w.celestial


def _find_hdu(
    hdul: fits.HDUList,
    candidates: list[str],
    fallback_idx: int | None = None,
) -> fits.ImageHDU | fits.PrimaryHDU | None:
    names = {hdu.name.upper(): hdu for hdu in hdul if hdu.name}
    for cand in candidates:
        if cand in names and names[cand].data is not None:
            return names[cand]
    if fallback_idx is not None and fallback_idx < len(hdul) and hdul[fallback_idx].data is not None:
        return hdul[fallback_idx]
    return None


def load_and_align_mef_epoch(
    fits_paths: list[Path],
    epoch_meta: dict[str, Any],
    target_wcs: WCS,
    shape_out: tuple[int, int],
    source_mode: str,
) -> AlignedEpochCube:
    band_table = get_band_table()
    lambdas = np.array([b["lambda_um"] for b in band_table], dtype=np.float32)
    n_bands = len(band_table)
    ny_out, nx_out = shape_out

    flux_cube = np.full((n_bands, ny_out, nx_out), np.nan, dtype=np.float32)
    var_cube = np.full((n_bands, ny_out, nx_out), np.nan, dtype=np.float32)
    flag_cube = np.zeros((n_bands, ny_out, nx_out), dtype=np.int32)
    zodi_accum = np.zeros((ny_out, nx_out), dtype=np.float64)
    zodi_count = 0
    header_meta: dict[str, Any] = {}

    lvf_wsum = np.zeros((n_bands, ny_out, nx_out), dtype=np.float64)
    lvf_wt = np.zeros((n_bands, ny_out, nx_out), dtype=np.float64)
    is_3d_mef = False

    for fpath in fits_paths:
        with fits.open(fpath, memmap=False) as hdul:
            primary_hdr = hdul[0].header
            img_hdu = _find_hdu(hdul, ["IMAGE", "SCI", "FLUX", "PRIMARY"], fallback_idx=1 if len(hdul) > 1 else 0)
            if img_hdu is None or img_hdu.data is None:
                continue

            if not header_meta:
                header_meta = {
                    "telescop": str(primary_hdr.get("TELESCOP", img_hdu.header.get("TELESCOP", "SPHEREx"))),
                    "instrume": str(primary_hdr.get("INSTRUME", img_hdu.header.get("INSTRUME", "LVF-NIR"))),
                    "object": str(primary_hdr.get("OBJECT", "Sky Field")),
                    "bunit": str(img_hdu.header.get("BUNIT", primary_hdr.get("BUNIT", "MJy/sr"))),
                    "mjd_obs": float(primary_hdr.get("MJD-OBS", img_hdu.header.get("MJD-OBS", epoch_meta["mjd"]))),
                    "date_obs": str(primary_hdr.get("DATE-OBS", img_hdu.header.get("DATE-OBS", epoch_meta["date_obs"]))),
                    "file_count": len(fits_paths),
                    "extensions": [h.name or f"HDU{i}" for i, h in enumerate(hdul)],
                }

            in_wcs = _extract_2d_wcs(img_hdu.header)
            var_hdu = _find_hdu(hdul, ["VARIANCE", "VAR", "ERR"])
            flg_hdu = _find_hdu(hdul, ["FLAGS", "DQ", "MASK"])
            zodi_hdu = _find_hdu(hdul, ["ZODI", "BACKGROUND", "SKY"])

            data = np.asarray(img_hdu.data, dtype=np.float32)

            if data.ndim == 3:
                is_3d_mef = True
                n_ch = min(n_bands, data.shape[0])
                var_data = np.asarray(var_hdu.data, dtype=np.float32) if var_hdu is not None else np.full_like(data, 0.01)
                flg_data = np.asarray(flg_hdu.data, dtype=np.int32) if flg_hdu is not None else np.zeros_like(data, dtype=np.int32)

                flux_cube[:n_ch] = _reproject_3d_vectorized(data[:n_ch], in_wcs, target_wcs, shape_out, order=1, fill_value=np.nan)
                var_cube[:n_ch] = _reproject_3d_vectorized(var_data[:n_ch], in_wcs, target_wcs, shape_out, order=1, fill_value=np.nan)
                flag_cube[:n_ch] = _reproject_3d_vectorized(flg_data[:n_ch], in_wcs, target_wcs, shape_out, order=0, fill_value=0).astype(np.int32)

                if zodi_hdu is not None and zodi_hdu.data.ndim == 2:
                    z_reproj = _reproject_2d(zodi_hdu.data, in_wcs, target_wcs, shape_out, order=1, fill_value=0.0)
                    zodi_accum += np.nan_to_num(z_reproj, nan=0.0)
                    zodi_count += 1

                del data, var_data, flg_data

            elif data.ndim == 2:
                wave_um = float(
                    img_hdu.header.get(
                        "WAVELEN",
                        primary_hdr.get("WAVELEN", img_hdu.header.get("CRVAL3", 1.5)),
                    )
                )
                if wave_um > 100.0:
                    wave_um = wave_um / 10000.0 if wave_um > 1000.0 else wave_um / 1000.0
                ch_idx = int(np.argmin(np.abs(lambdas - wave_um)))

                f_reproj = _reproject_2d(data, in_wcs, target_wcs, shape_out, order=1, fill_value=np.nan)
                if var_hdu is not None and var_hdu.data.ndim == 2:
                    v_reproj = _reproject_2d(var_hdu.data, in_wcs, target_wcs, shape_out, order=1, fill_value=np.nan)
                else:
                    v_reproj = np.full(shape_out, 0.02, dtype=np.float32)
                if flg_hdu is not None and flg_hdu.data.ndim == 2:
                    dq_reproj = _reproject_2d(flg_hdu.data, in_wcs, target_wcs, shape_out, order=0, fill_value=0).astype(np.int32)
                else:
                    dq_reproj = np.zeros(shape_out, dtype=np.int32)

                valid = np.isfinite(f_reproj) & np.isfinite(v_reproj) & (v_reproj > 0) & ((dq_reproj & FATAL_FLAG_MASK) == 0)
                w = np.where(valid, 1.0 / np.maximum(v_reproj, 1e-6), 0.0)
                lvf_wsum[ch_idx] += np.where(valid, f_reproj * w, 0.0)
                lvf_wt[ch_idx] += w
                flag_cube[ch_idx] |= dq_reproj

                if zodi_hdu is not None and zodi_hdu.data.ndim == 2:
                    z_reproj = _reproject_2d(zodi_hdu.data, in_wcs, target_wcs, shape_out, order=1, fill_value=0.0)
                    zodi_accum += np.nan_to_num(z_reproj, nan=0.0)
                    zodi_count += 1

        gc.collect()

    if not is_3d_mef:
        has_wt = lvf_wt > 0
        flux_cube = np.where(has_wt, lvf_wsum / np.maximum(lvf_wt, 1e-12), np.nan).astype(np.float32)
        var_cube = np.where(has_wt, 1.0 / np.maximum(lvf_wt, 1e-12), np.nan).astype(np.float32)

    zodi_2d = (zodi_accum / max(zodi_count, 1)).astype(np.float32)

    return AlignedEpochCube(
        epoch_id=str(epoch_meta["epoch_id"]),
        label=str(epoch_meta["label"]),
        collection=str(epoch_meta["collection"]),
        mjd=float(epoch_meta["mjd"]),
        date_obs=str(epoch_meta["date_obs"]),
        source_mode=source_mode,
        wcs_2d=target_wcs,
        flux_cube=flux_cube,
        var_cube=var_cube,
        flag_cube=flag_cube,
        zodi_2d=zodi_2d,
        header_meta=header_meta,
    )


def coadd_arrays(epoch: AlignedEpochCube, array_selection: str = "all") -> dict[str, Any]:
    band_table = get_band_table()
    if array_selection == "all":
        indices = [b["band_idx"] for b in band_table]
        label = "All 6 Detector Arrays Co-Added (0.75-5.00 um)"
    else:
        arr_id = int(array_selection)
        indices = [b["band_idx"] for b in band_table if b["array_id"] == arr_id]
        arr_cfg = next(a for a in load_config()["instrument"]["arrays"] if int(a["array_id"]) == arr_id)
        label = arr_cfg["name"]

    sub_flux = epoch.flux_cube[indices]
    sub_var = epoch.var_cube[indices]
    sub_flg = epoch.flag_cube[indices]

    valid = np.isfinite(sub_flux) & np.isfinite(sub_var) & (sub_var > 0) & ((sub_flg & FATAL_FLAG_MASK) == 0)
    weights = np.where(valid, 1.0 / np.maximum(sub_var, 1e-6), 0.0)
    weight_sum = np.sum(weights, axis=0)

    coadd_img = np.where(
        weight_sum > 0,
        np.sum(np.where(valid, sub_flux * weights, 0.0), axis=0) / np.maximum(weight_sum, 1e-12),
        np.nanmedian(sub_flux, axis=0),
    ).astype(np.float32)

    coadd_var = np.where(
        weight_sum > 0,
        1.0 / np.maximum(weight_sum, 1e-12),
        np.nanmedian(sub_var, axis=0),
    ).astype(np.float32)

    or_flags = np.bitwise_or.reduce(sub_flg, axis=0)
    all_fatal = np.all((sub_flg & FATAL_FLAG_MASK) != 0, axis=0)
    combined_flags = np.where(all_fatal, or_flags, or_flags & ~FATAL_FLAG_MASK).astype(np.int32)

    n_eff = float(np.median(np.sum(valid, axis=0)))
    snr_gain = round(float(np.sqrt(max(n_eff, 1.0))), 2)

    lambdas = [band_table[i]["lambda_um"] for i in indices]
    return {
        "image": coadd_img,
        "variance": coadd_var,
        "flag_mask": combined_flags,
        "snr_gain": snr_gain,
        "n_channels": len(indices),
        "lambda_min_um": min(lambdas),
        "lambda_max_um": max(lambdas),
        "label": label,
    }


def decode_flags_summary(flag_mask_2d: np.ndarray, zodi_2d: np.ndarray) -> dict[str, Any]:
    counts: dict[str, int] = {}
    for bit, name in FLAG_DEFINITIONS.items():
        cnt = int(np.sum((flag_mask_2d & bit) != 0))
        if cnt > 0:
            counts[name] = cnt

    total_pixels = int(flag_mask_2d.size)
    flagged_pixels = int(np.sum(flag_mask_2d != 0))
    return {
        "flag_counts": counts,
        "flagged_pixels": flagged_pixels,
        "total_pixels": total_pixels,
        "flagged_percent": round(100.0 * flagged_pixels / max(total_pixels, 1), 2),
        "zodi_mean_mjy_sr": round(float(np.nanmean(zodi_2d)), 4),
    }


def compute_epoch_subtraction(
    coadd_a: dict[str, Any],
    coadd_b: dict[str, Any],
    alpha: float = 1.0,
) -> dict[str, Any]:
    diff_img = (coadd_b["image"] - float(alpha) * coadd_a["image"]).astype(np.float32)
    diff_var = (coadd_b["variance"] + (float(alpha) ** 2) * coadd_a["variance"]).astype(np.float32)
    finite_vals = diff_img[np.isfinite(diff_img)]
    vmax = float(np.percentile(np.abs(finite_vals), 99.5)) if finite_vals.size > 0 else 1.0
    return {
        "image": diff_img,
        "variance": diff_var,
        "symmetric_limit": round(max(vmax, 0.05), 4),
    }


def compute_multi_epoch_coadd(coadd_list: list[dict[str, Any]]) -> dict[str, Any]:
    stack_wsum = np.zeros_like(coadd_list[0]["image"], dtype=np.float64)
    stack_wt = np.zeros_like(coadd_list[0]["image"], dtype=np.float64)
    for c in coadd_list:
        img = c["image"]
        var = c["variance"]
        valid = np.isfinite(img) & np.isfinite(var) & (var > 0)
        w = np.where(valid, 1.0 / np.maximum(var, 1e-6), 0.0)
        stack_wsum += np.where(valid, img * w, 0.0)
        stack_wt += w
    stacked = np.where(stack_wt > 0, stack_wsum / np.maximum(stack_wt, 1e-12), np.nan).astype(np.float32)
    mean_gain = float(np.mean([c["snr_gain"] for c in coadd_list]))
    return {
        "image": stacked,
        "snr_gain": round(mean_gain * np.sqrt(len(coadd_list)), 2),
        "n_epochs": len(coadd_list),
    }


def extract_spectrum_at_pixel(
    epochs: list[AlignedEpochCube],
    x: int,
    y: int,
    aperture_radius: int = 1,
) -> dict[str, Any]:
    band_table = get_band_table()
    wavelengths = [b["lambda_um"] for b in band_table]
    array_ids = [b["array_id"] for b in band_table]

    ny, nx = epochs[0].flux_cube.shape[1], epochs[0].flux_cube.shape[2]
    x = int(np.clip(x, 0, nx - 1))
    y = int(np.clip(y, 0, ny - 1))

    yy, xx = np.mgrid[0:ny, 0:nx]
    ap_mask = ((xx - x) ** 2 + (yy - y) ** 2) <= (aperture_radius ** 2)
    if not np.any(ap_mask):
        ap_mask[y, x] = True

    ra_deg, dec_deg = epochs[0].wcs_2d.all_pix2world(x, y, 0)

    spectra_out: dict[str, Any] = {}
    for ep in epochs:
        flux_vals = ep.flux_cube[:, ap_mask]
        var_vals = ep.var_cube[:, ap_mask]
        flg_vals = ep.flag_cube[:, ap_mask]

        valid = np.isfinite(flux_vals) & np.isfinite(var_vals) & (var_vals > 0) & ((flg_vals & FATAL_FLAG_MASK) == 0)
        n_pix_ap = float(ap_mask.sum())
        n_valid = np.sum(valid, axis=1)

        spec_flux = np.where(
            n_valid > 0,
            np.sum(np.where(valid, flux_vals, 0.0), axis=1) * (n_pix_ap / np.maximum(n_valid, 1)),
            np.nan,
        )
        spec_err = np.where(
            n_valid > 0,
            np.sqrt(np.sum(np.where(valid, var_vals, 0.0), axis=1)) * (n_pix_ap / np.maximum(n_valid, 1)),
            np.nan,
        )
        spec_flags = np.bitwise_or.reduce(flg_vals, axis=1)

        spectra_out[ep.epoch_id] = {
            "label": ep.label,
            "date_obs": ep.date_obs,
            "mjd": ep.mjd,
            "flux": [None if not np.isfinite(v) else round(float(v), 5) for v in spec_flux],
            "flux_err": [None if not np.isfinite(v) else round(float(v), 5) for v in spec_err],
            "flags": [int(f) for f in spec_flags],
        }

    return {
        "pixel": {"x": x, "y": y, "ra_deg": float(ra_deg), "dec_deg": float(dec_deg)},
        "wavelengths_um": wavelengths,
        "array_ids": array_ids,
        "spectra": spectra_out,
    }


def build_export_fits_bytes(
    image_2d: np.ndarray,
    wcs_2d: WCS,
    metadata: dict[str, Any],
    flag_mask_2d: np.ndarray | None = None,
) -> bytes:
    hdr = wcs_2d.to_header()
    hdr["TELESCOP"] = "SPHEREx"
    hdr["OBJECT"] = str(metadata.get("object", "Cutout"))[:60]
    hdr["EPOCHID"] = str(metadata.get("epoch_id", "CUSTOM"))
    hdr["ARRAYSEL"] = str(metadata.get("array_selection", "all"))
    hdr["BUNIT"] = "MJy/sr"

    primary = fits.PrimaryHDU(data=image_2d.astype(np.float32), header=hdr)
    hdus: list[fits.ExtensionHDU | fits.PrimaryHDU] = [primary]
    if flag_mask_2d is not None:
        flg_hdr = wcs_2d.to_header()
        flg_hdr["EXTNAME"] = "FLAGS"
        hdus.append(fits.ImageHDU(data=flag_mask_2d.astype(np.int32), header=flg_hdr, name="FLAGS"))

    buf = io.BytesIO()
    fits.HDUList(hdus).writeto(buf, overwrite=True)
    return buf.getvalue()
