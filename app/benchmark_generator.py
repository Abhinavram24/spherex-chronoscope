from __future__ import annotations

from pathlib import Path
from typing import Any
import hashlib

import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from app.config import (
    get_band_table,
    get_benchmark_dir,
    get_cache_dir,
    get_collections,
    get_targets,
    load_config,
)

FLAG_BAD_PIXEL = 1
FLAG_SATURATED = 2
FLAG_COSMIC_RAY = 4
FLAG_PERSISTENCE = 8
FLAG_ZODI_HIGH = 16
FLAG_STRAY_LIGHT = 32
FLAG_BLENDED_SOURCE = 64

REF_EPOCH_MJD = 61055.0  # 2026-01-15 (DR1 reference centering)


def _planck_shape(wavelength_um: np.ndarray, t_eff_k: float) -> np.ndarray:
    x = np.clip(14387.77 / (wavelength_um * max(t_eff_k, 80.0)), 1e-3, 120.0)
    b_nu = (wavelength_um ** -3.0) / np.expm1(x)
    max_val = float(np.max(b_nu))
    return b_nu / max_val if max_val > 0 else np.ones_like(wavelength_um)


def _gauss_abs(wavelength_um: np.ndarray, center: float, sigma: float, depth: float) -> np.ndarray:
    return 1.0 - depth * np.exp(-0.5 * ((wavelength_um - center) / sigma) ** 2)


def compute_target_spectrum(
    wavelength_um: np.ndarray,
    t_eff_k: float,
    flux_scale: float,
    variability_type: str,
    period_days: float,
    mjd: float,
    slug: str,
) -> np.ndarray:
    spec = _planck_shape(wavelength_um, t_eff_k) * flux_scale

    if slug == "wise_0855":
        # Extreme Y-dwarf: heavy H2O & CH4 absorption leaving bright 4.5-5.0 um window
        spec *= _gauss_abs(wavelength_um, 1.40, 0.14, 0.85)
        spec *= _gauss_abs(wavelength_um, 1.88, 0.16, 0.88)
        spec *= _gauss_abs(wavelength_um, 2.75, 0.25, 0.90)
        spec *= _gauss_abs(wavelength_um, 3.35, 0.22, 0.86)
        spec += flux_scale * 0.65 * np.exp(-0.5 * ((wavelength_um - 4.65) / 0.28) ** 2)
    elif slug == "epsilon_indi_b":
        # T1+T6 brown dwarf binary: clear CH4 + H2O troughs
        spec *= _gauss_abs(wavelength_um, 1.40, 0.08, 0.55)
        spec *= _gauss_abs(wavelength_um, 1.66, 0.07, 0.45)
        spec *= _gauss_abs(wavelength_um, 1.90, 0.09, 0.62)
        spec *= _gauss_abs(wavelength_um, 2.25, 0.10, 0.55)
        spec *= _gauss_abs(wavelength_um, 3.32, 0.14, 0.68)
    elif slug == "barnards_star":
        # M4V dwarf: gentle steam & CO overtones
        spec *= _gauss_abs(wavelength_um, 1.40, 0.07, 0.14)
        spec *= _gauss_abs(wavelength_um, 1.90, 0.08, 0.18)
        spec *= _gauss_abs(wavelength_um, 2.32, 0.05, 0.12)
        spec *= _gauss_abs(wavelength_um, 2.72, 0.12, 0.22)
    elif slug == "rw_aurigae":
        # Classical T Tauri star + hot dust disk excess + CO emission
        disk_excess = 0.45 * flux_scale * _planck_shape(wavelength_um, 920.0)
        co_emission = 0.12 * flux_scale * np.exp(-0.5 * ((wavelength_um - 2.30) / 0.05) ** 2)
        spec = spec + disk_excess + co_emission
    elif slug == "r_draconis":
        # Mira giant: strong H2O & CO fundamental/overtone absorption
        spec *= _gauss_abs(wavelength_um, 1.40, 0.08, 0.36)
        spec *= _gauss_abs(wavelength_um, 1.90, 0.10, 0.44)
        spec *= _gauss_abs(wavelength_um, 2.32, 0.06, 0.28)
        spec *= _gauss_abs(wavelength_um, 2.72, 0.15, 0.48)
        spec *= _gauss_abs(wavelength_um, 4.67, 0.12, 0.34)

    # Variability modulation across epochs
    if variability_type == "uxor_dip":
        dt_days = mjd - 60871.0
        if abs(dt_days - 184.0) < 40:      # DR1 deep dust occultation
            factor = 0.32
        elif abs(dt_days - 365.0) < 40:    # QR2 partial recovery
            factor = 0.68
        elif abs(dt_days - 549.0) < 40:    # QR3 accretion brightening
            factor = 1.38
        else:                              # QR1 baseline
            factor = 1.00
        spec *= factor
    elif variability_type == "mira_pulsation" and period_days > 0:
        phase = 2.0 * np.pi * ((mjd - 60871.0) / period_days)
        factor = 0.82 + 0.46 * np.sin(phase + 0.9)
        spec *= factor

    return np.clip(spec, 0.02, None)


def _create_epoch_wcs(
    ra_deg: float,
    dec_deg: float,
    n_pix: int,
    pixel_scale_arcsec: float,
    epoch_idx: int,
) -> WCS:
    dither_offsets = [
        (0.00, 0.00, 0.0),
        (0.38, -0.26, 1.1),
        (-0.42, 0.31, -1.4),
        (0.24, 0.44, 0.7),
    ]
    dx, dy, roll_deg = dither_offsets[epoch_idx % len(dither_offsets)]
    theta = np.deg2rad(roll_deg)
    scale_deg = pixel_scale_arcsec / 3600.0

    w = WCS(naxis=2)
    w.wcs.crpix = [n_pix / 2.0 + 0.5 + dx, n_pix / 2.0 + 0.5 + dy]
    w.wcs.crval = [ra_deg, dec_deg]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.cunit = ["deg", "deg"]
    w.wcs.pc = [
        [-scale_deg * np.cos(theta), scale_deg * np.sin(theta)],
        [scale_deg * np.sin(theta), scale_deg * np.cos(theta)],
    ]
    return w


def _inject_psf(
    cube: np.ndarray,
    wcs_2d: WCS,
    src_ra: float,
    src_dec: float,
    spectrum: np.ndarray,
    wavelength_um: np.ndarray,
) -> None:
    x0, y0 = wcs_2d.all_world2pix(src_ra, src_dec, 0)
    ny, nx = cube.shape[1], cube.shape[2]
    if not (-5 <= x0 <= nx + 5 and -5 <= y0 <= ny + 5):
        return
    yy, xx = np.mgrid[0:ny, 0:nx]
    r2 = (xx - x0) ** 2 + (yy - y0) ** 2
    sigma_ch = 0.72 + 0.06 * wavelength_um
    psf_3d = np.exp(-0.5 * r2[None, :, :] / (sigma_ch[:, None, None] ** 2))
    norm = np.sum(psf_3d, axis=(1, 2), keepdims=True)
    psf_3d = psf_3d / np.maximum(norm, 1e-8)
    cube += spectrum[:, None, None] * psf_3d


def build_mef_file(
    output_path: Path,
    target_cfg: dict[str, Any],
    epoch_cfg: dict[str, Any],
    epoch_idx: int,
    n_pix: int = 124,
) -> Path:
    cfg = load_config()
    pixel_scale_arcsec = float(cfg["instrument"]["pixel_scale_arcsec"])
    band_rows = get_band_table()
    wavelength_um = np.array([b["lambda_um"] for b in band_rows], dtype=np.float32)
    n_bands = len(band_rows)

    seed_str = f"{target_cfg['slug']}_{target_cfg['ra_deg']:.4f}_{target_cfg['dec_deg']:.4f}"
    seed = int(hashlib.sha256(seed_str.encode()).hexdigest()[:8], 16)
    rng = np.random.default_rng(seed)

    ra0 = float(target_cfg["ra_deg"])
    dec0 = float(target_cfg["dec_deg"])
    mjd = float(epoch_cfg["mjd"])
    dt_years = (mjd - REF_EPOCH_MJD) / 365.25

    wcs_2d = _create_epoch_wcs(ra0, dec0, n_pix, pixel_scale_arcsec, epoch_idx)
    cube = np.zeros((n_bands, n_pix, n_pix), dtype=np.float32)

    yy, xx = np.mgrid[0:n_pix, 0:n_pix]
    zodi_spatial = 0.14 + 0.03 * (yy / n_pix) + 0.015 * (xx / n_pix)
    zodi_spectral = 0.28 * np.exp(-0.5 * ((wavelength_um - 1.1) / 0.8) ** 2) + 0.08 * (wavelength_um ** 1.4)
    zodi_cube = zodi_spatial[None, :, :] * zodi_spectral[:, None, None]
    cube += zodi_cube.astype(np.float32)

    cos_dec = max(np.cos(np.deg2rad(dec0)), 0.1)
    d_ra_deg = (float(target_cfg["pm_ra_mas"]) * dt_years) / (3600.0 * 1000.0 * cos_dec)
    d_dec_deg = (float(target_cfg["pm_dec_mas"]) * dt_years) / (3600.0 * 1000.0)
    targ_spec = compute_target_spectrum(
        wavelength_um=wavelength_um,
        t_eff_k=float(target_cfg["t_eff_k"]),
        flux_scale=float(target_cfg["flux_scale"]),
        variability_type=str(target_cfg.get("variability_type", "none")),
        period_days=float(target_cfg.get("period_days", 0.0)),
        mjd=mjd,
        slug=str(target_cfg["slug"]),
    )
    _inject_psf(cube, wcs_2d, ra0 + d_ra_deg, dec0 + d_dec_deg, targ_spec, wavelength_um)

    if target_cfg["slug"] == "epsilon_indi_b":
        eps_a_ra = 330.84025 + d_ra_deg
        eps_a_dec = -56.78597 + d_dec_deg
        eps_a_spec = _planck_shape(wavelength_um, 4600.0) * 65.0
        _inject_psf(cube, wcs_2d, eps_a_ra, eps_a_dec, eps_a_spec, wavelength_um)

    half_fov_deg = (n_pix * pixel_scale_arcsec / 3600.0) * 0.44
    n_bg_stars = 28
    for i in range(n_bg_stars):
        star_ra = ra0 + rng.uniform(-half_fov_deg / cos_dec, half_fov_deg / cos_dec)
        star_dec = dec0 + rng.uniform(-half_fov_deg, half_fov_deg)
        if np.hypot((star_ra - ra0) * cos_dec, star_dec - dec0) < (14.0 / 3600.0):
            continue
        star_temp = rng.uniform(3200.0, 6800.0)
        star_flux = rng.uniform(2.5, 22.0)
        star_spec = _planck_shape(wavelength_um, star_temp) * star_flux
        if i == 0:
            star_spec *= _gauss_abs(wavelength_um, 3.05, 0.12, 0.45)
            star_spec *= _gauss_abs(wavelength_um, 4.26, 0.06, 0.55)
        _inject_psf(cube, wcs_2d, star_ra, star_dec, star_spec, wavelength_um)

    kbo_ra0 = ra0 + (115.0 / 3600.0) / cos_dec
    kbo_dec0 = dec0 - (95.0 / 3600.0)
    kbo_ra = kbo_ra0 + (4.2 * dt_years / 3600.0) / cos_dec
    kbo_dec = kbo_dec0 - (3.1 * dt_years / 3600.0)
    kbo_spec = _planck_shape(wavelength_um, 550.0) * 2.8 * _gauss_abs(wavelength_um, 2.25, 0.15, 0.35)
    _inject_psf(cube, wcs_2d, kbo_ra, kbo_dec, kbo_spec, wavelength_um)

    epoch_rng = np.random.default_rng(seed + epoch_idx * 9973)
    sigma_bg = 0.045 + 0.012 * wavelength_um[:, None, None]
    var_cube = (sigma_bg ** 2 + 0.008 * np.maximum(cube, 0.0)).astype(np.float32)
    noise = epoch_rng.normal(0.0, np.sqrt(var_cube)).astype(np.float32)
    cube = (cube + noise).astype(np.float32)

    flag_cube = np.zeros((n_bands, n_pix, n_pix), dtype=np.int16)
    for _ in range(8):
        bx, by = int(rng.integers(2, n_pix - 2)), int(rng.integers(2, n_pix - 2))
        flag_cube[:, by, bx] |= FLAG_BAD_PIXEL
        cube[:, by, bx] += 8.5

    for _ in range(14):
        cx = int(epoch_rng.integers(3, n_pix - 3))
        cy = int(epoch_rng.integers(3, n_pix - 3))
        ch_start = int(epoch_rng.integers(0, n_bands - 5))
        flag_cube[ch_start : ch_start + 4, cy, cx] |= FLAG_COSMIC_RAY
        cube[ch_start : ch_start + 4, cy, cx] += 6.0

    if epoch_idx % 2 == 1:
        flag_cube[:, -8:, :10] |= FLAG_ZODI_HIGH
    if epoch_idx == 2:
        flag_cube[:, :6, -8:] |= FLAG_STRAY_LIGHT
    flag_cube[:, int(n_pix * 0.2), int(n_pix * 0.78)] |= FLAG_PERSISTENCE

    primary_hdr = fits.Header()
    primary_hdr["TELESCOP"] = ("SPHEREx", "NASA Spectro-Photometer for the History of the Universe")
    primary_hdr["INSTRUME"] = ("LVF-NIR", "Linear Variable Filter 6-Array Spectrometer")
    primary_hdr["OBJECT"] = (str(target_cfg["name"]), "Target name")
    primary_hdr["COLLECTN"] = (str(epoch_cfg["collection"]), "IRSA data collection")
    primary_hdr["EPOCHID"] = (str(epoch_cfg["epoch_id"]), "SPHEREx release epoch identifier")
    primary_hdr["MJD-OBS"] = (float(mjd), "Modified Julian Date of epoch midpoint")
    primary_hdr["DATE-OBS"] = (str(epoch_cfg["date_obs"]), "UTC observation date")
    primary_hdr["RA_TARG"] = (ra0, "Target RA J2000 (deg)")
    primary_hdr["DEC_TARG"] = (dec0, "Target Dec J2000 (deg)")
    primary_hdr["NBANDS"] = (n_bands, "Number of spectral channels (6 arrays x 17)")
    primary_hdr["BUNIT"] = ("MJy/sr", "Surface brightness units")
    primary_hdr["ORIGIN"] = ("SPHEREx-Chronoscope", "Benchmark MEF FITS Generator")
    primary_hdu = fits.PrimaryHDU(header=primary_hdr)

    img_hdr = wcs_2d.to_header()
    img_hdr["EXTNAME"] = "IMAGE"
    img_hdr["BUNIT"] = "MJy/sr"
    img_hdr["MJD-OBS"] = float(mjd)
    img_hdr["EPOCHID"] = str(epoch_cfg["epoch_id"])
    img_hdr["COLLECTN"] = str(epoch_cfg["collection"])
    image_hdu = fits.ImageHDU(data=cube, header=img_hdr, name="IMAGE")

    var_hdr = wcs_2d.to_header()
    var_hdr["EXTNAME"] = "VARIANCE"
    var_hdr["BUNIT"] = "(MJy/sr)^2"
    variance_hdu = fits.ImageHDU(data=var_cube, header=var_hdr, name="VARIANCE")

    flg_hdr = wcs_2d.to_header()
    flg_hdr["EXTNAME"] = "FLAGS"
    flg_hdr["COMMENT"] = "Bitmask: 1=BAD_PIX, 2=SAT, 4=CR, 8=PERSIST, 16=ZODI, 32=STRAY, 64=BLEND"
    flags_hdu = fits.ImageHDU(data=flag_cube, header=flg_hdr, name="FLAGS")

    zodi_hdr = wcs_2d.to_header()
    zodi_hdr["EXTNAME"] = "ZODI"
    zodi_hdr["BUNIT"] = "MJy/sr"
    zodi_mean_2d = np.mean(zodi_cube, axis=0).astype(np.float32)
    zodi_hdu = fits.ImageHDU(data=zodi_mean_2d, header=zodi_hdr, name="ZODI")

    bands_table = Table(
        {
            "BAND_IDX": np.array([b["band_idx"] for b in band_rows], dtype=np.int16),
            "ARRAY_ID": np.array([b["array_id"] for b in band_rows], dtype=np.int16),
            "LAMBDA_UM": np.array([b["lambda_um"] for b in band_rows], dtype=np.float32),
            "DLAMBDA_UM": np.array([b["dlambda_um"] for b in band_rows], dtype=np.float32),
            "EXPTIME_S": np.array([b["exptime_s"] for b in band_rows], dtype=np.float32),
        }
    )
    bands_hdu = fits.BinTableHDU(data=bands_table, name="BANDS")

    hdul = fits.HDUList([primary_hdu, image_hdu, variance_hdu, flags_hdu, zodi_hdu, bands_hdu])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    hdul.writeto(output_path, overwrite=True)
    return output_path


def ensure_benchmark_target_fits(target_cfg: dict[str, Any]) -> list[Path]:
    bdir = get_benchmark_dir()
    collections = get_collections()
    paths: list[Path] = []
    for idx, ep in enumerate(collections):
        fpath = bdir / f"{target_cfg['slug']}_{ep['epoch_id']}.fits"
        if not fpath.exists():
            build_mef_file(fpath, target_cfg, ep, idx)
        paths.append(fpath)
    return paths


def ensure_custom_patch_fits(ra_deg: float, dec_deg: float) -> list[tuple[dict[str, Any], Path]]:
    cdir = get_cache_dir()
    collections = get_collections()
    slug = f"patch_{ra_deg:.3f}_{dec_deg:.3f}".replace("-", "m").replace(".", "p")
    custom_cfg = {
        "slug": slug,
        "name": f"Sky Patch ({ra_deg:.4f}, {dec_deg:.4f})",
        "ra_deg": ra_deg,
        "dec_deg": dec_deg,
        "pm_ra_mas": -3200.0,
        "pm_dec_mas": 1950.0,
        "t_eff_k": 1400.0,
        "flux_scale": 14.0,
        "variability_type": "none",
        "period_days": 0.0,
    }
    results: list[tuple[dict[str, Any], Path]] = []
    for idx, ep in enumerate(collections):
        fpath = cdir / f"{slug}_{ep['epoch_id']}.fits"
        if not fpath.exists():
            build_mef_file(fpath, custom_cfg, ep, idx)
        results.append((ep, fpath))
    return results


def generate_all_benchmarks() -> None:
    targets = get_targets()
    for t in targets:
        files = ensure_benchmark_target_fits(t)
        print(f"Generated {len(files)} MEF FITS files for {t['name']} ({t['ra_hms']}, {t['dec_dms']})")


if __name__ == "__main__":
    generate_all_benchmarks()