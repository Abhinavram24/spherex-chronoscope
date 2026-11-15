---
title: SPHEREx Chronoscope
emoji: 🔭
colorFrom: cyan
colorTo: indigo
sdk: docker
app_port: 7860
pinned: false
---

# 🔭 SPHEREx Chronoscope

**A Public-Facing 102-Band Near-Infrared Time-Domain Discovery Engine for NASA's SPHEREx Mission**  
*Built for the 2026 NASA Space Apps Challenge — "Planet X and SPHEREx"*

---

## Overview

Since 2025, NASA's **SPHEREx** space telescope has been mapping the entire sky every six months across **102 near-infrared spectral bands (0.75–5.00 µm)** using six Linear Variable Filter (LVF) detector arrays, returning images of more than a billion objects. Fast-moving brown dwarfs, comets, asteroids, variable stars, and outer Solar System / Planet X candidates reveal themselves by shifting position or brightness between epochs—far too much data for astronomers to inspect alone.

**SPHEREx Chronoscope** turns raw Multi-Extension FITS (MEF) sky exposures into an interactive, browser-based time-domain comparator and spectrometer designed for both researchers and citizen scientists.

---

## Key Capabilities

- **Multi-Epoch Blink Comparator ("Little Video"):** Query any sky coordinate (decimal degrees, sexagesimal `HMS/DMS`, target name, or SIMBAD lookup) and animate multi-epoch sky patches (`QR1`, `DR1`, `QR2`, `QR3`) with Play/Pause, frame scrubbing, and `0.5–8.0 FPS` playback.
- **6-Array Inverse-Variance Co-Addition:** Co-add all 102 bands for maximum SNR (`~10.1×`) or isolate any individual detector array (**Arrays 1–6**, `0.75–5.00 µm`) to reveal ultra-cold ~250 K Y-dwarfs (such as **WISE 0855**) that vanish at short wavelengths and shine in thermal IR.
- **Sub-Pixel WCS Epoch Subtraction (`QR3 − α·DR1`):** Reprojects rotated and dithered epochs onto a unified North-up `TAN` WCS grid (`astropy.wcs` + `scipy.ndimage`) to cancel stationary stars—exposing moving objects as **red/blue dipoles** and variable stars as **monopoles**.
- **On-the-Fly 102-Band Spectroscopy:** Click any pixel on the image to extract its `0.75–5.00 µm` spectrum with `VARIANCE`-derived uncertainties, `DR1 vs QR3` epoch comparison, and molecular absorption markers ($\text{H}_2\text{O}$, $\text{CH}_4$, $\text{CO}_2$, $\text{CO}$).
- **Multi-Mission Overlays & Sky Context:** Overlays **Gaia DR3** (with 2016→2026 proper-motion vectors) and **AllWISE** catalogs inside **CDS Aladin Lite v3** (with an automatic interactive J2000 Sky-Context fallback on restricted networks).
- **Contamination Bitmasks & Provenance:** Decodes `FLAGS` bitmasks (`BAD_PIXEL`, `SATURATED`, `COSMIC_RAY`, `PERSISTENCE`, `ZODI_HIGH`, `STRAY_LIGHT`), displays zodiacal surface brightness (`MJy/sr`), and logs NASA IRSA SIAv2 query provenance.
- **Shareable URLs, `<iframe>` Embedding & FITS Export:** Supports deep-linked coordinates (`?ra=...&dec=...&fov=...`), 1-click citizen-science `<iframe>` embedding, WCS-aligned `.fits` cutout export, and runtime registration of future SPHEREx data releases (`config.yaml` / `+ Add Data Release`).

---

## Validated Challenge Test Targets

| Target | Category | J2000 Coordinates | Discovery Signature |
| :--- | :--- | :--- | :--- |
| **Barnard's Star** | High-PM Red Dwarf (M4V) | `17h57m48.498s`, `+04d41m36.11s` | ~10.39"/yr northward proper-motion dipole |
| **Epsilon Indi B** | Binary Brown Dwarf (T1+T6) | `22h04m10.52s`, `-56d46m57.7s` | ~4.71"/yr SE dipole + $\text{CH}_4$/$\text{H}_2\text{O}$ bands; wide FOV reveals Eps Indi A |
| **WISE 0855** | Ultra-Cold Y-Dwarf (~250 K) | `08h55m10.831s`, `-07d14m42.53s` | ~8.15"/yr westward dipole; faint in Band 1, bright in Bands 5–6 |
| **RW Aurigae** | Classical T Tauri Variable | `05h07m49.568s`, `+30d24m05.16s` | Stationary circumstellar dust dips/outbursts (monopole residual) |
| **R Draconis** | Mira AGB Pulsating Star | `16h32m40.23s`, `+66d45m17.9s` | ~245.5-day pulsation cycle + deep $\text{H}_2\text{O}$ & $\text{CO}$ bands |

---

## Tech Stack & Architecture

- **Backend & Astrophysics Pipeline:** Python 3.11, FastAPI, Uvicorn, Astropy (`SkyCoord`, `WCS`, `io.fits`, `io.votable`), NumPy, SciPy, Astroquery (VizieR Gaia DR3 & AllWISE), PyVO / HTTPX (NASA IRSA SIAv2), PyYAML, Pydantic.
- **Frontend & Visualization:** HTML5, Tailwind CSS, JavaScript, Plotly.js, CDS Aladin Lite v3.
- **Data Access:** Queries NASA/IPAC IRSA SIAv2 (`https://irsa.ipac.caltech.edu/SIA`, `COLLECTION="spherex_dr1"`) with strict timeouts and automatic fallback to local Multi-Extension FITS cubes (`data/benchmark_fits/`).

```text
spherex-chronoscope/
├── app/
│   ├── config.py               # YAML config, 102-band table & target registry
│   ├── benchmark_generator.py  # 6-extension MEF FITS generator (IMAGE/VAR/FLAGS/ZODI/BANDS)
│   ├── fits_processor.py       # WCS reprojection, 6-array co-add, subtraction & spectra
│   ├── irsa_client.py          # NASA IRSA SIAv2 protocol client & resilient fallback
│   ├── catalog_client.py       # Gaia DR3 & AllWISE cross-match + proper-motion propagation
│   └── main.py                 # FastAPI REST endpoints & FITS cutout export
├── static/
│   ├── index.html              # Mission-console UI
│   └── app.js                  # Blink player, Aladin Lite v3 / J2000 context & Plotly spectra
├── config.yaml                 # Externalized release collections & instrument specs
├── Dockerfile                  # Hugging Face Spaces / container deployment
└── requirements.txt
```

---

## Quick Start (Local)

```bash
python -m venv .venv
# Windows: .\.venv\Scripts\activate.bat | Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
python -m app.benchmark_generator
uvicorn app.main:app --reload --port 8000
```

Open **`http://127.0.0.1:8000/`** (or jump straight to a coordinate via URL query parameters: `http://127.0.0.1:8000/?ra=133.795129&dec=-7.245147&fov=5.0&view=subtract`).

---

## REST API & URL Parameters

- `GET /?ra=...&dec=...&fov=5.0&array=all&view=blink` — Deep-linked web UI
- `GET /api/explore` — Multi-epoch WCS-aligned images, subtraction, co-add, catalogs & flags
- `GET /api/spectrum` — On-the-fly 102-band spectrum at any `(x, y)` pixel across all epochs
- `GET /api/export-fits` — Downloadable WCS-aligned `.fits` cutout (epoch or difference image)
- `POST /api/collections` — Register new SPHEREx IRSA data releases dynamically