from __future__ import annotations

from pathlib import Path
from typing import Any
import threading

import numpy as np
import yaml

ROOT_DIR = Path(__file__).resolve().parent.parent
CONFIG_PATH = ROOT_DIR / "config.yaml"
_CONFIG_LOCK = threading.Lock()


def load_config() -> dict[str, Any]:
    with _CONFIG_LOCK:
        with open(CONFIG_PATH, "r", encoding="utf-8") as fh:
            return yaml.safe_load(fh)


def save_config(cfg: dict[str, Any]) -> None:
    with _CONFIG_LOCK:
        with open(CONFIG_PATH, "w", encoding="utf-8") as fh:
            yaml.safe_dump(cfg, fh, sort_keys=False)


def get_benchmark_dir() -> Path:
    cfg = load_config()
    path = ROOT_DIR / cfg["paths"]["benchmark_dir"]
    path.mkdir(parents=True, exist_ok=True)
    return path


def get_cache_dir() -> Path:
    cfg = load_config()
    path = ROOT_DIR / cfg["paths"]["cache_dir"]
    path.mkdir(parents=True, exist_ok=True)
    return path


def get_collections() -> list[dict[str, Any]]:
    return load_config()["irsa"]["collections"]


def add_or_update_collection(entry: dict[str, Any], persist: bool = True) -> list[dict[str, Any]]:
    cfg = load_config()
    collections = cfg["irsa"]["collections"]
    updated = False
    for idx, item in enumerate(collections):
        if item["epoch_id"].upper() == entry["epoch_id"].upper():
            collections[idx] = entry
            updated = True
            break
    if not updated:
        collections.append(entry)
    collections.sort(key=lambda c: float(c["mjd"]))
    if persist:
        save_config(cfg)
    return collections


def get_band_table() -> list[dict[str, Any]]:
    """Build the canonical 102 SPHEREx spectral channels across the 6 detector arrays."""
    cfg = load_config()
    arrays = cfg["instrument"]["arrays"]
    band_rows: list[dict[str, Any]] = []
    global_idx = 0
    for arr in arrays:
        n_ch = int(arr["n_channels"])
        edges = np.geomspace(float(arr["lambda_min_um"]), float(arr["lambda_max_um"]), n_ch + 1)
        centers = 0.5 * (edges[:-1] + edges[1:])
        widths = edges[1:] - edges[:-1]
        for ch_i in range(n_ch):
            band_rows.append(
                {
                    "band_idx": global_idx,
                    "array_id": int(arr["array_id"]),
                    "array_name": arr["name"],
                    "channel_in_array": ch_i + 1,
                    "lambda_um": round(float(centers[ch_i]), 5),
                    "dlambda_um": round(float(widths[ch_i]), 5),
                    "exptime_s": 112.5,
                }
            )
            global_idx += 1
    return band_rows


def get_targets() -> list[dict[str, Any]]:
    return load_config()["targets"]


def match_target_by_name(query: str) -> dict[str, Any] | None:
    q = query.strip().lower().replace("'", "").replace("-", " ").replace("_", " ")
    aliases = {
        "barnard": "barnards_star",
        "barnards star": "barnards_star",
        "eps indi": "epsilon_indi_b",
        "eps indi b": "epsilon_indi_b",
        "epsilon indi": "epsilon_indi_b",
        "epsilon indi b": "epsilon_indi_b",
        "wise 0855": "wise_0855",
        "wise0855": "wise_0855",
        "wise j0855": "wise_0855",
        "rw aur": "rw_aurigae",
        "rw aurigae": "rw_aurigae",
        "r dra": "r_draconis",
        "r draconis": "r_draconis",
    }
    if q in aliases:
        slug = aliases[q]
        for target in get_targets():
            if target["slug"] == slug:
                return target
    for target in get_targets():
        t_clean = target["name"].lower().replace("'", "")
        if q == t_clean or q == target["slug"]:
            return target
    return None