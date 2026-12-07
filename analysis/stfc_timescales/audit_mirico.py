"""Audit the four immutable STFC MIRICO NetCDF exports."""

import argparse
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.io import netcdf_file


FILENAMES = [f"{month}_2021_dataset.nc" for month in ("June", "July", "August", "September")]
VARIABLES = {
    "TIME_STAMP_DAYS": "Julian day",
    "CH4_CONC_PPM": "ppm, path-averaged methane concentration",
    "CH4_CONC_ERROR_PPM": "ppm, random measurement error",
    "RETRO_ID": "integer retroreflector ID",
    "WIND_MAG_M_S": "m/s",
    "WIND_DIR_DEG": "degrees from true north",
    "PRESS": "Torr",
    "TEMP": "K",
}


def quantiles(data):
    levels = (0, 1, 5, 25, 50, 75, 95, 99, 100)
    if data.size == 0:
        return {}
    return dict(zip(map(str, levels), np.percentile(data, levels).round(6).tolist()))


def verify_download(path, record):
    with path.open("rb") as source:
        sha256 = hashlib.file_digest(source, "sha256").hexdigest()
    size_bytes = path.stat().st_size
    if sha256 != record["sha256"] or size_bytes != record["size_bytes"]:
        raise ValueError(f"Download log mismatch for {path}")
    return size_bytes, sha256


def audit_month(path, record):
    size_bytes, sha256 = verify_download(path, record)
    with netcdf_file(path, mmap=False) as dataset:
        if set(dataset.variables) != set(VARIABLES):
            raise ValueError(f"Unexpected NetCDF variables in {path.name}")
        if len({variable.shape for variable in dataset.variables.values()}) != 1:
            raise ValueError(f"NetCDF variables have different shapes in {path.name}")
        dimensions = dict(dataset.dimensions)
        metadata = {}
        arrays = {}
        for name, variable in dataset.variables.items():
            values = variable.data
            arrays[name] = values
            valid = np.isfinite(values)
            finite_values = values[valid]
            metadata[name] = {
                "archive_type": str(values.dtype),
                "dimensions": list(variable.dimensions),
                "shape": list(values.shape),
                "unit_from_stfc_item": VARIABLES[name],
                "attribute_names": sorted(variable._attributes),
                "nonfinite": int(np.count_nonzero(~valid)),
                "finite_min": float(finite_values.min()),
                "finite_max": float(finite_values.max()),
            }
        global_attribute_names = sorted(dataset._attributes)

    jd = arrays["TIME_STAMP_DAYS"]
    retro = arrays["RETRO_ID"]
    theta = arrays["WIND_DIR_DEG"]
    wind_speed = arrays["WIND_MAG_M_S"]
    ch4 = arrays["CH4_CONC_PPM"]
    delta = np.diff(jd) * 86400
    sorted_delta = np.diff(np.unique(jd)) * 86400
    # Treat the astronomical Julian timestamp as UTC for reporting dates; the
    # archive itself supplies no per-variable timezone or timescale attribute.
    calendar = pd.to_datetime(jd[[0, -1]].astype(float), unit="D", origin="julian", utc=True)
    if not np.isfinite(jd).all():
        raise ValueError(f"Nonfinite timestamp in {path.name}")
    pair_key = np.rec.fromarrays([jd, retro], names=["julian", "retro"])
    unique_keys, counts = np.unique(pair_key, return_counts=True)
    distinct_rows = np.unique(np.rec.fromarrays(list(arrays.values()), names=list(arrays)))
    distinct_value_keys = np.rec.fromarrays(
        [distinct_rows["TIME_STAMP_DAYS"], distinct_rows["RETRO_ID"]], names=["julian", "retro"]
    )
    _, distinct_value_counts = np.unique(distinct_value_keys, return_counts=True)
    path_records = {}
    for retro_id in np.unique(retro):
        rows = retro == retro_id
        path_jd = np.unique(jd[rows])
        path_records[int(retro_id)] = {
            "rows": int(rows.sum()),
            "first_utc": pd.to_datetime(float(path_jd[0]), unit="D", origin="julian", utc=True).isoformat(),
            "last_utc": pd.to_datetime(float(path_jd[-1]), unit="D", origin="julian", utc=True).isoformat(),
            "revisit_seconds_percentiles": quantiles(np.diff(path_jd) * 86400),
        }
    return {
        "file": path.name,
        "size_bytes": size_bytes,
        "sha256": sha256,
        "rows": len(jd),
        "netcdf_dimensions": dimensions,
        "global_attribute_names": global_attribute_names,
        "variable_metadata": metadata,
        "first_utc": calendar[0].isoformat(),
        "last_utc": calendar[-1].isoformat(),
        "nonincreasing_adjacent_timestamp_pairs": int(np.count_nonzero(delta <= 0)),
        "duplicate_julian_path_pairs": len(pair_key) - len(unique_keys),
        "repeated_key_groups": int(np.count_nonzero(counts > 1)),
        "duplicate_identical_rows": len(jd) - len(distinct_rows),
        "duplicate_conflicting_key_groups": int(np.count_nonzero(distinct_value_counts > 1)),
        "adjacent_rows_seconds_percentiles": quantiles(delta),
        "sorted_unique_timestamp_seconds_percentiles": quantiles(sorted_delta),
        "adjacent_rows_within_7_67_seconds": int(np.count_nonzero((delta > 0) & (delta <= 7.67))),
        "adjacent_rows_at_most_1_1_seconds": int(np.count_nonzero((delta > 0) & (delta <= 1.1))),
        "adjacent_rows_over_30_seconds": int(np.count_nonzero(delta > 30)),
        "wind_direction_outside_0_360": int(np.count_nonzero((theta < 0) | (theta > 360))),
        "wind_speed_below_zero": int(np.count_nonzero(wind_speed < 0)),
        "wind_speed_over_50_m_s": int(np.count_nonzero(wind_speed > 50)),
        "ch4_at_or_below_zero": int(np.count_nonzero(ch4 <= 0)),
        "path_records": path_records,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True, help="Directory of verified original NetCDF files")
    parser.add_argument("--downloads", type=Path, required=True, help="JSON Lines download log")
    parser.add_argument("--output", type=Path, required=True, help="Write machine-readable audit JSON here")
    args = parser.parse_args()

    downloads = {}
    for line in args.downloads.read_text(encoding="utf-8-sig").splitlines():
        info = json.loads(line)
        if info["curl_exit"] == 0:
            downloads[info["file"]] = info

    result = {
        "dataset": "STFC MIRICO operational gas facility",
        "dataset_author": "Damien Weidmann",
        "doi": "10.5286/edata/919",
        "license": "CC BY 4.0",
        "source": "https://edata.stfc.ac.uk/items/5559b834-6044-43f5-bb96-f458f3153a95",
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
        },
        "files": [audit_month(args.raw / name, downloads[name]) for name in FILENAMES],
    }
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
