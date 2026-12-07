"""Load the four public NetCDF files associated with STFC DOI 10.5286/edata/919."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import netcdf_file


FILES = (
    "June_2021_dataset.nc",
    "July_2021_dataset.nc",
    "August_2021_dataset.nc",
    "September_2021_dataset.nc",
)
DATA_COLS = {
    "TIME_STAMP_DAYS": "julian_day",
    "RETRO_ID": "path",
    "CH4_CONC_PPM": "ch4_ppmv",
    "CH4_CONC_ERROR_PPM": "error_ppmv",
    "WIND_MAG_M_S": "wind_speed_ms",
    "WIND_DIR_DEG": "wind_direction_deg",
    "PRESS": "pressure_torr",
    "TEMP": "temperature_k",
}


def load_mirico(raw_root: str | Path) -> pd.DataFrame:
    """Read a MIRICO dataset directory or its parent, returning naive UTC times.

    Wind x and y point north and east and encode the incoming direction.
    Use the opposite vector for travel direction. Neither wind column is a
    stand-alone 1 Hz series. The loader leaves outlier decisions to analysis.
    """
    raw_root = Path(raw_root)
    dataset_dir = raw_root / "stfc_mirico_2021"
    if dataset_dir.is_dir():
        raw_root = dataset_dir

    parts = []
    for filename in FILES:
        with netcdf_file(raw_root / filename, mmap=False) as dataset:
            columns = {
                output_name: np.array(
                    dataset.variables[archive_name].data,
                    dtype=np.int64 if archive_name == "RETRO_ID" else np.float64,
                )
                for archive_name, output_name in DATA_COLS.items()
            }
        parts.append(pd.DataFrame(columns))

    table = pd.concat(parts, ignore_index=True).drop_duplicates()
    keys = ["julian_day", "path"]
    if table.duplicated(keys).any():
        raise ValueError("MIRICO files disagree for a shared (Julian day, path) key")
    table["time"] = pd.to_datetime(table["julian_day"], origin="julian", unit="D").astype("datetime64[ns]")
    angle = np.deg2rad(table["wind_direction_deg"])
    table["wind_x_ms"] = table["wind_speed_ms"] * np.cos(angle)
    table["wind_y_ms"] = table["wind_speed_ms"] * np.sin(angle)
    return table.sort_values(["time", "path"], ignore_index=True)
