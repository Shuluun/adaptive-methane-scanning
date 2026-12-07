# Analysis code for the STFC archive replays

I wrote this code for the replays described in [`docs/archive-replays.md`](../docs/archive-replays.md). It is copied unchanged from my local research workspace as of 2026-12-07. Generated outputs and the raw archives are not included. The scripts locate files relative to that workspace: `ROOT` is two levels above each script, raw data are read from `ROOT/data/raw/...`, and results go to new `ROOT/outputs/<study>_<date>_<run>/` folders. To run them here, recreate that layout.

## Data (not redistributed)

Both archives are public under CC BY 4.0. Download them from the provider and check the SHA-256 values before running anything.

| Archive | Citation | Expected local path | SHA-256 |
| --- | --- | --- | --- |
| Chilbolton controlled releases, 2017 | Damien Weidmann, STFC, DOI [10.5286/edata/738](https://doi.org/10.5286/edata/738) | `data/raw/stfc_chilbolton_2017/compressed_data_file.zip` | `c93a2a8f8fb3c6eaf69096b7f50a796e909e0ba9bfdf9bcf0ab36342b9e85e4b` |
| MIRICO open-path, June 2021 | Damien Weidmann, STFC, DOI [10.5286/edata/919](https://doi.org/10.5286/edata/919) | `data/raw/stfc_mirico_2021/June_2021_dataset.nc` | `7c72b4f7a4e1eb3c9ea9a6f590e81606fedebe9c4e7e6ada7fc43727ea26c585` |
| MIRICO, July 2021 | same | `.../July_2021_dataset.nc` | `21038ea6a25bf14f0be2c06a2106e67c4238fd5200491416a5cacbcd76aff46c` |
| MIRICO, August 2021 | same | `.../August_2021_dataset.nc` | `de43f5a44532b2c9f2fb0b281a868a6d0830ea17e247ff8584491e889e091e5b` |
| MIRICO, September 2021 | same | `.../September_2021_dataset.nc` | `1e7f93cfbdefb9ac763a1d07a29041a7966c03a09c78291826f1ae49cf842f3a` |

MIRICO split (UTC, left-closed): development 2021-06-14 to 07-31, validation 08-01 to 08-20, sealed 08-21 to 09-12.

## Folders

| Folder | Study | Main entry points | Output folder it writes |
| --- | --- | --- | --- |
| [`stfc_timescales/`](stfc_timescales/) | Signal timescales and wind-driven drift at both sites | `analyze.py`, `chilbolton.py`, `mirico.py`, `continue_*.py`, `verify.py` | `stfc_timescales_20261206_00{1,2}` |
| [`scan_design/`](scan_design/) | Region-of-interest and revisit design model fitted on STFC profiles | `scan_design.py`, `fit_predict.py`, `draw_design.py`, test `test_scan_design.py` | `scan_design_20261206_001` |
| [`mirico_replay/`](mirico_replay/) | First MIRICO path-selection replay | `replay.py`, `verify_primary.py`, `quick_checks.py` | `mirico_replay_20261206_001` |
| [`mirico_decomp/`](mirico_decomp/) | Three-way decomposition of the replay gain | `replay.py`, `summarize.py`, `verify.py`, `plot_decomp.py` | `mirico_decomp_20261206_001` |
| [`m1_tau_index/`](m1_tau_index/) | OU timescale and Whittle-index scheduling (M1): week 1, revisit-cap development, frozen week-2 protocol and the one-time sealed run | `ou_age.py`, `mirico_m1.py`, `cap_dev.py`, `week2_m1.py` (`synthetic`, `development`, `freeze`, `sealed`), `week2_verify.py` | `m1_tau_index_20261206_001`, `m1_tau_cap_20261206_001`, `m1_week2_20261206_001` |
| [`m1_sealed_exploratory/`](m1_sealed_exploratory/) | Post-hoc paired intervals for MIX/MIXW against age-only schedules on the sealed segment (exploratory) | `signal_vs_age.py` | `m1_sealed_exploratory_20261207_001` |

The week-2 runner `week2_m1.py` had SHA-256 `f76cb568…` when it was frozen. Its `sealed` mode refuses to run if a sealed output folder already exists or if the freeze manifest hash does not match. The sealed results are in [`evidence/`](../evidence/).

The `.mjs`, `.ps1` and slide files build the figures and slides I showed at lab meetings. They do not affect any result.

## Notes

- Python 3.13 with numpy, pandas, scipy and matplotlib. I set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1` for every run.
- `scan_design/fit_predict.py` also hashes three documents from team repositories, and it uses timing constants from the GasLeakScene simulator for one illustrative table. Those documents and the simulator are not in this repository. The STFC results do not depend on them.
- `stfc_timescales/continue_wind.py` lists a PlumeScanner script as a provenance input. That script is in [`PlumeScanner/scripts/`](../PlumeScanner/scripts/).
- The cross-revisit confirmation check (M2) analyses runs from a private team simulator. It is not included here.
