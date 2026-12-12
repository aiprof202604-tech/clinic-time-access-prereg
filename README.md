# 261212TA — time-of-week access to clinics in Japan

Preregistration repository. `LEDGERS/SAP_ta_v1.md` is the analysis plan, committed before any record was tabulated. `code/ta_fetch.py` downloads the public inputs (MHLW 医療情報ネット open data, CC BY; e-Stat 2020 census 500 m mesh). Deviations are logged in `LEDGERS/DEVIATIONS_ta.md`.

Author: Hiroyuki Tajima (ORCID 0000-0003-3817-4455). No individual data; no ethics review required.

## Reproducing the results

1. `python code/ta_fetch.py` — download the inputs into `raw/` (resumable, parallel, with progress).
2. `python code/ta_confirm.py` — run every analysis; each task writes `results_json/<task>.json` and is skipped if it already exists (resume). Tasks: `inputs primary h2 h3 sens h5_2024 snapshots currency holiday explore added outcome verify`. Figures: `python code/ta_figures.py OUTDIR`. Edit `ROOT` in `code/ta_core.py` to point to your working folder. Needs about 8 GB of memory.

`results/` holds the JSON outputs reported in the article. `results/h3_rowlevel_firstclinic.json` is an earlier H3 run (row-level likelihood, prefecture taken from the first clinic within reach) kept for transparency; the article reports `h3.json` (aggregated exact likelihood, the cell's own prefecture, D-05).
