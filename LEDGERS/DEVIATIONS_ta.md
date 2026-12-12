# Deviations log — 261212TA

Each entry is written before the affected analysis runs.

## D-01 (2026-12-12, clarifications after parsing, before any outcome was computed)
1. Internal-medicine clinics with no parseable session time (1,858 of 51,518; 3.6 %) are excluded from the primary set (they cannot be placed in the week grid).
2. Mesh cells: 2020 census 500 m cells with total population > 0; centroids from the standard mesh code; population as published (cells merged for confidentiality keep their published counts).
3. Cell municipality (bootstrap cluster) = municipality code of the nearest clinic of any kind in the facility file.
4. H3 procedure: for each split, the 47 prefectures are divided at random into halves; a single ρ is fitted by maximum likelihood on training cells × W-slots (k = 2…20) with p_t = the test cell's prefecture slot-specific open share of primary clinics; the mean out-of-sample log-likelihood difference (beta-binomial − independence) per cell-slot is computed on the test half. Reported: mean over 50 splits with the 0.5–99.5 percentiles over splits as the interval.
5. H4 tertiles: unweighted tertiles of cell population among cells with static access; G_c = 1 − (share of W slots with slot access); population-weighted means by tertile.

## D-02 (2026-12-12, sensitivity S1 coding; confirmatory results unaffected)
The official data dictionary (MHLW 医療情報ネット オープンデータ定義書, 001306376.xlsx) codes the closure flags as 0 = closed (休診), 1 = open (診療). A first run of sensitivity S1 treated any non-empty flag as a closure; it was discarded and S1 was rerun with 0 = closed. Primary analyses do not use these flags. Facility files contain a small number of duplicated IDs; the first record per ID is kept (affects coordinates lookup only).

## D-03 (2026-12-12, post hoc sensitivity S5; not preregistered)
Figure inspection after the confirmatory runs showed small non-zero night-time coverage. The hours file contains a few internal-medicine sessions with start = end or with a span of 12 h or more (e.g. 19:00–07:00; about 0.1-0.3 % of day-sessions). The primary analysis keeps them as published. Post hoc sensitivity S5 drops these sessions and recomputes H1, H4 and mean G_W. S5 is reported as post hoc.
