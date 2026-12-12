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

## D-04 (2026-12-12, after an internal mock review; written before the analyses below were run)
Corrections and disclosures:
1. Count correction to D-01: 51,518 − 49,670 = 1,848 clinics were excluded (not 1,858). The inclusion rule as coded is "at least one half-hour slot fully covered by a parsable session".
2. H1 and H4 were computed as specified in §3/§5 (G = static coverage − slot coverage on the whole population); the manuscript will define G this way.
3. H2 is computed over cells with k ≥ 2 clinics within r, as §3 specifies; the permutation P value is (1 + #{null ≥ observed}) / (1 + 500).
4. H3 interval: §5 specified "interval by bootstrap"; the analysis reported the 0.5–99.5 percentiles over the 50 splits. This is a deviation. A municipality-cluster bootstrap of the per-split test log-likelihood difference (one split, 2,000 replicates) will be added.
5. k_eff will be reported as specified in §4 (k_eff = log P / log(1 − p), with p the national open share in W); the slot-specific comparison used in draft 1 is reported as secondary and labelled as such.
Preregistered analyses not yet run, to be run now: H5 (H1–H4 on 2024-12-01, plus H2 and H3), 2025-06-01 and 2025-12-01 snapshots (H1, H4), S2 hospital outpatient internal-medicine departments added, S4 reception times, data-currency descriptive (unchanged weekly schedules across the four snapshots), holiday coverage (descriptive).
Post hoc (exploratory, labelled as such): E1 general internal medicine only (department name exactly 内科); E2 synchrony null permuting within municipality; E3 beta-binomial ρ fitted by k band (2–4, 5–8, 9–20, 21–50) and all-closed share for k > 20; E4 H4 within strata of k (1, 2–4, ≥5); E5 counterfactual staggering of Thursday-afternoon half days to a random other weekday afternoon within municipality (20 draws); E6 completeness: clinics with usable hours vs all clinics in the facility file.

## D-05 (2026-12-12, before E5 and before the final H3 run)
1. E5 is implemented as: each clinic that is closed throughout Thursday 14:00–17:30 and open throughout 14:00–17:30 on Monday, Tuesday, Wednesday and Friday moves its closed afternoon to one of those four days drawn at random and independently per clinic (20 draws). The phrase "within municipality" in D-04 is withdrawn.
2. In H3, p for each cell is the slot-specific open share of the cell's own prefecture (prefecture of the nearest clinic of any department), as stated in D-01.

## D-06 (2026-12-12, after a second internal review; written before the analyses below were run)
Disclosures:
1. Timing: D-01 to D-03 were written in the local log during the analysis but were committed to the public repository (f443ecd, 13:04 UTC) after the first confirmatory runs (cache files from 12:38 UTC). Their timing relative to the analyses therefore cannot be verified from the repository; the article states this.
2. H2 inference uses the permutation test defined in §3 of the plan, not the cluster bootstrap named generically in §5.
3. Sensitivity S2 added only the internal-medicine departments of hospitals; the plan said "all hospital outpatient departments". Both versions will be reported.
4. k_eff with the national open share (D-04.5) was fixed after the data were seen; it is not described as preregistered.
5. The H3 bootstrap interval (D-04.4) was added after review; the split range was the original analysis.
Analyses to be run now: S5 (D-03) inside the reproducible pipeline; S2 with all hospital departments; descriptive outputs for every number in the text (gap concentration by k, H4 tertile populations and median k, decile table); equivalent number of independent clinics against slot-specific independence (secondary); count of clinics matched only through psychosomatic medicine (shinryo-naika); in the counterfactual, coverage on other weekday afternoons is reported alongside Thursday.

## D-07 (2026-12-13, added secondary analyses; written and committed before any outcome file was downloaded)
Purpose: test whether time-of-week access gaps are associated with after-hours care use, and assess bias from clinics missing in the open data. Ecological, secondary, not confirmatory.

Exposures (per prefecture, from the primary June 2026 access matrix; each cell assigned to the prefecture of its nearest clinic of any department):
- X1 = population-weighted share of daytime slots (Mon–Sat 09:00–17:30) without an open internal-medicine clinic within 4 km, all residents (cells without static access count as 100%).
- X2 = the same for weekday evenings (Mon–Fri 18:00–21:00, 30 slots).
Outcomes (per 1,000 residents, 2020 census population):
- Y1 = NDB Open Data, 11th release (with public-expense receipts), prefecture-level claim counts of the out-of-hours, holiday, and late-night add-ons (時間外加算, 休日加算, 深夜加算, including the special out-of-hours add-on) to first-visit and revisit fees (初診料, 再診料, 外来診療料), summed.
- Y2 = FDMA, persons transported by ambulance with mild severity (軽症) by prefecture, latest edition of the annual report (2024 data).
Covariates: share of population aged ≥65 years; log of the population-weighted mean population of 500 m cells (experienced density).
Model: OLS of each outcome on one exposure plus both covariates, HC3 standard errors, 95% CIs; Spearman correlation reported alongside. Hypotheses: H6 X1→Y1 > 0; H7 X2→Y1 > 0; H8 X1→Y2 > 0; Holm correction across the 3 tests (two-sided α = .05). Exposures and outcomes are standardised (z scores) for reporting.
Missing clinics: prefecture coverage ratio = clinics in the facility file / general clinics in the MHLW dynamic survey (end of May 2026). Report its range, its Spearman correlation with X1, and H1/H4 recomputed in prefectures with ratio at or above the median.

## D-08 (2026-12-13, before final manuscript)
1. The first confirmatory run (before D-04) used a cell-to-municipality file built from internal-medicine clinics only (1,758 clusters) and gave H1 99% CI 1.80–2.52, H4 22.70–25.03, H3 gain 0.0046 (row-level likelihood, prefecture of the first clinic within reach). The reproducible pipeline assigns cells to the municipality of the nearest clinic of any department (1,755 clusters) and gives H1 1.77–2.52, H4 22.65–25.08, H3 0.0049; point estimates of H1, H2 and H4 are identical. The article reports the pipeline values and states the first-run values.
2. The plan (§4) stated that k_eff is bounded as k → ∞ for ρ > 0. This is incorrect: P(all closed) decays like k^(−α), so k_eff grows without bound but only logarithmically in k. The article states the correct behaviour.
3. The numerical check of the identity and the simulation check are added to the pipeline (task "verify"); figure code is added (code/ta_figures.py).

## D-09 (2026-12-13, distance error found by final audit; written before any rerun)
The projection in ta_core.km() (x = longitude × cos[latitude] × 111.32, y = latitude × 110.57) is centred on longitude 0°, so near 139°E it shears distances: the "4 km" neighbourhood reached about 2 km in some directions and up to about 8.6 km in others. The plan (§3) specified great-circle distance. All analyses are rerun with great-circle distance, implemented as Euclidean chord distance on the sphere (earth radius 6,371.0088 km; chord threshold 2R·sin(r/2R)), which selects exactly the points within great-circle distance r. Every result in the article is replaced by the rerun; the earlier values are kept in the repository history. Other corrections recorded at the same time: D-08 was committed after the verification task and figure script had been run (21:10 vs 21:13 UTC); the slot-specific equivalent-clinic measure was first computed before D-04; the outcome definition in D-07 was implemented with the infant and paediatric versions of the same add-ons (33 items), which D-07 did not list explicitly.

## Note on dates (2026-12-13)
Dates in entry headings are Japan Standard Time (UTC+9); git commit timestamps are shown in UTC. D-07 to D-09 are dated 2026-12-13 JST and were committed on 2026-12-12 UTC.

## D-10 (2026-12-13 JST; secondary-medical-area outcome analysis, committed before the area-level outcome file is opened)
Purpose: retest the access-gap/out-of-hours-care association (D-07) with ~330 secondary medical areas instead of 47 prefectures. Ecological, secondary, not confirmatory.
Units: secondary medical areas as defined on 1 April 2024 (MHLW municipality–area correspondence table, 001741420.pdf). Each 500 m cell is assigned to the municipality of its nearest clinic of any department (as for the bootstrap clusters) and then to that municipality's area. Areas with no populated cell are dropped.
Exposures (per area, primary June 2026 access matrix, great-circle 4 km): X1 = population-weighted share of daytime slots (Mon–Sat 09:00–17:30) without an open internal-medicine clinic, all residents (no clinic within 4 km = 100%); X2 = the same for weekday evenings (Mon–Fri 18:00–21:00).
Outcome: Y1 = NDB Open Data 11th release (with public-expense claims, FY2024), "初再診料_二次医療圏別算定回数", the same 33 outpatient out-of-hours, holiday, late-night and special out-of-hours add-on items (including infant and paediatric versions) used in D-07, summed, per 1,000 residents (2020 census). Suppressed counts (<10) set to 0. NDB areas refer to the location of the treating facility.
Covariates: share aged ≥65; log population-weighted mean cell population.
Primary model: OLS of z-scored Y1 on z-scored exposure and covariates with prefecture fixed effects; standard errors clustered by prefecture (47 clusters, CR1 with small-sample t on 46 df); 95% CIs. H9: X1→Y1 > 0; H10: X2→Y1 > 0; Holm correction across the 2 tests, two-sided α = .05.
Secondary: (a) the same model without prefecture fixed effects (HC3); (b) adding hospitals with any outpatient department per 100,000 residents (Medical Information Net hospital file, June 2026) as a covariate; (c) Spearman correlations. Reported whatever the result.

## D-11 (2026-12-13 JST; linkage correction found by review; written before rerun)
The NDB area-level table uses the secondary medical areas in force before 2024 for Akita prefecture (8 areas, codes 0501–0508), whereas the municipality–area table of April 2024 has 3 Akita areas. Joining by code mislinked Akita. Correction: NDB areas are mapped to 2024 areas through municipalities, using the April 2021 municipality–area correspondence (MHLW 001238145.pdf) for the old codes; an old area whose municipalities all fall in one 2024 area is added to that area. The check is applied to every prefecture, not only Akita. The area analysis (D-10) is rerun; earlier area results are superseded. Also corrected: Table 3 footnote (area model uses prefecture-clustered errors), the source model of the hospital coefficient, and the range of deviation entries cited (D-01 to D-11).
