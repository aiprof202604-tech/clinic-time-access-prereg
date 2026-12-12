# Statistical analysis plan (preregistration) — 261212TA v1

**Working title.** Open on the map, closed on the clock: a nationwide time-of-week census of clinic access in Japan.

**Author.** Hiroyuki Tajima (ORCID 0000-0003-3817-4455). Prepared with AI assistance (Anthropic Claude); all decisions are the author's responsibility.

**Ethics.** Public, facility-level open data (MHLW 医療情報ネット, CC BY) and area-level census counts (e-Stat). No individual data, no human participants; outside the scope of Japan's Ethical Guidelines for Life Science and Medical Research Involving Human Subjects. No ethics review required.

**Data status at commit time.** The input files listed in §2 have been downloaded (`code/ta_fetch.py`). Only the header line (column names) of the 2026-06-01 hospital facility file and clinic hours file, and the two header lines of two mesh files, have been read. No record has been tabulated, mapped or summarised.

## 1. Question

Spatial access measures count facilities within a distance and ignore when they are open. If neighbouring clinics close at the same times (Thursday and Saturday afternoons, Sundays and holidays in Japan), the number of clinics a resident can actually reach at a given hour is smaller than the static count suggests, and the shortfall is not spread evenly. We measure, for every populated 500 m cell in Japan and every half-hour of the week, whether an internal-medicine clinic within a fixed distance is open, and we test whether closures are synchronised beyond what the national schedule mix alone produces.

## 2. Data

- MHLW 医療情報ネット (ナビイ) open data, snapshots 2024-12-01, 2025-06-01, 2025-12-01, 2026-06-01: hospital and clinic facility files (ID, coordinates, prefecture/municipality code, nth-week closure flags, holiday closure) and speciality-hours files (ID × department × session: start/end times for Mon–Sun and holidays).
- e-Stat 2020 Population Census, 500 m mesh (statsId T001142): total population, population aged 0–14 and 65+.
- Primary snapshot: 2026-06-01. Others: stability analysis (H5).

## 3. Definitions (fixed now)

- **Week grid.** 7 days × 48 half-hour slots (00:00–24:00); holidays treated separately (descriptive only).
- **Open.** A facility is open in slot s of day d if, for the department set under study, any session has start ≤ slot start and end ≥ slot end (times parsed as HH:MM; sessions crossing midnight split). Sessions with unparseable or missing times are dropped and counted.
- **Primary department set.** 内科 (any department name containing 内科) at clinics (診療所). Secondary: 小児科 (paediatrics) with population aged 0–14; all hospital outpatient departments are excluded from the primary analysis and added in sensitivity S2.
- **Regular week.** Primary analysis ignores nth-week closures (第n週休診); sensitivity S1 applies them as a 1/5–weighted closure per flagged week.
- **Static access.** A cell has static access if ≥1 primary clinic (open in any slot of the regular week) lies within r = 4 km (great-circle distance from the cell centroid). Secondary radii 2 km and 8 km.
- **Slot access.** A cell has access in slot (d, s) if ≥1 primary clinic within r is open in that slot.
- **Coverage.** Population-weighted share of cells with access. **Temporal gap** G(d, s) = static coverage − slot coverage (percentage points).
- **Weekday daytime window W.** Mon–Sat, slots 09:00–17:30.
- **Synchrony ratio.** For cell c with k ≥ 2 clinics within r, observed all-closed indicator A_c(d, s) versus its expectation under independence Π_i (1 − o_i(d, s)) is not defined per slot for deterministic schedules; synchrony is therefore assessed against a permutation null: schedules (whole weekly open-matrix) are permuted at random among the primary clinics of the same prefecture, keeping locations fixed (500 permutations, seed 261212). S = observed population-weighted all-closed share in W / mean null share.

## 4. Exact model (to be stated and verified in the paper)

If the k clinics near a cell are each open with probability p in a slot and their closures are exchangeable with intra-class correlation ρ (beta-binomial), P(all closed) = B(α, β + k) / B(α, β) with α = p(1 − ρ)/ρ, β = (1 − p)(1 − ρ)/ρ; the effective number of independent clinics is k_eff = log P(all closed) / log(1 − p), which is bounded as k → ∞ for ρ > 0. The formula is verified symbolically and by simulation before use (kit step 31).

## 5. Confirmatory hypotheses

Inference: cluster bootstrap over municipalities (市区町村コード), 2,000 replicates, seed 261212, 99 % percentile intervals. "Supported" = interval excludes the null value in the stated direction.

- **H1 (Thursday effect).** Mean G over Thursday 14:00–17:30 minus mean G over Mon/Tue/Wed/Fri 14:00–17:30 > 0.
- **H2 (spatial synchrony).** S > 1 in window W (closures of neighbouring clinics coincide more than the prefecture's schedule mix implies).
- **H3 (the bounded-k law fits).** Across cells grouped by k (k = 2…20), the beta-binomial model with one prefecture-level ρ fitted on half of prefectures predicts the all-closed share in the other half better than the independence model (mean out-of-sample log-likelihood difference > 0; 2-fold split repeated 50 times, interval by bootstrap).
- **H4 (rural penalty).** Mean G over W is larger in the lowest tertile of cell population density than in the highest tertile (difference > 0).

## 6. Secondary and sensitivity (pre-specified, not confirmatory)

- H5 stability: H1–H4 point estimates recomputed on the 2024-12-01 snapshot; reported side by side.
- Elderly-weighted (65+) and child-weighted (paediatrics, 0–14) coverage curves.
- S1 nth-week closures applied; S2 hospital outpatient departments added; S3 radii 2 km and 8 km; S4 sessions with reception (受付) times instead of consultation times.
- Data currency: share of facilities whose record is unchanged across all four snapshots (descriptive; the regular-report rate for FY2024 was 72.4 % nationally per MHLW).

## 7. Deviations

Any change after data are opened is logged in `LEDGERS/DEVIATIONS_ta.md` before the affected analysis runs.

## 8. Software

Python 3 (pandas, numpy, scipy). Spatial counts by k-d tree on projected coordinates. Code resumable, parallel, with progress output.
