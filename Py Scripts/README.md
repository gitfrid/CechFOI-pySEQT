# RMST Research & Methodological Comparisons

Sequential target-trial emulation of survival after the first COVID-19 vaccine dose — Czech FOI data, <br>one estimator, run two ways: with custom data preparation (AC) and with trial emulation by [pySEQTarget](https://github.com/CausalInference/pySEQTarget) (AD).

**AC and AD are not independent methods.** In AD, pySEQTarget builds and censors the trials; estimation, standardization and bootstrap are custom code equivalent to AC. Identical results confirm the data preparation, not the validity of the estimates. The library's outcome model and survival functions are not used.

> [!IMPORTANT]
> The estimates below are **not causal vaccine effects**. No health or frailty data are available, so the healthy vaccinee effect (HVE) is not controlled.

## Motivation

Hazard ratios and classic VE measures are relative and can be hard to interpret when follow-up differs between groups. RMST summarizes **how long people lived**, on average, within a fixed period.

Simulations and a reclassification dataset serve as stress tests: does the method report an effect where none was built in, and how sensitive is it to exposure misclassification?

The scripts can be adapted to other age groups by changing `AGE`. Small age groups may not support long follow-up.

## Workflow Overview

```mermaid
flowchart TD
    A["Raw FOI data (all age groups)"] --> B["Data export: one file per age group"]
    B --> R["real: observed data"]
    B --> S["sim: simulated deaths under HR = 1 (negative control)"]
    B --> C["reclassified: 5 % of unvaccinated reclassified as vaccinated"]
    R --> T["RMST estimation: daily sequential target trials"]
    S --> T
    C --> T
    T --> O["Plots, logs and interpretation for all three datasets"]
```

## Concept: RMST (Restricted Mean Survival Time)

RMST is the average time lived within a fixed window after a starting point (here: the first dose, or the trial start day).

- **ΔRMST = RMST(dose 1) − RMST(no dose 1)**, in days per vaccinated person
- It is the area between the two survival curves
- It is not a gain in total lifetime, only within the chosen window

## Method: daily sequential target trials

The design follows the target trial emulation framework ([Hernán & Robins 2016](https://doi.org/10.1093/aje/kwv254)).

| Element | Definition |
|---|---|
| Cohort | Born 1953 (age 70 in 2023) |
| Trial start | Every day on which first doses were given |
| Eligible | Alive and without a first dose at the start of that day |
| Strategy 1 | First dose on that day (later doses as actually received) |
| Strategy 0 | No first dose; censored on the day of a later first dose |
| Outcome | All-cause death |
| Weighting | By the number of actual initiators per day |
| Adjustment | Calendar day only (no sex, no health data) |
| Estimator | Nonparametric discrete-time survival, no splines |
| Uncertainty | Person-level bootstrap: 500 replicates (AC), 1000 (AD) |
| End of follow-up | 2022-12-01. AC derives it as min(last death, last first dose) − 30 days; AD has it fixed |
| Same-day death and dose | Death first. The AG70 files contain no such case, so “dose first” gives identical results |

Two horizons are reported:

- **180 days:** only initiators with complete follow-up.
- **Long horizon (about 690 days):** all initiators, censored at the end of the data. It ends where fewer than 500 initiators remain observable.

## Datasets

| Dataset | Content | Purpose |
|---|---|---|
| **real** | Czech FOI records, age group file | Observed data |
| **sim** | Simulated deaths under HR = 1, real vaccination schedules | Negative control for design artefacts such as immortal time. Death dates are drawn uniformly over the whole period, independently of dosing; doses after a simulated death are removed. It contains no epidemic waves and no healthy vaccinee selection, so it tests neither |
| **reclassified** | A fixed 5 % of "unvaccinated" reclassified as vaccinated with simulated dose dates | Sensitivity to one specific misclassification mechanism: imputed dose dates always precede death |

## Results

ΔRMST is reported in days per vaccinated person; positive values mean more time lived with dose 1 within the window.

<!-- RESULTS:START -->
| Dataset | ΔRMST 180 days [95 % CI] | ΔRMST long horizon [95 % CI] | Mortality ratio days 0–13 [95 % CI] |
|---|---:|---:|---:|
| real | 1.22 [1.09; 1.36] | 17.07 [15.63; 18.55] (t = 689) | 0.168 [0.102; 0.247] |
| sim | 0.01 [-0.09; 0.11] | -0.18 [-1.19; 0.66] (t = 689) | 0.922 [0.721; 1.157] |
| reclassified | 1.07 [0.94; 1.21] | 16.06 [14.59; 17.44] (t = 690) | 0.369 [0.281; 0.475] |
<!-- RESULTS:END -->

The table shows the AC results. In **real**, mortality in days 0–13 is already about 83 % lower with dose 1. This is too early to be explained by the vaccine and points to strong selection. The ΔRMST values for **real** and **reclassified** therefore must not be read as the benefit of vaccination. The long-horizon value rests on few observations at its end (0.5 % of initiators are followed to day 689).

<!-- PLOTS:START -->

### AC) Custom Estimator

**ΔRMST(t), long horizon**

| real | sim | reclassified |
| --- | --- | --- |
| ![ΔRMST real](docs/rmst_seqtrial/ac_real_delta.png) | ![ΔRMST sim](docs/rmst_seqtrial/ac_sim_delta.png) | ![ΔRMST reclassified](docs/rmst_seqtrial/ac_reclassified_delta.png) |

**Survival curves**

| real | sim | reclassified |
| --- | --- | --- |
| ![Survival real](docs/rmst_seqtrial/ac_real_survival.png) | ![Survival sim](docs/rmst_seqtrial/ac_sim_survival.png) | ![Survival reclassified](docs/rmst_seqtrial/ac_reclassified_survival.png) |

**RMST curves**

| real | sim | reclassified |
| --- | --- | --- |
| ![RMST real](docs/rmst_seqtrial/ac_real_rmst.png) | ![RMST sim](docs/rmst_seqtrial/ac_sim_rmst.png) | ![RMST reclassified](docs/rmst_seqtrial/ac_reclassified_rmst.png) |

**Comparison (AC)**

![Comparison AC](docs/rmst_seqtrial/ac_comparison_delta.png)

### AD) pySEQTarget

**ΔRMST(t), long horizon**

| real | sim | reclassified |
| --- | --- | --- |
| ![ΔRMST real](docs/rmst_seqtrial/ad_real_delta.png) | ![ΔRMST sim](docs/rmst_seqtrial/ad_sim_delta.png) | ![ΔRMST reclassified](docs/rmst_seqtrial/ad_reclassified_delta.png) |

**Survival curves**

| real | sim | reclassified |
| --- | --- | --- |
| ![Survival real](docs/rmst_seqtrial/ad_real_survival.png) | ![Survival sim](docs/rmst_seqtrial/ad_sim_survival.png) | ![Survival reclassified](docs/rmst_seqtrial/ad_reclassified_survival.png) |

**RMST curves**

| real | sim | reclassified |
| --- | --- | --- |
| ![RMST real](docs/rmst_seqtrial/ad_real_rmst.png) | ![RMST sim](docs/rmst_seqtrial/ad_sim_rmst.png) | ![RMST reclassified](docs/rmst_seqtrial/ad_reclassified_rmst.png) |

**Comparison (AD)**

![Comparison AD](docs/rmst_seqtrial/ad_comparison_delta.png)

<!-- PLOTS:END -->

### Plot notes

Shaded bands are 95 % bootstrap intervals (ΔRMST only). The dotted vertical line marks where fewer than 10 % of initiators are still observed.

## How to read the results

1. **Check the first 14 days.** Little vaccine protection is expected that early. A mortality ratio far below 1 points to selection: people who are seriously ill or dying are less likely to be vaccinated.
2. **Check sim.** A clear deviation from 0 points to a problem in the simulation design or in the estimator.
3. **Be most careful with the long horizon.** With increasing distance from the dose, the comparison group consists more and more of people who were never vaccinated. A persistent selection difference makes ΔRMST grow even without any vaccine effect.
4. **Confidence intervals show sampling variation only**, not bias.

## Limitations

- HVE, frailty, acute illness and contraindications are not measured.
- No adjustment for sex, because the age group files do not contain it.
- The administrative end date is derived from the data and assumes complete death registration up to that date.
- In **reclassified**, dose dates are drawn only from dates before death (or before the end of data). The result therefore does not describe random misclassification.
- The extent of the healthy vaccinee effect in the Czech data is disputed (see References).

## Scripts

All scripts are in the [`Py Scripts`](Py%20Scripts/) folder. Run order: `AA` (export / simulate) → `AC` and/or `AD` (analysis) → `make_readme_assets.py` (README assets).

Requirements: `pip install numpy pandas plotly matplotlib polars "pySEQTarget==0.14.8"`; the `AA` scripts also need `scipy` and `lifelines`. Folder paths are hard-coded and must be adapted (the `AA` scripts point to `CzechFOI-DRATE-OPENSCI`).

### Data processing

- [`AA) Export AG ALL from Czech FOI.py`](Py%20Scripts/AA%29%20Export%20AG%20ALL%20from%20Czech%20FOI.py) — exports age-group-specific data into individual CSV files.
- [`AA) real_data_sim_dose_reclassified_DeathOrAlive_uvx_as_vx.py`](Py%20Scripts/AA%29%20real_data_sim_dose_reclassified_DeathOrAlive_uvx_as_vx.py) — creates the **reclassified** dataset.
- [`AA) simulate deaths doseschedule and bias all AG.py`](Py%20Scripts/AA%29%20simulate%20deaths%20doseschedule%20and%20bias%20all%20AG.py) — creates the **sim** (null-effect) dataset.

### RMST analysis

- [`AC) daily_PP_first_dose_RMST_plots.py`](Py%20Scripts/AC%29%20daily_PP_first_dose_RMST_plots.py) — sequential target-trial RMST analysis for all three datasets (CSV, logs, interactive HTML plots).
- [`AD) daily PP first-dose RMST pySEQTarget.py`](Py%20Scripts/AD%29%20daily%20PP%20first-dose%20RMST%20pySEQTarget.py) — same analysis with trial emulation by [pySEQTarget](https://github.com/CausalInference/pySEQTarget) (O’Dea, Palmer, Szmulewicz, Hernán).

### README assets

- [`make_readme_assets.py`](Py%20Scripts/make_readme_assets.py) — creates the PNG plots and the results table in this file:

### Raw Czech-FOI Dataset (not included in the repository)  
Vesely_106_202403141131.csv (~1.9 GB) [Download via Freedom of Information request](https://github.com/PalackyUniversity/uzis-data-analysis/blob/main/data/Vesely_106_202403141131.tar.xz) 

**Science that does not share anonymized data or the used code risks becoming dogmatic.**
## References

- Hernán MA, Robins JM. Using big data to emulate a target trial when a randomized trial is not available. *Am J Epidemiol.* 2016;183(8):758–764. [doi:10.1093/aje/kwv254](https://doi.org/10.1093/aje/kwv254) · [PMC4832051](https://pmc.ncbi.nlm.nih.gov/articles/PMC4832051/)
- Fürst T, Bazalová A, Fryčák T, Janošek J. Does the healthy vaccinee bias rule them all? Association of COVID-19 vaccination status and all-cause mortality from an analysis of data from 2.2 million individual health records. *Int J Infect Dis.* 2024;142:106976. [doi:10.1016/j.ijid.2024.02.019](https://doi.org/10.1016/j.ijid.2024.02.019)
- Reply disputing that study: Šmíd M, Tuček V, Madar R, et al. Letter to the Editor, *Int J Infect Dis.* 2024. [doi:10.1016/j.ijid.2024.107144](https://doi.org/10.1016/j.ijid.2024.107144)
