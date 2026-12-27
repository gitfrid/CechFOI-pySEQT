#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Daily sequential Target Trials (Per-Protocol), first dose, with plots.

Question: How many days of life (within TAU days after the first dose)
do the actually vaccinated have more than estimated for "TAU days no first dose",
on their actual vaccination days?

Strategy 1: first dose on trial day t.
Strategy 0: no first dose; later vaccination -> censoring on that day.
Target population: the actual initiators (ATT-like contrast).

Estimator (stratified by calendar day, without splines and weights):
  h0(d)    = deaths of unvaccinated on day d / unvaccinated at risk on day d
  S0(k|t)  = Product_{j<k} [1 - h0(t+j)]
  S1(k)    = Proportion of initiators alive k days after dose 1
  S0(k)    = Mean of S0(k|t), weighted by the initiators n(t)

NO sex adjustment (input files without sex).
NOT controlled: Healthy-Vaccinee effect, frailty, acute illness.

Requires: pip install numpy pandas plotly
"""

from __future__ import annotations

from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

# =============================================================================
# CONFIGURATION
# =============================================================================
AGE = 70
AGE_REF_YEAR = 2023                  # -> birth cohort 1953
STUDY_START = date(2020, 1, 1)

DATA_SETS = ["real", "sim", "reclassified"]   # processed sequentially
BASE = Path(r"C:\github\CechFOI-pySEQT")
TERRA = BASE / "Terra"
DATA_CONFIG = {
    "real": (TERRA / f"Vesely_106_202403141131_AG{AGE}.csv", ""),
    "sim": (TERRA / f"AA) case3_sim_deaths_sim_real_doses_with_constraint_AG{AGE}.csv",
            "_SIM"),
    "reclassified": (TERRA / f"AA) real_data_sim_dose_DeathOrAlive_reclassified_PCT5_uvx_as_vx_AG{AGE}.csv",
                     "_RECLASSIFIED"),
}

# Administrative end (exclusive). None = derived per dataset:
# min(last death, last first dose) - SAFETY_BUFFER days.
ADMIN_END_EXCLUSIVE: date | None = None
SAFETY_BUFFER = 30

# Two horizons (days since dose 1 or trial start):
#  180: only initiators with complete follow-up (as before)
#  700: all initiators, administratively censored (uses the entire data window)
HORIZONS = [(180, True), (700, False)]        # (days, full follow-up required)
MIN_AT_RISK = 500                    # long horizon ends earlier if
                                     # fewer initiators are observable
CUTS = [0, 14, 28, 60, 90, 180, 365, 540, 700]   # intervals for risk ratio
N_BOOT = 500                         # person-level bootstrap (min. 1)
SEED = 20251231

OUT_DIR = BASE / "Plot Results" / "AC) daily PP first-dose RMST initiators"
NAME = "AC) daily PP first-dose RMST"
NEVER = 10**7                        # Sentinel: no death / no dose


# =============================================================================
# DATA
# =============================================================================
def to_day(text: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """Days since STUDY_START; second result marks unreadable entries."""
    clean = text.fillna("").str.strip()
    parsed = pd.to_datetime(clean.str[:10], format="%Y-%m-%d", errors="coerce")
    days = (parsed - pd.Timestamp(STUDY_START)).dt.days
    bad = (clean != "") & parsed.isna()
    return days.fillna(NEVER).to_numpy(np.int64), bad.to_numpy()


def load_people(path: Path) -> tuple[pd.DataFrame, int]:
    wanted = {"Rok_narozeni", "DatumUmrti", "Datum_1"}
    raw = pd.read_csv(path, dtype=str, encoding="utf-8-sig",
                      usecols=lambda c: c.strip() in wanted)
    raw.columns = raw.columns.str.strip()
    missing = wanted - set(raw.columns)
    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}")

    birth = pd.to_numeric(raw["Rok_narozeni"], errors="coerce")
    raw = raw[birth == AGE_REF_YEAR - AGE]

    death, bad_death = to_day(raw["DatumUmrti"])
    dose, bad_dose = to_day(raw["Datum_1"])
    keep = ~(bad_death | bad_dose)
    if not keep.all():
        print(f"WARNING: {(~keep).sum():,} rows with unreadable dates removed.")

    people = pd.DataFrame({"death": death, "dose": dose})[keep].copy()

    if people.empty:
        raise ValueError("No persons in the selected birth cohort.")

    last_death = int(people.loc[people.death < NEVER, "death"].max())
    last_dose = int(people.loc[people.dose < NEVER, "dose"].max())
    if ADMIN_END_EXCLUSIVE is None:
        end = min(last_death, last_dose) - SAFETY_BUFFER
    else:
        end = (ADMIN_END_EXCLUSIVE - STUDY_START).days

    origin = pd.Timestamp(STUDY_START)
    as_date = lambda d: (origin + pd.Timedelta(days=int(d))).date()
    print(f"Last death: {as_date(last_death)} | last first dose: "
          f"{as_date(last_dose)} | End (exclusive): {as_date(end)}")

    # Completeness check: a drop at the end suggests reporting delay.
    deaths = people.loc[people.death < NEVER, "death"]
    months = (origin + pd.to_timedelta(deaths, unit="D")).dt.to_period("M")
    print("Deaths per month (last 12 months of data):")
    print(months.value_counts().sort_index().tail(12).to_string())

    # Events after the administrative end do not exist for the analysis.
    people.loc[people.death >= end, "death"] = NEVER
    people.loc[people.dose >= end, "dose"] = NEVER

    both = (people.death < NEVER) & (people.dose < NEVER)
    print(f"Persons: {len(people):,} | Deaths: {(people.death < NEVER).sum():,} "
          f"| first doses: {(people.dose < NEVER).sum():,}")
    print(f"Death and dose on the same day: "
          f"{(both & (people.death == people.dose)).sum():,} | "
          f"Dose AFTER death date (data error): "
          f"{(both & (people.dose > people.death)).sum():,}")
    early_doses = (people.dose < (date(2020, 12, 1) - STUDY_START).days).sum()
    if early_doses:
        print(f"WARNING: {early_doses:,} first doses before 2020-12-01.")
    return people, end


def to_cells(people: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Summarize identical (death, dose) pairs: exact and fast."""
    counts = people.value_counts(["death", "dose"], sort=False)
    cells = np.array(counts.index.to_list(), dtype=np.int64)
    return cells, counts.to_numpy(np.int64)


# =============================================================================
# ESTIMATOR
# =============================================================================
def estimate(cells, weight, first: int, end: int, dose_first: bool,
             tau: int, full: bool):
    """
    Returns S1, S0 (length tau+1, S(0)=1), the number of initiators and the
    proportion whose follow-up reaches day 1..tau.
    If full=False, initiators are censored at the data end (Kaplan-Meier);
    with full follow-up, both variants are identical.
    """
    n_days = end - first
    present = (weight > 0) & (cells[:, 0] >= first)
    death, dose = cells[present, 0], cells[present, 1]
    w = weight[present].astype(float)

    tie = (death == dose) & (death < NEVER)
    vaccinated = (dose < death) | (tie & dose_first)

    # Last day in the unvaccinated risk set
    last = np.where(vaccinated, dose - 1, np.minimum(death, end - 1))
    hist = np.bincount(np.clip(last - first + 1, 0, n_days),
                       weights=w, minlength=n_days + 1)
    risk = hist[::-1].cumsum()[::-1][1:]
    died0 = ~vaccinated & (death < end)
    deaths0 = np.bincount(death[died0] - first, weights=w[died0],
                          minlength=n_days)
    h0 = np.divide(deaths0, risk, out=np.zeros(n_days), where=risk > 0)
    cum = np.concatenate(
        [[0.0], np.cumsum(np.log1p(-np.minimum(h0, 1 - 1e-12)))]
    )

    init = vaccinated & (dose <= end - tau if full else dose < end)
    if not init.any():
        raise ValueError("No initiators for this horizon.")
    per_day = np.bincount(dose[init] - first, weights=w[init], minlength=n_days)
    starts = np.flatnonzero(per_day)
    n_t = per_day[starts]
    n_init = n_t.sum()

    # Arm 0: per follow-up day only trials that are still observed
    idx = starts[:, None] + np.arange(tau + 1)
    seen = idx[:, 1:] <= n_days
    idx = np.minimum(idx, n_days)
    if np.any((risk[np.minimum(idx[:, :-1], n_days - 1)] <= 0) & seen):
        raise ValueError("Positivity violated: no unvaccinated at risk.")
    surv = np.exp(cum[idx] - cum[starts][:, None])
    num = n_t @ (surv[:, 1:] * seen)
    den = n_t @ (surv[:, :-1] * seen)
    ratio = np.divide(num, den, out=np.ones(tau), where=den > 0)
    s0 = np.concatenate([[1.0], np.cumprod(ratio)])

    # Arm 1: Kaplan-Meier since dose 1
    d_i, z_i, w_i = death[init], dose[init], w[init]
    last_k = np.minimum(d_i, end - 1) - z_i
    counts = np.bincount(np.minimum(last_k, tau), weights=w_i, minlength=tau + 1)
    at_risk = counts[::-1].cumsum()[::-1][:tau]
    k = d_i - z_i
    event = (d_i < end) & (k < tau)
    deaths1 = np.bincount(k[event], weights=w_i[event], minlength=tau)
    h1 = np.divide(deaths1, at_risk, out=np.zeros(tau), where=at_risk > 0)
    s1 = np.concatenate([[1.0], np.cumprod(1 - h1)])

    return s1, s0, n_init, n_t @ seen / n_init


def cumulative_rmst(survival: np.ndarray) -> np.ndarray:
    """Trapezoidal rule, step size 1 day, along the last axis."""
    steps = (survival[..., 1:] + survival[..., :-1]) / 2
    zero = np.zeros(survival.shape[:-1] + (1,))
    return np.concatenate([zero, np.cumsum(steps, axis=-1)], axis=-1)


def interval_ratio(s1, s0, a: int, b: int):
    """Mortality risk vaccinated/unvaccinated in days a..b-1 (among survivors at day a)."""
    r1 = 1 - s1[..., b] / s1[..., a]
    r0 = 1 - s0[..., b] / s0[..., a]
    return np.divide(r1, r0, out=np.full(np.shape(r1), np.nan), where=r0 > 0)


def bounds(samples: np.ndarray):
    return np.nanpercentile(samples, [2.5, 97.5], axis=0)


# =============================================================================
# PLOTS
# =============================================================================
def add_band(fig, x, low, high, color):
    fig.add_trace(go.Scatter(x=x, y=high, line=dict(width=0),
                             showlegend=False, hoverinfo="skip"))
    fig.add_trace(go.Scatter(x=x, y=low, line=dict(width=0), fill="tonexty",
                             fillcolor=color, showlegend=False, hoverinfo="skip"))


def save(fig, title, ytitle, filename, xtitle="Days since dose 1 / trial start"):
    fig.update_layout(title=title, xaxis_title=xtitle, yaxis_title=ytitle,
                      template="plotly_white")
    fig.write_html(OUT_DIR / filename)


def mark_thin(fig, seen) -> None:
    """Dotted line from which less than 10% of the initiators are observed."""
    thin = np.flatnonzero(seen < 0.10)
    if thin.size:
        fig.add_vline(x=int(thin[0]) + 1, line=dict(color="gray", dash="dot"))


def intervals(tau: int) -> list[tuple[int, int]]:
    cuts = [c for c in CUTS if c < tau] + [tau]
    return list(zip(cuts[:-1], cuts[1:]))


def make_plots(res: dict, label: str, suffix: str, tau: int) -> None:
    t = np.arange(tau + 1)
    s1, s0, b1, b0 = res["s1"], res["s0"], res["b1"], res["b0"]
    rmst1, rmst0 = cumulative_rmst(s1), cumulative_rmst(s0)
    boot1, boot0 = cumulative_rmst(b1), cumulative_rmst(b0)
    delta = rmst1 - rmst0
    low, high = bounds(boot1 - boot0)
    tag = f"AG{AGE}{suffix}_T{tau}"

    # 1: Delta RMST(t)
    fig = go.Figure()
    add_band(fig, t, low, high, "rgba(0,100,200,0.2)")
    fig.add_trace(go.Scatter(x=t, y=delta, mode="lines", name="ΔRMST(t)",
                             line=dict(color="black", width=2)))
    fig.add_hline(y=0, line=dict(color="gray", dash="dash"))
    fig.add_annotation(
        x=tau, y=delta[-1], ax=-90, ay=-40, bgcolor="white",
        showarrow=True, arrowhead=2,
        text=(f"ΔRMST(τ={tau}) = {delta[-1]:.2f} days<br>"
              f"95% CI [{low[-1]:.2f}, {high[-1]:.2f}]"))
    mark_thin(fig, res["seen"])
    save(fig, f"ΔRMST(t), {label} (not adjusted for HVE)",
         "ΔRMST(t) (days)", f"{NAME}_DeltaRMST_{tag}.html")

    # 2 and 3: RMST and survival curves
    for kind, y1, y0, q1, q0, title, ytitle in (
        ("RMST_curves", rmst1, rmst0, boot1, boot0,
         "Restricted Mean Survival Time", "RMST(t) (days)"),
        ("Survival", s1, s0, b1, b0,
         "Standardized Survival Curves", "Survival"),
    ):
        fig = go.Figure()
        for y, q, name, color, fill in (
            (y1, q1, "Vaccinated (dose 1)", "green", "rgba(0,150,0,0.2)"),
            (y0, q0, "No dose 1 (estimated)", "red", "rgba(200,0,0,0.2)"),
        ):
            add_band(fig, t, *bounds(q), fill)
            fig.add_trace(go.Scatter(x=t, y=y, mode="lines", name=name,
                                     line=dict(color=color, width=2)))
        mark_thin(fig, res["seen"])
        save(fig, f"{title}, {label}", ytitle, f"{NAME}_{kind}_{tag}.html")

    # 4: Risk ratio by time since dose (HVE diagnosis)
    parts = intervals(tau)
    point = np.array([interval_ratio(s1, s0, a, b) for a, b in parts])
    ci = np.array([bounds(interval_ratio(b1, b0, a, b)) for a, b in parts])
    fig = go.Figure(go.Scatter(
        x=[f"{a}-{b - 1}" for a, b in parts], y=point, mode="markers",
        marker=dict(size=10, color="black"),
        error_y=dict(type="data", symmetric=False,
                     array=ci[:, 1] - point, arrayminus=point - ci[:, 0])))
    fig.add_hline(y=1, line=dict(color="gray", dash="dash"))
    save(fig, f"Mortality risk ratio by time since dose 1, {label}",
         "Risk ratio vaccinated / not vaccinated",
         f"{NAME}_RiskRatio_{tag}.html", xtitle="Days since dose 1")


def make_comparison(results: dict, tau: int) -> None:
    fig = go.Figure()
    colors = {"real": "black", "sim": "blue", "reclassified": "orange"}
    for label, res in results.items():
        delta = cumulative_rmst(res["s1"]) - cumulative_rmst(res["s0"])
        fig.add_trace(go.Scatter(x=np.arange(delta.size), y=delta,
                                 mode="lines", name=label,
                                 line=dict(color=colors[label], width=2)))
    fig.add_hline(y=0, line=dict(color="gray", dash="dash"))
    save(fig, "ΔRMST(t): real vs. test datasets", "ΔRMST(t) (days)",
         f"{NAME}_Comparison_AG{AGE}_T{tau}.html")


# =============================================================================
# MAIN PROGRAM
# =============================================================================
def horizon_for(cells, counts, first: int, end: int, tau: int) -> int:
    """Shortens the long horizon until MIN_AT_RISK initiators are observable."""
    death, dose = cells[:, 0], cells[:, 1]
    init = (dose < death) & (dose < end) & (death >= first)
    follow = np.repeat(end - dose[init], counts[init])
    if follow.size < MIN_AT_RISK:
        raise ValueError("Too few initiators for the long horizon.")
    return int(min(tau, np.sort(follow)[-MIN_AT_RISK]))


def analyse_horizon(label, cells, counts, first, end, tau, full,
                    total_doses) -> dict:
    suffix = DATA_CONFIG[label][1]
    end_date = (pd.Timestamp(STUDY_START) + pd.Timedelta(days=end)).date()
    mode = "full follow-up only" if full else "administratively censored"
    report = [f"Dataset={label} | Cohort={AGE_REF_YEAR - AGE} | TAU={tau} "
              f"({mode}) | End={end_date} | N_BOOT={N_BOOT} | without sex"]
    primary = None
    for rule, dose_first in (("death_first", False), ("dose_first", True)):
        args = (first, end, dose_first, tau, full)
        s1, s0, n_init, seen = estimate(cells, counts, *args)
        rng = np.random.default_rng(SEED)
        n = counts.sum()
        boot = [estimate(cells, rng.multinomial(n, counts / n), *args)
                for _ in range(N_BOOT)]
        b1 = np.array([b[0] for b in boot])
        b0 = np.array([b[1] for b in boot])
        nb = np.array([b[2] for b in boot])

        rmst1, rmst0 = cumulative_rmst(s1), cumulative_rmst(s0)
        delta = rmst1 - rmst0
        delta_boot = cumulative_rmst(b1) - cumulative_rmst(b0)
        low, high = bounds(delta_boot)

        report += [
            f"--- Tie-breaking rule: {rule} ---",
            f"Initiators: {n_init:,.0f} of {total_doses:,} first doses; "
            f"share with follow-up up to day {tau}: {seen[-1]:.1%}",
            f"Delta RMST({tau}): {delta[-1]:.3f} days per vaccinated "
            f"[95% CI {low[-1]:.3f}; {high[-1]:.3f}]",
        ]
        if full:
            lo_l, hi_l = bounds(delta_boot[:, -1] * nb)
            report.append(f"Total life days: {delta[-1] * n_init:,.0f} "
                          f"[{lo_l:,.0f}; {hi_l:,.0f}]")
        for a, b in intervals(tau):
            lo, hi = bounds(interval_ratio(b1, b0, a, b))
            report.append(
                f"Risk ratio days {a}-{b - 1}: "
                f"{float(interval_ratio(s1, s0, a, b)):.3f} [{lo:.3f}; {hi:.3f}]")

        pd.DataFrame({
            "followup_day": np.arange(tau + 1),
            "survival_initiation": s1,
            "survival_no_initiation": s0,
            "rmst_initiation": rmst1,
            "rmst_no_initiation": rmst0,
            "delta_rmst_days": delta,
            "delta_rmst_lower_95": low,
            "delta_rmst_upper_95": high,
            "share_initiators_observed": np.concatenate([[1.0], seen]),
        }).to_csv(OUT_DIR / f"RMST_AG{AGE}{suffix}_T{tau}_{rule}.csv",
                  index=False)

        if primary is None:          # Plots: rule death_first
            primary = {"s1": s1, "s0": s0, "b1": b1, "b0": b0, "seen": seen}

    text = "\n".join(report)
    print(text)
    (OUT_DIR / f"RMST_AG{AGE}{suffix}_T{tau}.txt").write_text(text + "\n",
                                                             encoding="utf-8")
    make_plots(primary, label, suffix, tau)
    return primary


def analyse(label: str) -> dict:
    """Computes all horizons for a dataset."""
    path = DATA_CONFIG[label][0]
    print(f"\n================ {label} ================")
    if not path.exists():
        print(f"WARNING: File missing, skipped: {path}")
        return {}

    people, end = load_people(path)
    cells, counts = to_cells(people)
    doses = cells[cells[:, 1] < NEVER, 1]
    if doses.size == 0:
        raise ValueError("No first doses found.")
    first = int(doses.min())
    total_doses = int((people.dose < NEVER).sum())

    results = {}
    for tau, full in HORIZONS:
        try:
            used = tau if full else horizon_for(cells, counts, first, end, tau)
            results[tau] = analyse_horizon(label, cells, counts, first, end, used,
                                           full, total_doses)
        except ValueError as exc:    # e.g. small age group
            print(f"WARNING: {label}, horizon {tau} skipped: {exc}")
    return results


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results = {label: analyse(label) for label in DATA_SETS}
    for tau, _ in HORIZONS:
        same = {label: r[tau] for label, r in results.items() if tau in r}
        if len(same) > 1:
            make_comparison(same, tau)
    print(f"\nNote: HVE is not controlled. Plots and tables: {OUT_DIR}")


if __name__ == "__main__":
    main()