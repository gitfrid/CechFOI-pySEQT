#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Sequential daily Target Trials (first dose), Per-Protocol RMST, ATT.

Division of labor:
  pySEQTarget 0.14.8 : emulates the trials (expansion, eligibility, censoring
                       upon later vaccination), in small batches.
  This script        : saturated (non-parametric) estimator from these
                       rows, standardization to the actual vaccination days,
                       person-level bootstrap.
  fit()/survival() of the library are NOT used: At daily resolution,
  neither the full expansion nor condense=True fits into RAM.

Persons with the same (death day, dose day) have identical trials. Each
combination is only emulated once and weighted by its person count.

IMPORTANT: Health, sex and previous infection are not adjusted for
(Healthy-Vaccinee effect). No causal vaccination effect.

Requires: pip install "pySEQTarget==0.14.8" numpy pandas polars plotly
"""

from __future__ import annotations

from datetime import date
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import polars as pl
from pySEQTarget import SEQopts, SEQuential

# =============================================================================
# CONFIGURATION
# =============================================================================
TEST_PERSONS: Optional[int] = None   # e.g. 5_000 for a test run

AGE = 70
AGE_REF_YEAR = 2023
STUDY_START = date(2020, 1, 1)

DATA_SETS = ["real", "sim", "reclassified"]
BASE = Path(r"C:\github\CechFOI-pySEQT")
TERRA = BASE / "Terra"
DATA_CONFIG = {
    "real": (TERRA / f"Vesely_106_202403141131_AG{AGE}.csv", ""),
    "sim": (TERRA / f"AA) case3_sim_deaths_sim_real_doses_with_constraint_AG{AGE}.csv", "_SIM"),
    "reclassified": (TERRA / f"AA) real_data_sim_dose_DeathOrAlive_reclassified_PCT5_uvx_as_vx_AG{AGE}.csv",
                     "_RECLASSIFIED"),
}

# Same end for all datasets, otherwise they are not comparable.
ADMIN_END_EXCLUSIVE: Optional[date] = date(2022, 12, 1)
SAFETY_BUFFER = 30                    # only if ADMIN_END_EXCLUSIVE = None

# (tau, full): full=True -> only trials with complete follow-up.
HORIZONS = [(180, True), (700, False)]
MIN_AT_RISK = 500                     # only for full=False
CUTS = [0, 14, 28, 60, 90, 180, 365, 540, 700]

N_BOOT = 1000
CELLS_PER_BATCH = 100                 # smaller = less RAM (approx. 50,000 rows per cell)
SEED = 20251231

OUT_DIR = BASE / "Plot Results" / "AD) daily PP first-dose RMST pySEQTarget"
NAME = "AD) daily PP first-dose RMST"
NEVER = 10**7


# =============================================================================
# DATA
# =============================================================================
def to_day(text: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    clean = text.fillna("").str.strip()
    parsed = pd.to_datetime(clean.str[:10], format="%Y-%m-%d", errors="coerce")
    days = (parsed - pd.Timestamp(STUDY_START)).dt.days
    bad = (clean != "") & parsed.isna()
    return days.fillna(NEVER).to_numpy(np.int64), bad.to_numpy()


def load_people(path: Path) -> tuple[np.ndarray, np.ndarray, int]:
    wanted = {"Rok_narozeni", "DatumUmrti", "Datum_1"}
    raw = pd.read_csv(path, dtype=str, encoding="utf-8-sig",
                      usecols=lambda c: c.strip() in wanted)
    raw.columns = raw.columns.str.strip()
    if wanted - set(raw.columns):
        raise ValueError(f"Missing columns: {sorted(wanted - set(raw.columns))}")
    raw = raw[pd.to_numeric(raw["Rok_narozeni"], errors="coerce") == AGE_REF_YEAR - AGE]

    death, bad_death = to_day(raw["DatumUmrti"])
    dose, bad_dose = to_day(raw["Datum_1"])
    keep = ~(bad_death | bad_dose)
    if not keep.all():
        print(f"WARNING: {(~keep).sum():,} rows with unreadable dates removed.")
    death, dose = death[keep], dose[keep]
    if not (death < NEVER).any() or not (dose < NEVER).any():
        raise ValueError("No deaths or no first doses.")

    last_death = death[death < NEVER].max()
    last_complete = min(last_death, dose[dose < NEVER].max())
    if ADMIN_END_EXCLUSIVE is None:
        end = int(last_complete) - SAFETY_BUFFER
    else:
        end = (ADMIN_END_EXCLUSIVE - STUDY_START).days
        if end > last_death + 1:
            print("WARNING: ADMIN_END_EXCLUSIVE is after the end of the data.")

    death = np.where(death >= end, NEVER, death)
    dose = np.where(dose >= end, NEVER, dose)
    months = (pd.Timestamp(STUDY_START)
              + pd.to_timedelta(death[death < NEVER], unit="D")).to_period("M")
    print("Deaths per month before the end:")
    print(pd.Series(months).value_counts().sort_index().tail(12).to_string())
    print(f"Persons: {death.size:,} | Deaths: {(death < NEVER).sum():,} | "
          f"first doses: {(dose < NEVER).sum():,} | "
          f"Death on dose day: {((death == dose) & (dose < NEVER)).sum():,} | "
          f"Dose after death: {((dose > death) & (dose < NEVER)).sum():,}")
    return death, dose, end


def apply_tie_rule(death, dose, dose_first: bool) -> np.ndarray:
    ignore = (dose > death) if dose_first else (dose >= death)
    return np.where(ignore, NEVER, dose)


# =============================================================================
# EMULATION WITH pySEQTarget
# =============================================================================
def emulate(death, dose, first: int, end: int, tau: int, full: bool) -> dict:
    """
    Lets pySEQTarget form and censor the sequential trials and summarizes
    the rows per cell (days relative to first):
      t1, len1, ev1 : Trial, follow-up days, death in arm 1  (t1 = -1: none)
      last0, ev0    : last day uncensored at risk, death in arm 0 (-1: never)
    """
    n = death.size
    stop = end - tau if full else end - 1
    out = {"t1": np.full(n, -1), "len1": np.zeros(n, int), "ev1": np.zeros(n, bool),
           "last0": np.full(n, -1), "ev0": np.zeros(n, bool)}

    size = max(1, CELLS_PER_BATCH * 180 // max(tau, 180))   # long horizon: more rows
    for lo in range(0, n, size):
        d, z = death[lo:lo + size], dose[lo:lo + size]
        # Person-days: until death / data end; initiators until dose + tau,
        # all other vaccinated until the vaccination day (censoring row)
        last = np.minimum(np.minimum(d, end - 1), np.where(z <= stop, z + tau, z))
        length = np.clip(last - first + 1, 0, None)
        if length.sum() == 0:
            continue
        ids = np.repeat(np.arange(d.size), length)
        time = np.arange(length.sum()) - np.repeat(np.cumsum(length) - length, length)
        day = first + time
        data = pl.DataFrame({
            "id": (ids + lo).astype(np.int32),
            "time": time.astype(np.int32),
            "eligible": ((day <= z[ids]) & (day <= stop)).astype(np.int8),
            "tx_init": (day >= z[ids]).astype(np.int8),
            "outcome": (day == d[ids]).astype(np.int8),
        })
        if data["eligible"].sum() == 0:
            continue
        # pySEQTarget requires both treatment values per call. The helper person
        # is never eligible and therefore creates no trials.
        helper = pl.DataFrame({"id": [n, n], "time": [0, 1], "eligible": [0, 0],
                               "tx_init": [0, 1], "outcome": [0, 0]}, schema=data.schema)
        data = pl.concat([data, helper])

        model = SEQuential(data, id_col="id", time_col="time", eligible_col="eligible",
                           treatment_col="tx_init", outcome_col="outcome",
                           method="censoring",
                           parameters=SEQopts(followup_max=tau, weighted=False))
        model.expand()
        rows = model.DT.lazy().filter((pl.col("switch") != 1) & (pl.col("followup") < tau))

        arm1 = (rows.filter(pl.col("tx_init_bas") == 1).group_by("id")
                .agg(pl.col("trial").first(), pl.len().alias("n"),
                     pl.col("outcome").max()).collect())
        i = arm1["id"].to_numpy()
        out["t1"][i] = arm1["trial"].to_numpy()
        out["len1"][i] = arm1["n"].to_numpy()
        out["ev1"][i] = arm1["outcome"].to_numpy() == 1

        arm0 = (rows.filter(pl.col("tx_init_bas") == 0).group_by("id")
                .agg((pl.col("trial") + pl.col("followup")).max().alias("last"),
                     pl.col("outcome").max()).collect())
        i = arm0["id"].to_numpy()
        out["last0"][i] = arm0["last"].to_numpy()
        out["ev0"][i] = arm0["outcome"].to_numpy() == 1

        del model, data, rows
        print(f"\r  pySEQTarget emulation: {min(lo + size, n):,}/{n:,} cells",
              end="", flush=True)
    print()
    return out


# =============================================================================
# ESTIMATOR
# =============================================================================
def curves(em: dict, w, n_days: int, tau: int, full: bool):
    """S1[0..tau], S0[0..tau], N initiators, proportion observed."""
    n_trials = n_days - tau + 1 if full else n_days

    m = em["last0"] >= 0
    y0 = np.cumsum(np.bincount(em["last0"][m], w[m], n_days)[::-1])[::-1]
    d0 = np.bincount(em["last0"][m & em["ev0"]], w[m & em["ev0"]], n_days)
    h0 = np.divide(d0, y0, out=np.zeros(n_days), where=y0 > 0)

    m = em["t1"] >= 0
    n1 = np.bincount(em["t1"][m], w[m], n_trials)
    total = n1.sum()
    if total == 0:
        raise ValueError("No initiators.")
    ev = m & em["ev1"]
    d1 = np.bincount(em["t1"][ev] * tau + em["len1"][ev] - 1, w[ev],
                     n_trials * tau).reshape(n_trials, tau)

    day = np.arange(n_trials)[:, None] + np.arange(tau)[None, :]
    observed = day < n_days
    clipped = np.minimum(day, n_days - 1)
    if np.any((n1[:, None] > 0) & observed & (y0[clipped] <= 0)):
        raise ValueError("Positivity violated: no unvaccinated at risk.")
    s0_t = np.cumprod(1.0 - h0[clipped], axis=1)          # S0(k+1 | t)
    s0_prev = np.c_[np.ones(n_trials), s0_t[:, :-1]]      # S0(k | t)

    if full:
        s1 = 1.0 - np.cumsum(d1.sum(axis=0)) / total
        s0 = n1 @ s0_t / total
    else:
        # Arm 1: Kaplan-Meier; Arm 0: weights n(t) * S0(k|t) of the still
        # observable trials (as in the AC script)
        y1 = (n1[:, None] - np.cumsum(d1, axis=1) + d1) * observed
        risk = y1.sum(axis=0)
        if (risk == 0).any():
            raise ValueError("Horizon longer than the observed follow-up.")
        s1 = np.cumprod(1.0 - (d1 * observed).sum(axis=0) / risk)
        s0 = np.cumprod((n1 @ (s0_t * observed)) / (n1 @ (s0_prev * observed)))

    seen = np.r_[1.0, (n1 @ observed) / total]
    return np.r_[1.0, s1], np.r_[1.0, s0], total, seen


def rmst(s: np.ndarray) -> np.ndarray:
    """Cumulative RMST (trapezoidal rule); 1D or 2D."""
    steps = (s[..., 1:] + s[..., :-1]) / 2
    return np.concatenate([np.zeros(s.shape[:-1] + (1,)), np.cumsum(steps, axis=-1)], axis=-1)


def interval_ratio(s1, s0, a: int, b: int):
    r1 = 1.0 - s1[..., b] / s1[..., a]
    r0 = 1.0 - s0[..., b] / s0[..., a]
    return np.divide(r1, r0, out=np.full(np.shape(r1), np.nan), where=r0 > 0)


def bounds(x: np.ndarray) -> np.ndarray:
    return np.nanpercentile(x, [2.5, 97.5], axis=0)


def intervals(tau: int) -> list[tuple[int, int]]:
    cuts = [c for c in CUTS if c < tau] + [tau]
    return list(zip(cuts[:-1], cuts[1:]))


def estimate(death, dose, end: int, tau: int, full: bool) -> dict:
    """Emulation, point estimation and exact person-level bootstrap."""
    first = int(dose[dose < NEVER].min())
    cells, counts = np.unique(np.column_stack((death, dose)), axis=0, return_counts=True)
    em = emulate(cells[:, 0], cells[:, 1], first, end, tau, full)
    n_days = end - first

    s1, s0, n_init, seen = curves(em, counts, n_days, tau, full)

    rng = np.random.default_rng(SEED)
    n = int(counts.sum())
    b1 = np.empty((N_BOOT, tau + 1))
    b0 = np.empty((N_BOOT, tau + 1))
    bn = np.empty(N_BOOT)
    for b in range(N_BOOT):
        w = rng.multinomial(n, counts / n)
        b1[b], b0[b], bn[b], _ = curves(em, w, n_days, tau, full)

    return {"s1": s1, "s0": s0, "b1": b1, "b0": b0, "n_init": n_init,
            "n_init_boot": bn, "seen": seen}


# =============================================================================
# SELF-TEST: against explicit trial-by-trial calculation
# =============================================================================
def self_test() -> None:
    rng = np.random.default_rng(1)
    n, end, tau = 400, 60, 10
    death = np.where(rng.random(n) < 0.4, rng.integers(0, end, n), NEVER)
    dose = np.where(rng.random(n) < 0.7, rng.integers(5, end, n), NEVER)
    dose = apply_tie_rule(death, dose, dose_first=False)
    first = int(dose.min())

    for full in (True, False):
        stop = end - tau if full else end - 1
        trials = []
        for t in range(first, stop + 1):
            arm1 = dose == t
            arm0 = (death >= t) & (dose > t)
            if not arm1.any():
                continue
            h0 = np.zeros(tau)
            y1, d1 = np.zeros(tau), np.zeros(tau)
            for k in range(tau):
                d = t + k
                if d >= end:
                    break
                r0 = arm0 & (death >= d) & (dose > d)
                h0[k] = (r0 & (death == d)).sum() / max(r0.sum(), 1)
                y1[k] = (arm1 & (death >= d)).sum()
                d1[k] = (arm1 & (death == d)).sum()
            trials.append((arm1.sum(), h0, y1, d1))

        n1 = np.array([x[0] for x in trials], float)
        h0 = np.array([x[1] for x in trials])
        y1 = np.array([x[2] for x in trials])
        d1 = np.array([x[3] for x in trials])
        if full:
            ref1 = 1 - np.cumsum(d1.sum(0)) / n1.sum()
            ref0 = n1 @ np.cumprod(1 - h0, axis=1) / n1.sum()
        else:
            ref1 = np.cumprod(1 - d1.sum(0) / y1.sum(0))
            obs = np.array([t + np.arange(tau) < end for t in range(first, stop + 1)
                            if (dose == t).any()])
            s_t = np.cumprod(1 - h0, axis=1)
            prev = np.c_[np.ones(len(n1)), s_t[:, :-1]]
            ref0 = np.cumprod((n1 @ (s_t * obs)) / (n1 @ (prev * obs)))

        em = emulate(death, dose, first, end, tau, full)
        s1, s0, _, _ = curves(em, np.ones(n), end - first, tau, full)
        assert np.allclose(s1[1:], ref1) and np.allclose(s0[1:], ref0), "Self-test failed"
    print("Self-test passed.")


# =============================================================================
# PLOTS
# =============================================================================
def add_band(fig, x, low, high, color):
    fig.add_trace(go.Scatter(x=x, y=high, line=dict(width=0), showlegend=False, hoverinfo="skip"))
    fig.add_trace(go.Scatter(x=x, y=low, line=dict(width=0), fill="tonexty", fillcolor=color,
                             showlegend=False, hoverinfo="skip"))


def save(fig, title, ytitle, filename, seen=None, xtitle="Days since trial start"):
    if seen is not None and (seen < 0.10).any():
        fig.add_vline(x=int(np.argmax(seen < 0.10)), line=dict(color="gray", dash="dot"))
    fig.update_layout(title=title, xaxis_title=xtitle, yaxis_title=ytitle,
                      template="plotly_white", hovermode="x unified")
    fig.write_html(OUT_DIR / filename)


def make_plots(res: dict, label: str, tag: str, tau: int) -> None:
    days = np.arange(tau + 1)
    s1, s0, b1, b0, seen = res["s1"], res["s0"], res["b1"], res["b0"], res["seen"]

    fig = go.Figure()
    add_band(fig, days, *bounds(rmst(b1) - rmst(b0)), "rgba(0,100,200,0.2)")
    fig.add_trace(go.Scatter(x=days, y=rmst(s1) - rmst(s0), name="ΔRMST(t)",
                             line=dict(color="black")))
    fig.add_hline(y=0, line=dict(color="gray", dash="dash"))
    save(fig, f"ΔRMST(t), {label}, unadjusted for health", "Days",
         f"{NAME}_DeltaRMST_{tag}.html", seen)

    for kind, y1, y0, q1, q0, ytitle in (
        ("RMST_curves", rmst(s1), rmst(s0), rmst(b1), rmst(b0), "RMST(t) (Days)"),
        ("Survival", s1, s0, b1, b0, "Survival"),
    ):
        fig = go.Figure()
        for y, q, name, color, fill in (
            (y1, q1, "Dose 1", "green", "rgba(0,150,0,0.2)"),
            (y0, q0, "No dose 1", "red", "rgba(200,0,0,0.2)"),
        ):
            add_band(fig, days, *bounds(q), fill)
            fig.add_trace(go.Scatter(x=days, y=y, name=name, line=dict(color=color)))
        save(fig, f"{kind}, {label}", ytitle, f"{NAME}_{kind}_{tag}.html", seen)

    parts = intervals(tau)
    point = np.array([float(interval_ratio(s1, s0, a, b)) for a, b in parts])
    ci = np.array([bounds(interval_ratio(b1, b0, a, b)) for a, b in parts])
    fig = go.Figure(go.Scatter(
        x=[f"{a}-{b - 1}" for a, b in parts], y=point, mode="markers",
        marker=dict(size=10, color="black"),
        error_y=dict(type="data", symmetric=False, array=ci[:, 1] - point,
                     arrayminus=point - ci[:, 0]),
    ))
    fig.add_hline(y=1, line=dict(color="gray", dash="dash"))
    save(fig, f"Risk ratio, {label}", "vaccinated / unvaccinated",
         f"{NAME}_RiskRatio_{tag}.html", xtitle="Days since dose 1")


def make_comparison(results: dict, tau: int) -> None:
    fig = go.Figure()
    colors = {"real": "black", "sim": "blue", "reclassified": "orange"}
    for label, res in results.items():
        fig.add_trace(go.Scatter(x=np.arange(res["s1"].size), y=rmst(res["s1"]) - rmst(res["s0"]),
                                 name=label, line=dict(color=colors.get(label, "gray"))))
    fig.add_hline(y=0, line=dict(color="gray", dash="dash"))
    save(fig, "ΔRMST(t): real vs. test datasets", "Days",
         f"{NAME}_Comparison_AG{AGE}_T{tau}.html")


# =============================================================================
# MAIN PROGRAM
# =============================================================================
def long_horizon(death, dose, end: int, tau: int) -> int:
    init = (dose < NEVER) & (dose <= death)
    follow = np.sort(end - dose[init])
    if follow.size < MIN_AT_RISK:
        raise ValueError("Too few initiators for the long horizon.")
    return int(min(tau, follow[-MIN_AT_RISK]))


def analyse_dataset(label: str) -> tuple[list[dict], dict]:
    path, suffix = DATA_CONFIG[label]
    print(f"\n================ {label} ================")
    if not path.exists():
        print(f"WARNING: File missing, skipped: {path}")
        return [], {}

    death, dose_raw, end = load_people(path)
    if TEST_PERSONS and death.size > TEST_PERSONS:
        pick = np.random.default_rng(SEED).choice(death.size, TEST_PERSONS, replace=False)
        death, dose_raw = death[pick], dose_raw[pick]

    # Without ties, both rules are identical -> do not compute twice.
    ties = ((death == dose_raw) & (dose_raw < NEVER)).any()
    rules = [("death_first", False)] + ([("dose_first", True)] if ties else [])

    summary, results = [], {}
    for tau_wanted, full in HORIZONS:
        for rule, dose_first in rules:
            dose = apply_tie_rule(death, dose_raw, dose_first)
            try:
                tau = tau_wanted if full else long_horizon(death, dose, end, tau_wanted)
                res = estimate(death, dose, end, tau, full)
            except ValueError as exc:
                print(f"WARNING: tau={tau_wanted}, {rule}: {exc}")
                continue

            s1, s0, b1, b0 = res["s1"], res["s0"], res["b1"], res["b0"]
            delta = rmst(s1) - rmst(s0)
            low, high = bounds(rmst(b1) - rmst(b0))
            deaths = res["n_init"] * (s1[-1] - s0[-1])
            d_low, d_high = bounds(res["n_init_boot"] * (b1[:, -1] - b0[:, -1]))

            print(f"\n--- tau={tau}, {rule}, full={full}: N Initiators {res['n_init']:,.0f} ---")
            print(f"  ΔRMST = {delta[-1]:.3f} days [{low[-1]:.3f}; {high[-1]:.3f}]")
            print(f"  Difference in deaths (without minus with dose, unadjusted): "
                  f"{deaths:,.0f} [{d_low:,.0f}; {d_high:,.0f}]")

            row = {"dataset": label, "rule": rule, "tau": tau, "full_followup_required": full,
                   "n_initiators": res["n_init"], "delta_rmst_days": delta[-1],
                   "ci_low": low[-1], "ci_high": high[-1], "deaths_difference": deaths,
                   "deaths_difference_ci_low": d_low, "deaths_difference_ci_high": d_high}
            for a, b in intervals(tau):
                rr = float(interval_ratio(s1, s0, a, b))
                rr_low, rr_high = bounds(interval_ratio(b1, b0, a, b))
                row[f"risk_ratio_{a}_{b - 1}"] = rr
                print(f"    Risk ratio days {a}-{b - 1}: {rr:.3f} "
                      f"[{rr_low:.3f}; {rr_high:.3f}]")
                if a == 0 and b == 14 and rr_high < 1:
                    print("    ATTENTION: Advantage already in days 0-13 -> speaks for "
                          "Healthy-Vaccinee selection, not for vaccination effect.")
            if full:
                l_low, l_high = bounds((rmst(b1) - rmst(b0))[:, -1] * res["n_init_boot"])
                print(f"  Total life days: {delta[-1] * res['n_init']:,.0f} "
                      f"[{l_low:,.0f}; {l_high:,.0f}]")
            summary.append(row)

            tag = f"AG{AGE}{suffix}_T{tau}_{rule}"
            pd.DataFrame({
                "followup_day": np.arange(tau + 1),
                "survival_initiation": s1, "survival_no_initiation": s0,
                "rmst_initiation": rmst(s1), "rmst_no_initiation": rmst(s0),
                "delta_rmst_days": delta, "delta_ci_low": low, "delta_ci_high": high,
                "share_initiators_observed": res["seen"],
            }).to_csv(OUT_DIR / f"RMST_{tag}.csv", index=False)

            make_plots(res, f"{label}, {rule}", tag, tau)
            if rule == "death_first":
                results[tau_wanted] = res

    return summary, results


def main() -> None:
    self_test()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    summary, all_results = [], {}
    for label in DATA_SETS:
        rows, res = analyse_dataset(label)
        summary.extend(rows)
        all_results[label] = res
        pd.DataFrame(summary).to_csv(OUT_DIR / f"Summary_AG{AGE}.csv", index=False)

    for tau in sorted({t for r in all_results.values() for t in r}):
        same = {label: r[tau] for label, r in all_results.items() if tau in r}
        if len(same) > 1:
            make_comparison(same, tau)

    print(f"\nDone. {len(summary)} analyses. Results in: {OUT_DIR}")


if __name__ == "__main__":
    main()