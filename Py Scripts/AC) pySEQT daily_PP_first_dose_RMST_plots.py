#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""f
Taegliche sequentielle Target Trials (Per-Protocol), erste Dosis, mit Plots.

Frage: Wie viele Lebenstage (innerhalb von TAU Tagen nach der ersten Dosis)
haben die tatsaechlich Geimpften mehr als fuer "TAU Tage keine erste Dosis"
geschaetzt, an ihren tatsaechlichen Impftagen?

Strategie 1: erste Dosis am Trial-Tag t.
Strategie 0: keine erste Dosis; spaetere Impfung -> Zensierung an diesem Tag.
Zielpopulation: die tatsaechlichen Initiierenden (ATT-artiger Kontrast).

Schaetzer (stratifiziert nach Kalendertag, ohne Splines und Gewichte):
  h0(d)    = Tode Ungeimpfter am Tag d / Ungeimpfte unter Risiko am Tag d
  S0(k|t)  = Produkt_{j<k} [1 - h0(t+j)]
  S1(k)    = Anteil der Initiierenden, die k Tage nach Dosis 1 leben
  S0(k)    = Mittel der S0(k|t), gewichtet mit den Initiierenden n(t)

KEINE Geschlechtsadjustierung (Eingabedateien ohne Geschlecht).
NICHT kontrolliert: Healthy-Vaccinee-Effekt, Gebrechlichkeit, akute Krankheit.

Benoetigt: pip install numpy pandas plotly
"""

from __future__ import annotations

from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

# =============================================================================
# KONFIGURATION
# =============================================================================
AGE = 70
AGE_REF_YEAR = 2023                  # -> Geburtsjahrgang 1953
STUDY_START = date(2020, 1, 1)

DATA_SETS = ["real", "sim", "reclassified"]   # werden nacheinander gerechnet
BASE = Path(r"C:\github\CechFOI-pySEQT")
TERRA = BASE / "Terra"
DATA_CONFIG = {
    "real": (TERRA / f"Vesely_106_202403141131_AG{AGE}.csv", ""),
    "sim": (TERRA / f"AA) case3_sim_deaths_sim_real_doses_with_constraint_AG{AGE}.csv",
            "_SIM"),
    "reclassified": (TERRA / f"AA) real_data_sim_dose_DeathOrAlive_reclassified_PCT5_uvx_as_vx_AG{AGE}.csv",
                     "_RECLASSIFIED"),
}

# Administratives Ende (exklusiv). None = je Datensatz abgeleitet:
# min(letzter Tod, letzte erste Dosis) - SAFETY_BUFFER Tage.
ADMIN_END_EXCLUSIVE: date | None = None
SAFETY_BUFFER = 30

# Zwei Horizonte (Tage seit Dosis 1 bzw. Trial-Start):
#  180: nur Initiierende mit vollstaendigem Follow-up (wie bisher)
#  700: alle Initiierenden, administrativ zensiert (vergleichbar mit dem
#       AC-Skript, das das gesamte Datenfenster auswertet)
HORIZONS = [(180, True), (700, False)]        # (Tage, volles Follow-up noetig)
MIN_AT_RISK = 500                    # langer Horizont endet frueher, wenn
                                     # weniger Initiierende beobachtbar sind
CUTS = [0, 14, 28, 60, 90, 180, 365, 540, 700]   # Intervalle fuer Risikoverhaeltnis
N_BOOT = 500                         # Bootstrap auf Personenebene (mind. 1)
SEED = 20251231

OUT_DIR = BASE / "Plot Results" / "AC) daily PP first-dose RMST initiators"
NAME = "AC) daily PP first-dose RMST"
NEVER = 10**7                        # Sentinel: kein Tod / keine Dosis


# =============================================================================
# DATEN
# =============================================================================
def to_day(text: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """Tage seit STUDY_START; zweites Ergebnis markiert unlesbare Eintraege."""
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
        raise ValueError(f"Fehlende Spalten: {sorted(missing)}")

    birth = pd.to_numeric(raw["Rok_narozeni"], errors="coerce")
    raw = raw[birth == AGE_REF_YEAR - AGE]

    death, bad_death = to_day(raw["DatumUmrti"])
    dose, bad_dose = to_day(raw["Datum_1"])
    keep = ~(bad_death | bad_dose)
    if not keep.all():
        print(f"WARNUNG: {(~keep).sum():,} Zeilen mit unlesbarem Datum entfernt.")

    people = pd.DataFrame({"death": death, "dose": dose})[keep].copy()

    if people.empty:
        raise ValueError("Keine Personen im gewaehlten Geburtsjahrgang.")

    last_death = int(people.loc[people.death < NEVER, "death"].max())
    last_dose = int(people.loc[people.dose < NEVER, "dose"].max())
    if ADMIN_END_EXCLUSIVE is None:
        end = min(last_death, last_dose) - SAFETY_BUFFER
    else:
        end = (ADMIN_END_EXCLUSIVE - STUDY_START).days

    origin = pd.Timestamp(STUDY_START)
    as_date = lambda d: (origin + pd.Timedelta(days=int(d))).date()
    print(f"Letzter Tod: {as_date(last_death)} | letzte erste Dosis: "
          f"{as_date(last_dose)} | Ende (exklusiv): {as_date(end)}")

    # Vollstaendigkeitskontrolle: ein Abfall am Ende spricht fuer Meldeverzug.
    deaths = people.loc[people.death < NEVER, "death"]
    months = (origin + pd.to_timedelta(deaths, unit="D")).dt.to_period("M")
    print("Tode je Monat (letzte 12 Monate der Daten):")
    print(months.value_counts().sort_index().tail(12).to_string())

    # Ereignisse ab dem administrativen Ende existieren fuer die Analyse nicht.
    people.loc[people.death >= end, "death"] = NEVER
    people.loc[people.dose >= end, "dose"] = NEVER

    both = (people.death < NEVER) & (people.dose < NEVER)
    print(f"Personen: {len(people):,} | Tode: {(people.death < NEVER).sum():,} "
          f"| erste Dosen: {(people.dose < NEVER).sum():,}")
    print(f"Tod und Dosis am selben Tag: "
          f"{(both & (people.death == people.dose)).sum():,} | "
          f"Dosis NACH Todesdatum (Datenfehler): "
          f"{(both & (people.dose > people.death)).sum():,}")
    early_doses = (people.dose < (date(2020, 12, 1) - STUDY_START).days).sum()
    if early_doses:
        print(f"WARNUNG: {early_doses:,} erste Dosen vor dem 2020-12-01.")
    return people, end


def to_cells(people: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Gleiche (Tod, Dosis) zusammenfassen: exakt und schnell."""
    counts = people.value_counts(["death", "dose"], sort=False)
    cells = np.array(counts.index.to_list(), dtype=np.int64)
    return cells, counts.to_numpy(np.int64)


# =============================================================================
# SCHAETZER
# =============================================================================
def estimate(cells, weight, first: int, end: int, dose_first: bool,
             tau: int, full: bool):
    """
    Liefert S1, S0 (Laenge tau+1, S(0)=1), die Zahl der Initiierenden und den
    Anteil, dessen Follow-up bis Tag 1..tau reicht.
    Bei full=False werden Initiierende am Datenende zensiert (Kaplan-Meier);
    bei vollem Follow-up sind beide Varianten identisch.
    """
    n_days = end - first
    present = (weight > 0) & (cells[:, 0] >= first)
    death, dose = cells[present, 0], cells[present, 1]
    w = weight[present].astype(float)

    tie = (death == dose) & (death < NEVER)
    vaccinated = (dose < death) | (tie & dose_first)

    # Letzter Tag im ungeimpften Risikokollektiv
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
        raise ValueError("Keine Initiierenden fuer diesen Horizont.")
    per_day = np.bincount(dose[init] - first, weights=w[init], minlength=n_days)
    starts = np.flatnonzero(per_day)
    n_t = per_day[starts]
    n_init = n_t.sum()

    # Arm 0: je Follow-up-Tag nur Trials, die noch beobachtet werden
    idx = starts[:, None] + np.arange(tau + 1)
    seen = idx[:, 1:] <= n_days
    idx = np.minimum(idx, n_days)
    if np.any((risk[np.minimum(idx[:, :-1], n_days - 1)] <= 0) & seen):
        raise ValueError("Positivitaet verletzt: keine Ungeimpften unter Risiko.")
    surv = np.exp(cum[idx] - cum[starts][:, None])
    num = n_t @ (surv[:, 1:] * seen)
    den = n_t @ (surv[:, :-1] * seen)
    ratio = np.divide(num, den, out=np.ones(tau), where=den > 0)
    s0 = np.concatenate([[1.0], np.cumprod(ratio)])

    # Arm 1: Kaplan-Meier seit Dosis 1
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
    """Trapezregel, Schrittweite 1 Tag, entlang der letzten Achse."""
    steps = (survival[..., 1:] + survival[..., :-1]) / 2
    zero = np.zeros(survival.shape[:-1] + (1,))
    return np.concatenate([zero, np.cumsum(steps, axis=-1)], axis=-1)


def interval_ratio(s1, s0, a: int, b: int):
    """Sterberisiko geimpft/ungeimpft in den Tagen a..b-1 (bei Lebenden an Tag a)."""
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
    """Gepunktete Linie, ab der unter 10 % der Initiierenden beobachtet sind."""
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

    # 2 und 3: RMST- und Ueberlebenskurven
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

    # 4: Risikoverhaeltnis nach Abstand zur Dosis (HVE-Diagnose)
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
# HAUPTPROGRAMM
# =============================================================================
def horizon_for(cells, counts, first: int, end: int, tau: int) -> int:
    """Kuerzt den langen Horizont, bis MIN_AT_RISK Initiierende beobachtbar sind."""
    death, dose = cells[:, 0], cells[:, 1]
    init = (dose < death) & (dose < end) & (death >= first)
    follow = np.repeat(end - dose[init], counts[init])
    if follow.size < MIN_AT_RISK:
        raise ValueError("Zu wenige Initiierende fuer den langen Horizont.")
    return int(min(tau, np.sort(follow)[-MIN_AT_RISK]))


def analyse_horizon(label, cells, counts, first, end, tau, full,
                    total_doses) -> dict:
    suffix = DATA_CONFIG[label][1]
    end_date = (pd.Timestamp(STUDY_START) + pd.Timedelta(days=end)).date()
    mode = "nur volles Follow-up" if full else "administrativ zensiert"
    report = [f"Datensatz={label} | Jahrgang={AGE_REF_YEAR - AGE} | TAU={tau} "
              f"({mode}) | Ende={end_date} | N_BOOT={N_BOOT} | ohne Geschlecht"]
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
            f"--- Regel bei Gleichstand: {rule} ---",
            f"Initiierende: {n_init:,.0f} von {total_doses:,} ersten Dosen; "
            f"Anteil mit Follow-up bis Tag {tau}: {seen[-1]:.1%}",
            f"Delta RMST({tau}): {delta[-1]:.3f} Tage je Geimpftem "
            f"[95%-KI {low[-1]:.3f}; {high[-1]:.3f}]",
        ]
        if full:
            lo_l, hi_l = bounds(delta_boot[:, -1] * nb)
            report.append(f"Summe Lebenstage: {delta[-1] * n_init:,.0f} "
                          f"[{lo_l:,.0f}; {hi_l:,.0f}]")
        for a, b in intervals(tau):
            lo, hi = bounds(interval_ratio(b1, b0, a, b))
            report.append(
                f"Risikoverhaeltnis Tage {a}-{b - 1}: "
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

        if primary is None:          # Plots: Regel death_first
            primary = {"s1": s1, "s0": s0, "b1": b1, "b0": b0, "seen": seen}

    text = "\n".join(report)
    print(text)
    (OUT_DIR / f"RMST_AG{AGE}{suffix}_T{tau}.txt").write_text(text + "\n",
                                                             encoding="utf-8")
    make_plots(primary, label, suffix, tau)
    return primary


def analyse(label: str) -> dict:
    """Rechnet alle Horizonte fuer einen Datensatz."""
    path = DATA_CONFIG[label][0]
    print(f"\n================ {label} ================")
    if not path.exists():
        print(f"WARNUNG: Datei fehlt, uebersprungen: {path}")
        return {}

    people, end = load_people(path)
    cells, counts = to_cells(people)
    doses = cells[cells[:, 1] < NEVER, 1]
    if doses.size == 0:
        raise ValueError("Keine ersten Dosen gefunden.")
    first = int(doses.min())
    total_doses = int((people.dose < NEVER).sum())

    results = {}
    for tau, full in HORIZONS:
        used = tau if full else horizon_for(cells, counts, first, end, tau)
        results[tau] = analyse_horizon(label, cells, counts, first, end, used,
                                       full, total_doses)
    return results


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results = {label: analyse(label) for label in DATA_SETS}
    for tau, _ in HORIZONS:
        same = {label: r[tau] for label, r in results.items() if tau in r}
        if len(same) > 1:
            make_comparison(same, tau)
    print(f"\nHinweis: HVE ist nicht kontrolliert. Plots und Tabellen: {OUT_DIR}")


if __name__ == "__main__":
    main()
