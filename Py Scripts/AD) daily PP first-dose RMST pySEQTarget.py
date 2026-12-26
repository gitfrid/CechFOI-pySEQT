#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Per-Protocol-RMST-Analyse (erste Dosis, tägliche Trials) mit pySEQTarget.

Abgeglichen mit der Dokumentation von pySEQTarget 0.14.8:
    pip install -U "pySEQTarget[condense]==0.14.8"

Zuerst mit TEST_MODE = True laufen lassen.
"""

from __future__ import annotations

import gc
import traceback
from datetime import date
from importlib.metadata import version
from pathlib import Path
from typing import Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import polars as pl

from pySEQTarget import SEQopts, SEQuential

# =============================================================================
# KONFIGURATION
# =============================================================================
TEST_MODE = True          # True: kleine Stichprobe, nur zum Prüfen des Ablaufs
TEST_PERSONS = 5_000

AGE = 70
AGE_REF_YEAR = 2023
STUDY_START = date(2020, 1, 1)

DATA_SETS = ["real", "sim", "reclassified"]
BASE = Path(r"C:\CechFOI-pySEQT")
TERRA = BASE / "Terra"
DATA_CONFIG = {
    "real": (TERRA / f"Vesely_106_202403141131_AG{AGE}.csv", ""),
    "sim": (TERRA / f"AA) case3_sim_deaths_sim_real_doses_with_constraint_AG{AGE}.csv",
            "_SIM"),
    "reclassified": (TERRA / f"AA) real_data_sim_dose_DeathOrAlive_reclassified_PCT5_uvx_as_vx_AG{AGE}.csv",
                     "_RECLASSIFIED"),
}

ADMIN_END_EXCLUSIVE: Optional[date] = None
SAFETY_BUFFER = 30

HORIZONS = [(180, True), (700, False)]
MIN_AT_RISK = 50 if TEST_MODE else 500
CUTS = [0, 14, 28, 60, 90, 180, 365, 540, 700]

N_BOOT = 5 if TEST_MODE else 500
BOOT_FRACTION = 0.5       # m-out-of-n
SELECTION_SAMPLE = 0.05   # Anteil der ungeimpften Person-Trials
USE_CONDENSE = True       # benötigt torch
SEED = 20251231

OUT_DIR = BASE / "Plot Results" / "AD) daily PP first-dose RMST pySEQTarget"
if TEST_MODE:
    OUT_DIR = OUT_DIR / "TEST"

NEVER = 10**7


# =============================================================================
# DATEN LADEN
# =============================================================================
def to_day(text: pd.Series) -> tuple[np.ndarray, np.ndarray]:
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

    people = pd.DataFrame({"death": death[keep], "dose": dose[keep]})
    if people.empty:
        raise ValueError("Keine Personen im gewählten Geburtsjahrgang.")
    if not (people.death < NEVER).any() or not (people.dose < NEVER).any():
        raise ValueError("Keine Todesfälle oder keine ersten Dosen gefunden.")

    last_death = int(people.loc[people.death < NEVER, "death"].max())
    last_dose = int(people.loc[people.dose < NEVER, "dose"].max())
    if ADMIN_END_EXCLUSIVE is None:
        end = min(last_death, last_dose) - SAFETY_BUFFER
    else:
        end = (ADMIN_END_EXCLUSIVE - STUDY_START).days

    origin = pd.Timestamp(STUDY_START)

    def as_date(d: int) -> date:
        return (origin + pd.Timedelta(days=int(d))).date()

    print(f"Letzter Tod: {as_date(last_death)} | letzte erste Dosis: "
          f"{as_date(last_dose)} | Ende (exklusiv): {as_date(end)}")

    people.loc[people.death >= end, "death"] = NEVER
    people.loc[people.dose >= end, "dose"] = NEVER

    both = (people.death < NEVER) & (people.dose < NEVER)
    print(f"Personen: {len(people):,} | Tode: {(people.death < NEVER).sum():,} "
          f"| erste Dosen: {(people.dose < NEVER).sum():,}")
    print(f"Tod und Dosis am selben Tag: "
          f"{(both & (people.death == people.dose)).sum():,} | "
          f"Dosis NACH Todesdatum (Datenfehler): "
          f"{(both & (people.dose > people.death)).sum():,}")
    return people, end


# =============================================================================
# LONG-FORMAT
# =============================================================================
def prepare_seq_data(people: pd.DataFrame, first_day: int, end_day: int,
                     tau: int, dose_first: bool) -> pl.DataFrame:
    """
    Eine Zeile pro Person und Tag, time beginnt bei 0 und ist lückenlos.

    tx_init  = Behandlungs-STATUS: ab dem Dosistag dauerhaft 1.
    eligible = zu Tagesbeginn lebend und noch ungeimpft.
    """
    death = people["death"].to_numpy(np.int64)
    dose = people["dose"].to_numpy(np.int64)

    # Dosis nach dem Tod ignorieren; am Todestag je nach Regel
    ignore = (dose > death) if dose_first else (dose >= death)
    dose = np.where(ignore, NEVER, dose)

    # Zeilen nach Dosis + tau werden von keinem Trial mehr benötigt
    last = np.minimum(np.minimum(death, end_day - 1), dose + tau + 1)
    length = np.clip(last - first_day + 1, 0, None)

    ids = np.repeat(np.arange(len(people), dtype=np.int64), length)
    starts = np.repeat(np.cumsum(length) - length, length)
    times = np.arange(length.sum(), dtype=np.int64) - starts
    day = first_day + times

    return pl.DataFrame({
        "id": ids,
        "time": times,
        "eligible": (day <= dose[ids]).astype(np.int8),
        "tx_init": (day >= dose[ids]).astype(np.int8),
        "outcome": (day == death[ids]).astype(np.int8),
    })


# =============================================================================
# pySEQTarget
# =============================================================================
def extract_curves(km, tau: int) -> tuple[np.ndarray, np.ndarray]:
    """Überlebenskurven (Tag 0..tau) für Arm 1 und Arm 0 aus km_data."""
    if not isinstance(km, pd.DataFrame):
        km = pd.DataFrame(km.to_dict(as_series=False))

    def fail(reason: str):
        raise ValueError(f"km_data nicht lesbar ({reason}).\n"
                         f"Spalten: {km.columns.tolist()}\n{km.head(10)}")

    arm_col = next((c for c in km.columns if str(c).startswith("tx_init")), None)
    if arm_col is None or "followup" not in km.columns:
        fail("Arm- oder followup-Spalte fehlt")

    value_col, is_risk, data = None, False, km
    if "survival" in km.columns:
        value_col = "survival"
    else:
        value_col = next((c for c in ["pred", "value"] if c in km.columns), None)
        for col in km.columns:
            labels = km[col].astype(str).str.lower()
            if (labels == "survival").any():
                data = km[labels == "survival"]
                break
            if (labels == "risk").any():
                data, is_risk = km[labels == "risk"], True
                break
        else:
            fail("weder Survival noch Risiko erkennbar")
    if value_col is None:
        fail("keine Wertespalte")

    arms = pd.to_numeric(data[arm_col].astype(str), errors="coerce")
    curves = []
    for level in (1, 0):
        rows = data[arms == level].sort_values("followup")
        if rows.empty or rows["followup"].duplicated().any():
            fail(f"Arm {level} fehlt oder ist nicht eindeutig")
        s = rows[value_col].to_numpy(float)
        if is_risk:
            s = 1.0 - s
        if s[0] < 1.0 - 1e-12:           # Startpunkt S(0)=1 ergänzen
            s = np.concatenate([[1.0], s])
        if len(s) < tau + 1:
            fail(f"Kurve endet bei Tag {len(s) - 1}, benötigt {tau}")
        curves.append(s[:tau + 1])
    return curves[0], curves[1]


def run_pyseqtarget(df: pl.DataFrame, tau: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Ein Lauf ohne internes Bootstrap; liefert S1 und S0."""
    options = SEQopts(
        km_curves=True,
        # Per-Protocol braucht Gewichte: Zensierung hängt von der Kalenderzeit ab
        weighted=True,
        numerator="1",
        denominator='cr(time, df=5, constraints="center")',
        weight_p99=True,
        # flexibles Outcome-Modell, Effekt darf sich über das Follow-up ändern
        covariates=('tx_init_bas*cr(followup, df=6, constraints="center")'
                    ' + cr(trial, df=5, constraints="center")'),
        followup_max=tau,
        selection_random=True,
        selection_sample=SELECTION_SAMPLE,
        condense=USE_CONDENSE,
        seed=seed,
        plot_type="survival",
    )
    model = SEQuential(
        df,
        id_col="id",
        time_col="time",
        eligible_col="eligible",
        treatment_col="tx_init",
        outcome_col="outcome",
        method="censoring",
        parameters=options,
    )
    model.expand()
    model.fit()
    model.survival()
    km = model.collect().retrieve_data("km_data")
    return extract_curves(km, tau)


# =============================================================================
# RMST UND BOOTSTRAP
# =============================================================================
def cumulative_rmst(survival: np.ndarray) -> np.ndarray:
    steps = (survival[1:] + survival[:-1]) / 2
    return np.concatenate([[0.0], np.cumsum(steps)])


def interval_ratio(s1: np.ndarray, s0: np.ndarray, a: int, b: int) -> float:
    r1 = 1 - s1[b] / s1[a]
    r0 = 1 - s0[b] / s0[a]
    return r1 / r0 if r0 > 0 else np.nan


def estimate(people: pd.DataFrame, first: int, end: int, tau: int,
             dose_first: bool, seed: int) -> dict:
    df = prepare_seq_data(people, first, end, tau, dose_first)
    s1, s0 = run_pyseqtarget(df, tau, seed)
    rmst1, rmst0 = cumulative_rmst(s1), cumulative_rmst(s0)
    return {"s1": s1, "s0": s0, "rmst1": rmst1, "rmst0": rmst0,
            "delta": rmst1 - rmst0}


def bootstrap_ci(people: pd.DataFrame, first: int, end: int, tau: int,
                 dose_first: bool, point: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """
    Personen-Bootstrap (m-out-of-n) über die komplette Pipeline.
    Abweichungen vom Punktschätzer werden mit sqrt(m/n) reskaliert.
    """
    rng = np.random.default_rng(SEED)
    n = len(people)
    m = int(round(BOOT_FRACTION * n))
    deltas = []
    for b in range(N_BOOT):
        sample = people.iloc[rng.integers(0, n, size=m)].reset_index(drop=True)
        try:
            res = estimate(sample, first, end, tau, dose_first, SEED + b + 1)
            deltas.append(res["delta"])
        except Exception as exc:
            print(f"    Bootstrap {b + 1} fehlgeschlagen: {exc}")
        gc.collect()
        if (b + 1) % 10 == 0:
            print(f"    Bootstrap {b + 1}/{N_BOOT}")

    if len(deltas) < 2:
        nan = np.full(tau + 1, np.nan)
        return nan, nan, len(deltas)
    deviation = np.sqrt(m / n) * (np.asarray(deltas) - point)
    low, high = point + np.percentile(deviation, [2.5, 97.5], axis=0)
    return low, high, len(deltas)


def horizon_for(people: pd.DataFrame, end_day: int, tau: int) -> int:
    """Größtes t <= tau, bei dem noch MIN_AT_RISK Initiierende beobachtet sind."""
    init = people[(people["dose"] < people["death"]) & (people["dose"] < end_day)]
    follow = np.minimum(init["death"], end_day) - init["dose"]
    if len(follow) < MIN_AT_RISK:
        raise ValueError("Zu wenige Initiierende für den langen Horizont.")
    return int(min(tau, np.sort(follow.to_numpy())[-MIN_AT_RISK]))


# =============================================================================
# HAUPTPROGRAMM
# =============================================================================
def analyse_dataset(label: str) -> list[dict]:
    path, suffix = DATA_CONFIG[label]
    print(f"\n================ {label} ================")
    if not path.exists():
        print(f"WARNUNG: Datei fehlt, übersprungen: {path}")
        return []

    people, end = load_people(path)
    first = int(people.loc[people["dose"] < NEVER, "dose"].min())
    if TEST_MODE and len(people) > TEST_PERSONS:
        people = people.sample(TEST_PERSONS, random_state=SEED).reset_index(drop=True)

    summary = []
    for tau, full in HORIZONS:
        used_tau = tau if full else horizon_for(people, end, tau)
        print(f"\n--- Horizont TAU={used_tau} ---")

        for rule, dose_first in [("death_first", False), ("dose_first", True)]:
            print(f"  Regel: {rule}")
            try:
                res = estimate(people, first, end, used_tau, dose_first, SEED)
            except Exception:
                traceback.print_exc()
                continue

            low, high, n_ok = bootstrap_ci(people, first, end, used_tau,
                                           dose_first, res["delta"])
            print(f"  ΔRMST({used_tau}) = {res['delta'][-1]:.3f} Tage "
                  f"[95%-KI {low[-1]:.3f}; {high[-1]:.3f}], {n_ok} Replikate")

            row = {"dataset": label, "rule": rule, "tau": used_tau,
                   "delta_rmst_days": res["delta"][-1],
                   "ci_low": low[-1], "ci_high": high[-1], "n_boot_ok": n_ok}
            for a, b in zip(CUTS[:-1], CUTS[1:]):
                if b <= used_tau:
                    rr = interval_ratio(res["s1"], res["s0"], a, b)
                    row[f"risk_ratio_{a}_{b - 1}"] = rr
                    print(f"    Risikoverhältnis Tage {a}-{b - 1}: {rr:.3f}")
            summary.append(row)

            stem = f"AG{AGE}{suffix}_T{used_tau}_{rule}"
            days = np.arange(used_tau + 1)
            pd.DataFrame({
                "followup_day": days,
                "survival_initiation": res["s1"],
                "survival_no_initiation": res["s0"],
                "rmst_initiation": res["rmst1"],
                "rmst_no_initiation": res["rmst0"],
                "delta_rmst_days": res["delta"],
                "delta_ci_low": low,
                "delta_ci_high": high,
            }).to_csv(OUT_DIR / f"RMST_{stem}.csv", index=False)

            fig, ax = plt.subplots(figsize=(8, 4))
            ax.plot(days, res["delta"], color="black", label="ΔRMST(t)")
            ax.fill_between(days, low, high, color="black", alpha=0.15,
                            label="95%-KI (punktweise)")
            ax.axhline(0, color="gray", ls="--")
            ax.set_xlabel("Tage seit Trial-Start")
            ax.set_ylabel("ΔRMST(t) (Tage)")
            ax.set_title(f"ΔRMST(t), {label}, TAU={used_tau} ({rule})")
            ax.legend()
            fig.savefig(OUT_DIR / f"DeltaRMST_{stem}.png", dpi=150,
                        bbox_inches="tight")
            plt.close(fig)

    return summary


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"pySEQTarget {version('pySEQTarget')}")
    if TEST_MODE:
        print("*** TEST_MODE: Ergebnisse und KI sind NICHT interpretierbar ***")

    summary = []
    for label in DATA_SETS:
        summary.extend(analyse_dataset(label))
        pd.DataFrame(summary).to_csv(OUT_DIR / f"Summary_AG{AGE}.csv", index=False)
    print(f"\nFertig. {len(summary)} Analysen erfolgreich. Ergebnisse in: {OUT_DIR}")


if __name__ == "__main__":
    main()
