#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Erzeugt aus den Ergebnis-CSVs von daily_PP_first_dose_RMST_plots.py
die PNG-Plots und die Ergebnistabelle fuer README_PartII_RMST.md.

Benoetigt: pip install numpy pandas matplotlib
"""
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

AGE = 70
SRC = Path(r"C:\github\CechFOI-pySEQT\Plot Results\AD) daily PP first-dose RMST initiators")
REPO = Path(r"C:\github\CechFOI-pySEQT")
README = REPO / "README.md"
IMG = REPO / "docs" / "rmst_seqtrial"

DATASETS = {"real": "", "sim": "_SIM", "reclassified": "_RECLASSIFIED"}
COLORS = {"real": "black", "sim": "tab:blue", "reclassified": "tab:orange"}
SHORT = 180


def stem(suffix: str, tau: int) -> str:
    return f"RMST_AG{AGE}{suffix}_T{tau}"


def long_tau(suffix: str):
    """Horizont des neuesten langen Laufs (> SHORT) oder None."""
    pattern = re.compile(rf"RMST_AG{AGE}{suffix}_T(\d+)_death_first\.csv")
    found = []
    for path in SRC.glob("*.csv"):
        match = pattern.fullmatch(path.name)
        if match and int(match[1]) > SHORT:
            found.append((path.stat().st_mtime, int(match[1])))
    return max(found)[1] if found else None


def report_line(suffix: str, tau: int, start: str) -> str:
    """Erste passende Zeile (= Regel death_first) aus dem Textbericht."""
    text = (SRC / f"{stem(suffix, tau)}.txt").read_text(encoding="utf-8")
    line = next(l for l in text.splitlines() if l.startswith(start))
    return line.split(": ", 1)[1]


def delta_cell(frame: pd.DataFrame) -> str:
    row = frame.iloc[-1]
    return (f"{row.delta_rmst_days:.2f} [{row.delta_rmst_lower_95:.2f}; "
            f"{row.delta_rmst_upper_95:.2f}]")


def thin_line(ax, frame) -> None:
    thin = frame.index[frame.share_initiators_observed < 0.10]
    if len(thin):
        ax.axvline(thin[0], color="gray", linestyle=":")


def save(fig, ax, title: str, ylabel: str, name: str) -> None:
    ax.set_title(title)
    ax.set_xlabel("Days since dose 1 / trial start")
    ax.set_ylabel(ylabel)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(IMG / name, dpi=130)
    plt.close(fig)


def limits(values) -> tuple[float, float]:
    low, high = min(v.min() for v in values), max(v.max() for v in values)
    pad = 0.05 * (high - low)
    return low - pad, high + pad


def main() -> None:
    IMG.mkdir(parents=True, exist_ok=True)
    data, rows = {}, []
    for label, suffix in DATASETS.items():
        tau = long_tau(suffix)
        if tau is None:
            print(f"WARNUNG: keine Ergebnisse fuer {label}")
            continue
        short = pd.read_csv(SRC / f"{stem(suffix, SHORT)}_death_first.csv")
        long = pd.read_csv(SRC / f"{stem(suffix, tau)}_death_first.csv",
                           index_col="followup_day")
        data[label] = long
        rows.append(
            f"| {label} | {delta_cell(short)} | {delta_cell(long)} (t = {tau}) "
            f"| {report_line(suffix, SHORT, 'Risikoverhaeltnis Tage 0-13')} |")

    if not data:
        raise SystemExit(f"Keine Ergebnisse in {SRC}")

    # Gleiche y-Achsen, damit die Datensaetze nebeneinander vergleichbar sind.
    delta_lim = limits([f[c] for f in data.values()
                        for c in ("delta_rmst_lower_95", "delta_rmst_upper_95")])
    surv_lim = limits([f[c] for f in data.values()
                       for c in ("survival_initiation", "survival_no_initiation")])
    rmst_lim = limits([f[c] for f in data.values()
                       for c in ("rmst_initiation", "rmst_no_initiation")])

    for label, f in data.items():
        fig, ax = plt.subplots(figsize=(6, 4.2))
        ax.fill_between(f.index, f.delta_rmst_lower_95, f.delta_rmst_upper_95,
                        alpha=0.25)
        ax.plot(f.index, f.delta_rmst_days, color="black")
        ax.axhline(0, color="gray", linestyle="--")
        ax.set_ylim(delta_lim)
        thin_line(ax, f)
        save(fig, ax, f"ΔRMST(t), {label} (not adjusted for HVE)",
             "ΔRMST (days)", f"{label}_delta.png")

        for kind, cols, ylim, title, ylabel in (
            ("survival", ("survival_initiation", "survival_no_initiation"),
             surv_lim, "Survival", "Survival probability"),
            ("rmst", ("rmst_initiation", "rmst_no_initiation"),
             rmst_lim, "RMST(t)", "RMST (days)"),
        ):
            fig, ax = plt.subplots(figsize=(6, 4.2))
            ax.plot(f.index, f[cols[0]], color="green", label="Dose 1")
            ax.plot(f.index, f[cols[1]], color="red",
                    label="No dose 1 (estimated)")
            ax.set_ylim(ylim)
            thin_line(ax, f)
            ax.legend()
            save(fig, ax, f"{title}, {label}", ylabel, f"{label}_{kind}.png")

    fig, ax = plt.subplots(figsize=(9, 4.5))
    for label, f in data.items():
        ax.plot(f.index, f.delta_rmst_days, color=COLORS[label], label=label)
    ax.axhline(0, color="gray", linestyle="--")
    ax.legend()
    save(fig, ax, "ΔRMST(t): real vs. sim vs. reclassified", "ΔRMST (days)",
         "comparison_delta.png")

    table = "\n".join([
        "| Dataset | ΔRMST 180 days [95 % CI] | ΔRMST long horizon [95 % CI] "
        "| Mortality ratio days 0–13 [95 % CI] |",
        "|---|---|---|---|",
        *rows,
    ])
    text = README.read_text(encoding="utf-8")
    text, count = re.subn(
        r"(<!-- RESULTS:START -->\n).*?(\n<!-- RESULTS:END -->)",
        lambda m: m[1] + table + m[2], text, flags=re.S)
    if count != 1:
        raise SystemExit("RESULTS-Markierungen in der README nicht gefunden.")
    README.write_text(text, encoding="utf-8")
    print(f"Plots: {IMG}\nTabelle aktualisiert: {README}")


if __name__ == "__main__":
    main()
