#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Creates PNG plots and the results section for README.md from both
AC) custom estimator and AD) pySEQTarget results.

Requires: pip install pandas matplotlib
"""

import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


AGE = 70
SHORT = 180

DATASETS = {
    "real": "",
    "sim": "_SIM",
    "reclassified": "_RECLASSIFIED",
}

COLORS = {
    "real": "black",
    "sim": "tab:blue",
    "reclassified": "tab:orange",
}


def find_repo_root() -> Path:
    """
    Find repository root. Normally this script is in <repo>/Py Scripts.
    """
    here = Path(__file__).resolve().parent
    candidates = (
        here,
        here.parent,
        Path(r"C:\github\CechFOI-pySEQT"),
    )
    for candidate in candidates:
        # "Plot Results" marks the root; a README.md may also lie in "Py Scripts".
        if (candidate / "Plot Results").is_dir():
            return candidate
    return Path(r"C:\github\CechFOI-pySEQT")


BASE = find_repo_root()
README = BASE / "README.md"
IMG = BASE / "docs" / "rmst_seqtrial"

SOURCES = {
    "AC": BASE / "Plot Results" / "AC) daily PP first-dose RMST initiators",
    "AD": BASE / "Plot Results" / "AD) daily PP first-dose RMST pySEQTarget",
}


def stem(suffix: str, tau: int) -> str:
    return f"RMST_AG{AGE}{suffix}_T{tau}"


def long_tau(src: Path, suffix: str):
    """
    Return the newest long horizon (> SHORT) found in CSV file names.
    Example: RMST_AG70_SIM_T689_death_first.csv -> 689
    """
    pattern = re.compile(rf"RMST_AG{AGE}{suffix}_T(\d+)_death_first\.csv")
    found = []

    if not src.exists():
        return None

    for path in src.glob("*.csv"):
        match = pattern.fullmatch(path.name)
        if match and int(match.group(1)) > SHORT:
            found.append((path.stat().st_mtime, int(match.group(1))))

    if not found:
        return None

    # newest file by modification time
    return max(found)[1]


def load_and_normalize(path: Path) -> pd.DataFrame:
    """
    Load result CSV and normalize column names.

    AC uses:
        delta_rmst_lower_95, delta_rmst_upper_95

    AD uses:
        delta_ci_low, delta_ci_high
    """
    frame = pd.read_csv(path, index_col="followup_day")

    if "delta_ci_low" in frame.columns:
        frame = frame.rename(
            columns={
                "delta_ci_low": "delta_rmst_lower_95",
                "delta_ci_high": "delta_rmst_upper_95",
            }
        )

    return frame


def report_line(src: Path, suffix: str, tau: int, start_en: str, start_de: str) -> str:
    """
    Extract a line from the AC text report. Works with English and old German reports.
    """
    text_path = src / f"{stem(suffix, tau)}.txt"

    if not text_path.exists():
        return "N/A"

    text = text_path.read_text(encoding="utf-8")

    for line in text.splitlines():
        if line.startswith(start_en) or line.startswith(start_de):
            return line.split(": ", 1)[1]

    return "N/A"


def delta_cell(frame: pd.DataFrame) -> str:
    row = frame.iloc[-1]
    return (
        f"{row.delta_rmst_days:.2f} "
        f"[{row.delta_rmst_lower_95:.2f}; {row.delta_rmst_upper_95:.2f}]"
    )


def thin_line(ax, frame: pd.DataFrame) -> None:
    """
    Dotted vertical line where fewer than 10% of initiators are observed.
    """
    if "share_initiators_observed" not in frame.columns:
        return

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
    """
    Common y-axis limits with small padding.
    """
    low = min(v.min() for v in values)
    high = max(v.max() for v in values)
    pad = 0.05 * (high - low)
    return low - pad, high + pad


def replace_results_section(text: str, table: str, nl: str) -> tuple[str, int]:
    """
    Replace content between:
        <!-- RESULTS:START -->
        <!-- RESULTS:END -->
    """
    start_marker = "<!-- RESULTS:START -->"
    end_marker = "<!-- RESULTS:END -->"

    i = text.find(start_marker)
    j = text.find(end_marker)

    if i == -1 or j == -1 or i > j:
        return text, 0

    line_end = text.find("\n", i)

    if line_end == -1 or line_end > j:
        return text[:i + len(start_marker)] + nl + table + text[j:], 1

    return text[:line_end + 1] + table + text[j:], 1


def replace_plots_section(text: str, plot_md: str, nl: str) -> tuple[str, int]:
    """
    Replace the plot section between:
        <!-- PLOTS:START -->
        <!-- PLOTS:END -->

    If these markers do not exist yet, they are inserted after
    <!-- RESULTS:END --> and before the explanatory 'Comparison' heading.
    """
    start_marker = "<!-- PLOTS:START -->"
    end_marker = "<!-- PLOTS:END -->"

    i = text.find(start_marker)
    j = text.find(end_marker)

    # Markers already exist: replace only their content.
    if i != -1 and j != -1 and i < j:
        line_end = text.find("\n", i)

        if line_end == -1 or line_end > j:
            return text[:i + len(start_marker)] + nl + plot_md + text[j:], 1

        return text[:line_end + 1] + plot_md + text[j:], 1

    # First run: remove old manually created plot tables and insert markers.
    results_end = text.find("<!-- RESULTS:END -->")

    if results_end != -1:
        line_end = text.find("\n", results_end)
        after_results = len(text) if line_end == -1 else line_end + 1
    else:
        after_results = len(text)

    # Find the final explanatory 'Comparison' heading.
    # Use the following sentence to avoid matching 'Comparison (AC)' or 'Comparison (AD)'.
    shaded = text.find("Shaded bands are 95 % bootstrap intervals", after_results)
    comp = -1

    if shaded != -1:
        comp = text.rfind("Comparison", after_results, shaded)

    if comp == -1:
        match = re.search(r"(?m)^Comparison[ \t]*\r?$", text[after_results:])
        if match:
            comp = after_results + match.start()

    if comp == -1:
        comp = text.find("How to read the results", after_results)

    if comp == -1:
        comp = len(text)

    if comp < after_results:
        comp = after_results

    block = start_marker + nl + plot_md + end_marker + nl + nl
    return text[:after_results] + block + text[comp:], 1


def main() -> None:
    IMG.mkdir(parents=True, exist_ok=True)

    if not README.exists():
        raise SystemExit(f"README not found: {README}")

    print(f"Repo root: {BASE}")
    print(f"README:    {README}")
    print(f"Images:    {IMG}")

    rows_ac = []
    plot_md = ""
    all_data = {}

    # ------------------------------------------------------------------
    # Load AC and AD results
    # ------------------------------------------------------------------
    for method, src in SOURCES.items():
        if not src.exists():
            print(f"WARNUNG: Quellverzeichnis fehlt: {src}")
            continue

        print(f"Quelle {method}: {src}")

        method_data = {}

        for label, suffix in DATASETS.items():
            tau = long_tau(src, suffix)

            if tau is None:
                print(f"WARNUNG: keine langen Ergebnisse fuer {method} {label}")
                continue

            short_path = src / f"{stem(suffix, SHORT)}_death_first.csv"
            long_path = src / f"{stem(suffix, tau)}_death_first.csv"

            if not short_path.exists() or not long_path.exists():
                print(f"WARNUNG: CSVs fehlen fuer {method} {label}: tau={tau}")
                continue

            short_df = load_and_normalize(short_path)
            long_df = load_and_normalize(long_path)

            method_data[label] = {
                "short": short_df,
                "long": long_df,
                "tau": tau,
            }

            # Use AC for the compact results table at the top of README.
            if method == "AC":
                rr = report_line(
                    src,
                    suffix,
                    SHORT,
                    "Risk ratio days 0-13",
                    "Risikoverhaeltnis Tage 0-13",
                )

                rows_ac.append(
                    f"| {label} | {delta_cell(short_df)} | "
                    f"{delta_cell(long_df)} (t = {tau}) | {rr} |"
                )

        if method_data:
            all_data[method] = method_data

    if not any(all_data.values()):
        raise SystemExit("Keine Ergebnisse in den Quellverzeichnissen gefunden.")

    # ------------------------------------------------------------------
    # Common y-limits over AC and AD for easier comparison
    # ------------------------------------------------------------------
    all_long_frames = [
        item["long"]
        for method_frames in all_data.values()
        for item in method_frames.values()
    ]

    delta_lim = limits(
        [
            frame[column]
            for frame in all_long_frames
            for column in ("delta_rmst_lower_95", "delta_rmst_upper_95")
        ]
    )

    surv_lim = limits(
        [
            frame[column]
            for frame in all_long_frames
            for column in ("survival_initiation", "survival_no_initiation")
        ]
    )

    rmst_lim = limits(
        [
            frame[column]
            for frame in all_long_frames
            for column in ("rmst_initiation", "rmst_no_initiation")
        ]
    )

    # ------------------------------------------------------------------
    # Create plots and Markdown for both AC and AD
    # ------------------------------------------------------------------
    for method, data in all_data.items():
        if not data:
            continue

        method_title = "Custom Estimator" if method == "AC" else "pySEQTarget"
        plot_md += f"\n### {method}) {method_title}\n\n"

        # Delta RMST table
        plot_md += "**ΔRMST(t), long horizon**\n\n"
        plot_md += "| real | sim | reclassified |\n"
        plot_md += "| --- | --- | --- |\n"
        plot_md += "|"

        for label in DATASETS.keys():
            if label not in data:
                plot_md += " N/A |"
                continue

            frame = data[label]["long"]

            fig, ax = plt.subplots(figsize=(6, 4.2))
            ax.fill_between(
                frame.index,
                frame.delta_rmst_lower_95,
                frame.delta_rmst_upper_95,
                alpha=0.25,
            )
            ax.plot(frame.index, frame.delta_rmst_days, color="black")
            ax.axhline(0, color="gray", linestyle="--")
            ax.set_ylim(delta_lim)
            thin_line(ax, frame)

            fname = f"{method.lower()}_{label}_delta.png"
            save(
                fig,
                ax,
                f"ΔRMST(t), {label} ({method}, not adjusted for HVE)",
                "ΔRMST (days)",
                fname,
            )

            plot_md += f" ![ΔRMST {label}](docs/rmst_seqtrial/{fname}) |"

        plot_md += "\n\n"

        # Survival table
        plot_md += "**Survival curves**\n\n"
        plot_md += "| real | sim | reclassified |\n"
        plot_md += "| --- | --- | --- |\n"
        plot_md += "|"

        for label in DATASETS.keys():
            if label not in data:
                plot_md += " N/A |"
                continue

            frame = data[label]["long"]

            fig, ax = plt.subplots(figsize=(6, 4.2))
            ax.plot(
                frame.index,
                frame.survival_initiation,
                color="green",
                label="Dose 1",
            )
            ax.plot(
                frame.index,
                frame.survival_no_initiation,
                color="red",
                label="No dose 1 (estimated)",
            )
            ax.set_ylim(surv_lim)
            thin_line(ax, frame)
            ax.legend()

            fname = f"{method.lower()}_{label}_survival.png"
            save(
                fig,
                ax,
                f"Survival, {label} ({method})",
                "Survival probability",
                fname,
            )

            plot_md += f" ![Survival {label}](docs/rmst_seqtrial/{fname}) |"

        plot_md += "\n\n"

        # RMST table
        plot_md += "**RMST curves**\n\n"
        plot_md += "| real | sim | reclassified |\n"
        plot_md += "| --- | --- | --- |\n"
        plot_md += "|"

        for label in DATASETS.keys():
            if label not in data:
                plot_md += " N/A |"
                continue

            frame = data[label]["long"]

            fig, ax = plt.subplots(figsize=(6, 4.2))
            ax.plot(
                frame.index,
                frame.rmst_initiation,
                color="green",
                label="Dose 1",
            )
            ax.plot(
                frame.index,
                frame.rmst_no_initiation,
                color="red",
                label="No dose 1 (estimated)",
            )
            ax.set_ylim(rmst_lim)
            thin_line(ax, frame)
            ax.legend()

            fname = f"{method.lower()}_{label}_rmst.png"
            save(
                fig,
                ax,
                f"RMST(t), {label} ({method})",
                "RMST (days)",
                fname,
            )

            plot_md += f" ![RMST {label}](docs/rmst_seqtrial/{fname}) |"

        plot_md += "\n\n"

        # Comparison plot for this method
        fig, ax = plt.subplots(figsize=(9, 4.5))

        for label, item in data.items():
            frame = item["long"]
            ax.plot(
                frame.index,
                frame.delta_rmst_days,
                color=COLORS[label],
                label=label,
            )

        ax.axhline(0, color="gray", linestyle="--")
        ax.legend()

        fname = f"{method.lower()}_comparison_delta.png"
        save(
            fig,
            ax,
            f"ΔRMST(t): real vs. sim vs. reclassified ({method})",
            "ΔRMST (days)",
            fname,
        )

        plot_md += f"**Comparison ({method})**\n\n"
        plot_md += f"![Comparison {method}](docs/rmst_seqtrial/{fname})\n\n"

    # ------------------------------------------------------------------
    # Update README.md
    # ------------------------------------------------------------------
    text = README.read_text(encoding="utf-8")
    nl = "\r\n" if "\r\n" in text else "\n"

    # Top results table: use AC if available.
    if rows_ac:
        table = "\n".join(
            [
                "| Dataset | ΔRMST 180 days [95 % CI] | ΔRMST long horizon [95 % CI] "
                "| Mortality ratio days 0–13 [95 % CI] |",
                "|---|---:|---:|---:|",
                *rows_ac,
            ]
        )

        table = table.replace("\n", nl)
        if not table.endswith(nl):
            table += nl

        text, count = replace_results_section(text, table, nl)

        if count != 1:
            print("WARNUNG: RESULTS-Markierungen in der README nicht gefunden.")
    else:
        print("WARNUNG: keine AC-Ergebniszeilen fuer die Ergebnistabelle gefunden.")

    # Plot section for AC and AD.
    plot_md = plot_md.replace("\n", nl)
    if not plot_md.endswith(nl):
        plot_md += nl

    text, count = replace_plots_section(text, plot_md, nl)

    if count != 1:
        print("WARNUNG: Plot-Bereich in der README nicht aktualisiert.")

    README.write_text(text, encoding="utf-8")

    print(f"Plots geschrieben nach: {IMG}")
    print(f"README aktualisiert:    {README}")


if __name__ == "__main__":
    main()