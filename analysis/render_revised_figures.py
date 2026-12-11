#!/usr/bin/env python3
"""Render the revised AJRCMB figures and write one authoritative data source per figure."""

import argparse
import csv
from pathlib import Path
from statistics import mean, variance
from math import isclose, sqrt

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, StrMethodFormatter
from matplotlib.transforms import blended_transform_factory
import numpy as np
from scipy.stats import t


INK = "#213341"
GRID = "#dbe2e7"
MUTED = "#506571"
MO = "#285d74"
REDS = "#873d57"
FEMALE = "#285d74"
MALE = "#873d57"
WHITE = "#ffffff"
WIDTH = 6.36

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5, "axes.unicode_minus": True,
    "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "pdf.fonttype": 42, "ps.fonttype": 42, "mathtext.fontset": "dejavusans",
})


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def source_path(prefix, suffix="source"):
    return prefix.with_name(f"{prefix.name}_{suffix}.tsv")


def save_figure(fig, prefix):
    fig.savefig(prefix.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(prefix.with_suffix(".png"), dpi=600)
    plt.close(fig)


def study_cell_check(row, animals):
    """A saturated fit is a weighted difference of independent arm-cell means."""
    cohort, organ = row["cohort"], row["endpoint"].lower()
    within = [animal for animal in animals if animal["cohort"] == cohort]
    sexes = ("female", "male")
    phases = ("",) if cohort == "MoTrPAC" else ("ZT05", "ZT17")
    difference, variance_terms = [], []
    for sex in sexes:
        for phase in phases:
            groups = {arm: [float(animal[f"{organ}_log2cpm"]) for animal in within
                            if animal["sex"] == sex and animal["zt"] == phase
                            and animal["treated"] == arm] for arm in ("0", "1")}
            expected_cell_size = 5 if cohort == "MoTrPAC" else 3
            assert all(len(group) == expected_cell_size for group in groups.values())
            difference.append(mean(groups["1"]) - mean(groups["0"]))
            # In a saturated cell, leverage is 1/n for each animal.
            variance_terms.extend(variance(group) / (len(group) - 1) for group in groups.values())
    estimate = mean(difference)
    se = sqrt(sum(variance_terms)) / len(difference)
    df = len(within) - len(variance_terms)
    half_width = se * t.ppf(0.975, df)
    assert int(row["n"]) == len(within) and int(row["df"]) == df
    for name, expected in (("estimate", estimate), ("se", se),
                           ("lower", estimate - half_width), ("upper", estimate + half_width)):
        assert isclose(float(row[name]), expected, abs_tol=1e-12), (cohort, organ, name, expected, row[name])


def number(value):
    return f"{value:+.3f}".replace("-", "−") if round(value, 3) else "0.000"


def minimal_axes(ax, sides):
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(side in sides)
        ax.spines[side].set_color(MUTED)
        ax.spines[side].set_linewidth(0.65)
    ax.tick_params(length=3, width=0.65, labelsize=9.3)
    ax.set_axisbelow(True)


def forest_plot(stats, animals, outdir):
    organs = ("Lung", "Heart", "Liver")
    designs = (("MoTrPAC", MO, "o", MO, 0.16), ("REDs", REDS, "D", WHITE, -0.16))
    rows = {(row["cohort"], row["endpoint"]): row for row in stats
            if row["scaling"] == "TMM" and row["contrast"] == "equal_sex" and row["endpoint"] in organs}
    assert len(rows) == 6

    fig = plt.figure(figsize=(WIDTH, 2.72), facecolor=WHITE)
    ax = fig.add_axes((0.143, 0.207, 0.508, 0.551))
    labels = blended_transform_factory(fig.transFigure, ax.transData)
    ax.set_xlim(-0.80, 0.62)
    ax.set_ylim(-0.47, 2.47)
    ax.set_xticks([-0.75, -0.5, -0.25, 0, 0.25, 0.5], ["−0.75", "−0.50", "−0.25", "0", "0.25", "0.50"])
    ax.set_yticks([])
    ax.set_xlabel(r"Arm contrast in $\mathit{Fads1}$ RNA (TMM log$_2$ CPM)", labelpad=7, fontsize=10.1)
    minimal_axes(ax, {"bottom"})
    ax.axvspan(-0.80, 0.62, ymin=2 / 3, ymax=1, color="#f0f4f6", ec="none", zorder=0)
    ax.grid(axis="x", color=GRID, linewidth=0.55)
    ax.axvline(0, color=MUTED, linewidth=0.9, linestyle=(0, (3, 2)))

    handles = [Line2D([], [], marker=marker, color=color, markerfacecolor=fill,
                      label=f"{cohort} (n = {rows[(cohort, 'Lung')]['n']})", markersize=4.8,
                      linewidth=1.1, markeredgewidth=1.0)
               for cohort, color, marker, fill, _ in designs]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.011, 0.999),
               ncol=2, frameon=False, fontsize=10.0, handlelength=1.6, columnspacing=1.65)
    fig.text(0.024, 0.803, "Within-study arm contrasts by organ", fontsize=10.1, fontweight="bold")
    fig.text(0.678, 0.803, "Estimate [95% CI]", fontsize=9.7, fontweight="bold")

    source = []
    for endpoint, y in zip(organs, (2, 1, 0), strict=True):
        ax.text(0.024, y, endpoint, transform=labels, fontsize=10.1, va="center",
                fontweight="bold" if endpoint == "Lung" else "normal")
        for cohort, color, marker, fill, offset in designs:
            row = rows[(cohort, endpoint)]
            study_cell_check(row, animals)
            estimate, low, high = (float(row[key]) for key in ("estimate", "lower", "upper"))
            assert ax.get_xlim()[0] <= low <= estimate <= high <= ax.get_xlim()[1]
            ax.errorbar(estimate, y + offset, xerr=[[estimate - low], [high - estimate]],
                        fmt=marker, markersize=5.2, markerfacecolor=fill, markeredgewidth=1.05,
                        color=color, elinewidth=1.2, capsize=2.1, zorder=3)
            printed = f"{number(estimate)}  [{number(low)}, {number(high)}]"
            ax.text(0.678, y + offset, printed, transform=labels, ha="left", va="center",
                    fontsize=9.1, color=color)
            rat = cohort == "MoTrPAC"
            source.append({**row, "arm_contrast": "treadmill training minus sedentary handling" if rat
                           else "higher minus lower work requirement per food reward",
                           "model": "arm by sex" if rat else "arm by sex by collection phase",
                           "weights": "equal sex weights" if rat else "equal sex and within-sex phase weights",
                           "outcome_unit": "TMM-normalized log2 CPM", "interval": "pointwise HC3 residual t",
                           "plot_y": y + offset, "printed_estimate_ci": printed})
    prefix = outdir / "AJRCMB_Figure_1_Fads1"
    save_figure(fig, prefix)
    write_tsv(source_path(prefix), source)


def animal_plot(animals, outdir):
    assert len({(row["cohort"], row["pid"]) for row in animals}) == len(animals) == 44
    fig = plt.figure(figsize=(WIDTH, 3.27), facecolor=WHITE)
    grid = fig.add_gridspec(1, 3, left=0.133, right=0.981, bottom=0.259, top=0.812, wspace=0.41)
    ax_rat = fig.add_subplot(grid[0, 0])
    ax_z05 = fig.add_subplot(grid[0, 1])
    ax_z17 = fig.add_subplot(grid[0, 2], sharey=ax_z05)
    settings = ((ax_rat, "A", "MoTrPAC", "", ("Sedentary", "Training"), 5),
                (ax_z05, "B", "REDs", "ZT05", ("Lower work", "Higher work"), 3),
                (ax_z17, "C", "REDs", "ZT17", ("Lower work", "Higher work"), 3))
    styles = (("female", FEMALE, "o", FEMALE, -0.20), ("male", MALE, "^", WHITE, 0.20))
    points, means = [], []
    for ax, panel, cohort, phase, groups, n in settings:
        heading = f"{panel}   {cohort}" + (f" · {phase}" if phase else "")
        ax.set_title(heading, loc="left", fontsize=10.2, fontweight="bold", pad=7)
        for arm, group in enumerate(groups):
            for sex, color, marker, fill, offset in styles:
                cell = sorted([row for row in animals if row["cohort"] == cohort and row["zt"] == phase
                                and row["sex"] == sex and row["treated"] == str(arm)], key=lambda row: row["pid"])
                assert len(cell) == n
                y = [float(row["heart_log2cpm"]) - float(row["liver_log2cpm"]) for row in cell]
                center = arm + offset
                x = np.linspace(center - 0.068, center + 0.068, n)
                ax.scatter(x, y, marker=marker, s=20, facecolors=fill, edgecolors=color, linewidths=0.8, zorder=4)
                avg = mean(y)
                margin = t.ppf(0.975, n - 1) * sqrt(variance(y) / n)
                summary_x = center + (-0.126 if sex == "female" else 0.126)
                ax.errorbar(summary_x, avg, yerr=margin, fmt="_", color=color, markersize=6.8, capsize=2.0,
                            markeredgewidth=1.15, elinewidth=0.95, zorder=3)
                means.append({"panel": panel, "cohort": cohort, "phase": phase, "arm": cell[0]["arm"],
                              "display_group": group, "sex": sex, "n": n, "mean": avg, "se": sqrt(variance(y) / n),
                              "df": n - 1, "lower_95_t": avg - margin, "upper_95_t": avg + margin,
                              "plot_x": summary_x, "interval": "unadjusted within-cell Student t"})
                for row, plot_x, plot_y in zip(cell, x, y, strict=True):
                    points.append({"panel": panel, **row, "display_group": group,
                                   "heart_minus_liver_log2cpm": plot_y, "plot_x": plot_x})
        ax.set_xticks([0, 1], [group.replace(" work", "\nwork") for group in groups])
        ax.set_xlim(-0.43, 1.43)
        ax.tick_params(axis="x", length=0, pad=6)
        ax.yaxis.set_major_locator(MultipleLocator(0.5 if cohort == "MoTrPAC" else 1.0))
        ax.yaxis.set_major_formatter(StrMethodFormatter("{x:.1f}"))
        ax.grid(axis="y", linewidth=0.55, color=GRID)
        minimal_axes(ax, {"left", "bottom"})
        ax.tick_params(axis="x", length=0, labelsize=8.9)

    assert len(points) == 44 and len(means) == 12
    # Both REDs phases share their vertical scale. MoTrPAC displays its distinct normalized range.
    for cohort, ax in (("MoTrPAC", ax_rat), ("REDs", ax_z05)):
        limits = [float(point["heart_minus_liver_log2cpm"]) for point in points if point["cohort"] == cohort]
        limits.extend(bound for cell in means if cell["cohort"] == cohort
                      for bound in (cell["lower_95_t"], cell["upper_95_t"]))
        gap = (max(limits) - min(limits)) * 0.075
        ax.set_ylim(min(limits) - gap, max(limits) + gap)
    fig.supylabel(r"Heart − liver $\mathit{Fads1}$ RNA (TMM log$_2$ CPM)", x=0.022, fontsize=10)
    handles = [Line2D([], [], marker=marker, linestyle="none", color=color, markerfacecolor=fill,
                      markersize=5.0, label=sex.capitalize()) for sex, color, marker, fill, _ in styles]
    handles.append(ax_rat.errorbar([], [], yerr=[], fmt="_", color=MUTED, markersize=6.8, capsize=2.0,
                                   markeredgewidth=1.15, elinewidth=0.95, label="Mean and 95% CI"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.553, 0.020), ncol=3,
               frameon=False, fontsize=9.4, columnspacing=1.7, handletextpad=0.42)

    prefix = outdir / "AJRCMB_Figure_S1_Heart_Liver"
    save_figure(fig, prefix)
    write_tsv(source_path(prefix), points)
    write_tsv(source_path(prefix, "means"), means)


def benchmark_plot(rows, outdir):
    assert len(rows) == len({row["gene_id"] for row in rows}) == 218
    assert {(row["reds_model"], row["scaling"], row["comparison"], row["endpoint"]) for row in rows} == {
        ("reds_saturated", "TMM", "REDs_minus_MoTrPAC", "Heart_minus_liver"),
    }
    ranks = sorted(rows, key=lambda row: -abs(float(row["estimate"])))
    assert all(int(row["rank_abs"]) == rank for rank, row in enumerate(ranks, 1))
    candidates = {row["gene_symbol"]: row for row in rows if row["gene_symbol"] in {"Fads1", "Cyp4b1"}}
    assert {name: int(row["rank_abs"]) for name, row in candidates.items()} == {"Fads1": 30, "Cyp4b1": 141}
    assert candidates["Fads1"]["cholesterol_score_member"] == "FALSE"
    effects = [abs(float(row["estimate"])) for row in rows]
    rug = [abs(float(row["estimate"])) for row in rows if row["cholesterol_score_member"] == "TRUE"]
    assert len(rug) == 15
    edges = np.linspace(0, 1.8, 19)
    counts, _ = np.histogram(effects, bins=edges)
    assert sum(counts) == len(effects)

    fig, ax = plt.subplots(figsize=(WIDTH, 3.07), facecolor=WHITE)
    fig.subplots_adjust(left=0.106, right=0.979, bottom=0.235, top=0.816)
    ax.stairs(counts, edges, fill=True, color="#cbdbe5", ec="#4f6d81", linewidth=0.86)
    ax.set_ylim(-5, max(counts) * 1.05)
    ax.set_yticks(range(0, max(counts) + 5, 10))
    ax.axhline(0, color=MUTED, linewidth=0.65)
    ax.vlines(rug, -3.7, -0.82, color=INK, linewidth=0.9)
    ax.set_xlim(0, 1.8)
    ax.set_xticks(np.arange(0, 1.81, 0.3))
    ax.set_ylabel("Orthologs per bin", fontsize=10.0)
    ax.set_xlabel(r"Magnitude of the heart − liver discrepancy (TMM log$_2$ CPM)", fontsize=10.0, labelpad=7)
    minimal_axes(ax, {"left", "bottom"})
    ax.grid(axis="y", color=GRID, linewidth=0.55)
    handles = []
    for name, color, line in (("Fads1", MO, "-"), ("Cyp4b1", REDS, (0, (4, 2)))):
        row = candidates[name]
        x = abs(float(row["estimate"]))
        ax.vlines(x, 0, max(counts) * 1.025, color=color, linewidth=1.25, linestyles=line)
        handles.append(Line2D([], [], color=color, linestyle=line, linewidth=1.25,
                             label=rf"$\mathit{{{name}}}$ ({row['rank_abs']}/218)"))
    handles.append(Line2D([], [], marker="|", markersize=8.0, linestyle="none", color=INK,
                         label="Cholesterol members"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.093, 0.982), frameon=False,
               fontsize=9.3, ncol=3, handletextpad=0.45, columnspacing=1.55, handlelength=1.42)

    prefix = outdir / "AJRCMB_Figure_S2_Lipid_Benchmark"
    save_figure(fig, prefix)
    write_tsv(source_path(prefix), [{**row, "absolute_estimate_plotted": abs(float(row["estimate"]))} for row in ranks])
    write_tsv(source_path(prefix, "bins"), [{"bin_left": f"{edges[i]:.1f}", "bin_right": f"{edges[i+1]:.1f}",
                                            "right_edge_included": i == len(counts) - 1, "genes": int(count)}
                                           for i, count in enumerate(counts)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--animal-values", type=Path, required=True)
    parser.add_argument("--model-results", type=Path, required=True)
    parser.add_argument("--lipid-benchmark", type=Path, required=True, help="benchmark_reference_switch_ranks.tsv")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    animals = read_tsv(args.animal_values)
    forest_plot(read_tsv(args.model_results), animals, args.output_dir)
    animal_plot(animals, args.output_dir)
    benchmark_plot(read_tsv(args.lipid_benchmark), args.output_dir)


if __name__ == "__main__":
    main()
