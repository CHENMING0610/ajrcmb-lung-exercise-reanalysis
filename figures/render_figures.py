"""Render AJRCMB letter and supplement figure assets from archived values."""

from csv import DictReader
from math import isclose
from pathlib import Path
from statistics import mean

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

FIGURE_DIR = Path(__file__).resolve().parent
DATA_DIR = FIGURE_DIR / "data"

INK = "#20292E"
NEUTRAL = "#647583"
TRAINED = "#00756E"
RAT = "#176581"
MOUSE = "#A3481B"
PALE = "#DDE4E8"
ZERO = "#6D7C86"
GENE_FADS1 = r"$\it{Fads1}$"
GENE_CYP4B1 = r"$\it{Cyp4b1}$"
TISSUES = ("Lung", "Heart", "Paired lung − heart")

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.linewidth": 0.75,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.facecolor": "white",
    "svg.fonttype": "none",
})


def read_table(filename):
    with (DATA_DIR / filename).open(newline="", encoding="utf-8") as file:
        return list(DictReader(file, delimiter="\t"))


def numeric(row, fields):
    return tuple(float(row[name]) for name in fields)


def finish(fig, name, vector=False):
    fig.savefig(FIGURE_DIR / f"{name}.png", dpi=600)
    if vector:
        fig.savefig(FIGURE_DIR / f"{name}.pdf")
    plt.close(fig)


def interval(ax, y, values, *, color=NEUTRAL, marker="o", filled=True):
    est, lo, hi = values
    if not lo <= est <= hi:
        raise ValueError(f"Invalid point and limits: {values}")
    ax.errorbar(
        est, y, xerr=[[est - lo], [hi - est]], linestyle="none",
        marker=marker, ms=6.0, mfc=color if filled else "white",
        mec=color, mew=1.05, ecolor=color, elinewidth=1.25,
        capsize=2.6, zorder=3,
    )


def forest_axes(ax, xlim, ylim, xlabel, step):
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.set(yticks=[], xlim=xlim, ylim=ylim, xlabel=xlabel)
    ax.xaxis.set_major_locator(MultipleLocator(step))
    ax.tick_params(axis="x", width=0.75, length=3)
    ax.axvline(0, color=ZERO, linestyle=(0, (3, 2)), linewidth=0.9, zorder=1)


def left_labels(ax, labels, ys, *, x=-0.045):
    for label, y in zip(labels, ys, strict=True):
        ax.text(
            x, y, label, ha="right", va="center",
            transform=ax.get_yaxis_transform(), clip_on=False,
            weight="bold" if label == TISSUES[-1] else "normal",
        )


def signed(value, places):
    return f"{value:+.{places}f}".replace("-", "−")


def printed_interval(values, places):
    est, lo, hi = (signed(value, places) for value in values)
    return f"{est} ({lo}, {hi})"


def show_estimates(ax, values, ys, places, header_y=None):
    transform = ax.get_yaxis_transform()
    if header_y is not None:
        ax.text(1.06, header_y, "Estimate (95% interval)", weight="bold",
                ha="left", va="center", transform=transform, clip_on=False)
    for value, y in zip(values, ys, strict=True):
        ax.text(1.06, y, printed_interval(value, places),
                ha="left", va="center", transform=transform, clip_on=False)


def main_figure(rna_values):
    fig = plt.figure(figsize=(6.6, 2.3))
    ax = fig.add_axes((0.247, 0.24, 0.42, 0.66))
    ys = (2, 1, 0)
    forest_axes(ax, (-0.565, 0.335), (-0.57, 2.7),
                "Trained minus sedentary (TMM log₂ CPM)", 0.2)
    left_labels(ax, TISSUES, ys)
    for y, values in zip(ys, rna_values, strict=True):
        interval(ax, y, values, color=TRAINED if y == 0 else NEUTRAL,
                 marker="D" if y == 0 else "o")
    show_estimates(ax, rna_values, ys, 3, 2.54)
    finish(fig, "Figure_1", vector=True)


def wheel_comparison():
    source = {(row["outcome"], row["cohort"]): row
              for row in read_table("figure_s1_source.tsv")}
    fig = plt.figure(figsize=(7.3, 3.3))
    ax = fig.add_axes((0.412, 0.18, 0.32, 0.74))
    forest_axes(ax, (-0.40, 0.31), (-0.7, 4.25),
                "Group difference (TMM log₂ CPM)", 0.2)
    keys = (("Cyp4b1", "rat"), ("Cyp4b1", "mouse"),
            ("Fads1", "rat"), ("Fads1", "mouse"))
    ys = (3.55, 2.48, 1.30, 0.23)
    labels = ("Rat treadmill vs sedentary",
              "Mouse wheel + individual housing\nvs group-housed sedentary") * 2
    left_labels(ax, labels, ys)
    ax.text(-1.25, ys[0], GENE_CYP4B1, ha="left", va="center",
            transform=ax.get_yaxis_transform())
    ax.text(-1.25, ys[2], GENE_FADS1, ha="left", va="center",
            transform=ax.get_yaxis_transform())
    ax.axhline(1.89, color=PALE, linewidth=0.7, zorder=0)
    values = [numeric(source[key], ("estimate", "low95", "high95"))
              for key in keys]
    for (_, cohort), y, value in zip(keys, ys, values, strict=True):
        interval(ax, y, value, color=RAT if cohort == "rat" else MOUSE,
                 marker="o" if cohort == "rat" else "D")
    show_estimates(ax, values, ys, 3, 4.12)
    finish(fig, "Figure_S1")


def matched_lipids(rna_values):
    source = {row["contrast"]: row for row in read_table("paired_lipid_contrasts.tsv")}
    lipid_values = [numeric(source[contrast], ("delta_log2", "ci_lo_log2", "ci_hi_log2"))
                    for contrast in ("lung", "heart", "lung_minus_heart")]
    fig = plt.figure(figsize=(7.3, 2.65))
    ax_rna = fig.add_axes((0.24, 0.23, 0.32, 0.63))
    ax_lipid = fig.add_axes((0.611, 0.23, 0.32, 0.63))
    ys = (2, 1, 0)
    for ax, panel, label, values in (
        (ax_rna, "A", "Trained minus sedentary\n(TMM log₂ CPM)", rna_values),
        (ax_lipid, "B", "Trained minus sedentary\n(log₂ peak-area ratio)", lipid_values),
    ):
        forest_axes(ax, (-1.18, 0.68), (-0.58, 2.58), label, 0.5)
        ax.text(-0.09, 1.06, panel, transform=ax.transAxes,
                weight="bold", ha="left", va="center", fontsize=11)
        for y, value in zip(ys, values, strict=True):
            interval(ax, y, value, color=TRAINED if y == 0 else NEUTRAL,
                     marker="D" if y == 0 else "o")
    left_labels(ax_rna, TISSUES, ys)
    finish(fig, "Figure_S2")


def timing_context():
    phase = {row["cohort"]: row for row in read_table("Fads1_direct_phase_contrasts.tsv")
             if row["contrast"] == "ZT16_minus_ZT4" and row["role"] == "primary"}
    tissue = {row["cohort"]: row for row in read_table("Fads1_lung_heart_comparison.tsv")
              if row["scope"] != "male and two sampling ZT equal-weight"}
    fig = plt.figure(figsize=(7.3, 4.5))
    ax_phase = fig.add_axes((0.386, 0.588, 0.345, 0.291))
    ax_tissue = fig.add_axes((0.386, 0.14, 0.345, 0.291))
    ys = (2, 1, 0)

    forest_axes(ax_phase, (-0.70, 0.70), (-0.53, 2.58),
                "ZT16 minus ZT4 (log₂ expression contrast)", 0.2)
    forest_axes(ax_tissue, (-0.70, 0.70), (-0.53, 2.58),
                "Lung minus heart (log₂ expression contrast)", 0.2)
    for ax, panel in ((ax_phase, "A"), (ax_tissue, "B")):
        ax.text(-0.98, 2.78, panel, transform=ax.get_yaxis_transform(),
                weight="bold", va="center", ha="left", fontsize=11)
    left_labels(ax_phase, ("Dark-window feeding (mouse)",
                          "Light-window feeding (mouse)",
                          "Wheel + individual housing\nvs group-housed sedentary\n(male mouse)"), ys)
    left_labels(ax_tissue, ("Treadmill vs sedentary (rat)",
                           "Dark-window feeding (mouse)",
                           "Wheel + individual housing\nvs group-housed sedentary\n(mouse, both sexes)"), ys)

    phase_order = ("GSE190389", "GSE159135", "GSE344069")
    tissue_order = ("GSE242354", "GSE190389", "GSE344069")
    phase_values = [numeric(phase[name], ("beta", "lower", "upper")) for name in phase_order]
    tissue_values = [numeric(tissue[name], ("lung_minus_heart", "lower", "upper"))
                     for name in tissue_order]
    for y, values, color in zip(ys, phase_values, (RAT, RAT, MOUSE), strict=True):
        interval(ax_phase, y, values, color=color)
    for y, values, color in zip(ys, tissue_values, (MOUSE, RAT, MOUSE), strict=True):
        interval(ax_tissue, y, values, color=color, marker="D", filled=y == 2)
    show_estimates(ax_phase, phase_values, ys, 2, 2.79)
    show_estimates(ax_tissue, tissue_values, ys, 2)
    finish(fig, "Figure_S3")


def animal_points(paired_estimate):
    samples = read_table("paired_sample_values.tsv")
    pids = {sample["pid"] for sample in samples}
    if len(samples) != 20 or len(pids) != 20:
        raise ValueError("Expected 20 distinct rats with paired expression values.")
    group_order = (("female", "control"), ("female", "8w"),
                   ("male", "control"), ("male", "8w"))
    animals_by_group = {group: [] for group in group_order}
    for sample in samples:
        lung, heart, paired = numeric(
            sample, ("Fads1_lung_log2_cpm", "Fads1_heart_log2_cpm", "Fads1_lung_minus_heart"))
        if not isclose(paired, lung - heart, abs_tol=1e-12):
            raise ValueError(f"Paired contrast mismatch for animal {sample['pid']}")
        animals_by_group[sample["sex"], sample["training"]].append(paired)

    grouped = [sorted(animals_by_group[group]) for group in group_order]
    if any(len(group) != 5 for group in grouped):
        raise ValueError("Expected five rats per sex-by-training stratum.")
    means = [mean(group) for group in grouped]
    equal_sex_contrast = ((means[1] - means[0]) + (means[3] - means[2])) / 2
    if not isclose(equal_sex_contrast, paired_estimate, abs_tol=1e-12):
        raise ValueError("Animal-level values do not reproduce the Figure 1 paired estimate.")

    fig = plt.figure(figsize=(6.4, 3.38))
    ax = fig.add_axes((0.149, 0.237, 0.808, 0.706))
    ax.spines[["top", "right"]].set_visible(False)
    labels = ("Female\nSedentary", "Female\nTrained", "Male\nSedentary", "Male\nTrained")
    ax.set_xticks(range(4), labels)
    ax.set(xlim=(-0.46, 3.46), ylabel=f"Within-rat lung − heart\n{GENE_FADS1} RNA (TMM log₂ CPM)")
    ax.yaxis.set_major_locator(MultipleLocator(0.25))
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=PALE, linewidth=0.65)
    ax.axvline(1.5, color=PALE, linewidth=0.8)
    offsets = (-0.13, 0.07, 0.14, -0.07, 0.0)
    for x, (values, point_mean) in enumerate(zip(grouped, means, strict=True)):
        trained = x in (1, 3)
        color = TRAINED if trained else NEUTRAL
        ax.scatter([x + delta for delta in offsets], values, s=32,
                   marker="s" if trained else "o", linewidths=1.08,
                   facecolor=color if trained else "white", edgecolor=color, zorder=3)
        ax.hlines(point_mean, x - 0.21, x + 0.21, color=INK, linewidth=1.55, zorder=2)
    finish(fig, "Figure_S4")


def main():
    source = {
        row["analysis"]: row
        for row in read_table("raw_TMM_paired_rna_tissue_training_contrasts.tsv")
        if row["gene"] == "Fads1" and row["contrast"] == "equal_sex"
    }
    rna_values = [numeric(source[analysis], ("estimate", "lower_95", "upper_95"))
                  for analysis in ("lung", "heart", "paired_diff")]
    main_figure(rna_values)
    wheel_comparison()
    matched_lipids(rna_values)
    timing_context()
    animal_points(rna_values[-1][0])


if __name__ == "__main__":
    main()
