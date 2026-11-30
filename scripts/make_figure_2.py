#!/usr/bin/env python3
"""Plot the four within-cohort candidate RNA contrasts for Figure 2."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter


def signed(value):
    return f"{value:+.3f}".replace("-", "−")


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("source", type=Path)
parser.add_argument("output_base", type=Path)
args = parser.parse_args()

with args.source.open(encoding="utf-8", newline="") as source:
    rows = list(csv.DictReader(source, delimiter="\t"))
records = {(row["outcome"], row["cohort"]): row for row in rows}
genes = ("Cyp4b1", "Fads1")
cohorts = {
    "rat": ("Rat treadmill", "#215575", "o"),
    "mouse": ("Mouse wheel", "#a34321", "D"),
}
positions = (3.65, 2.85, 1.50, 0.70)
keys = [(gene, cohort) for gene in genes for cohort in cohorts]
if len(rows) != len(keys) or set(records) != set(keys):
    raise ValueError("Figure 2 requires one row for each of the four gene/cohort combinations.")

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.7, "pdf.fonttype": 42})
fig, ax = plt.subplots(figsize=(10, 3.71))
fig.subplots_adjust(left=0.283, right=0.775, bottom=0.185, top=0.952)
ax.set(xlim=(-0.4, 0.3), ylim=(-0.04, 4.60),
       xlabel="Exposure minus control (TMM log₂ CPM)")
ax.xaxis.labelpad = 8
ax.set_xticks([-0.4, -0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3])
ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.1f}".replace("-", "−")))
ax.set_yticks([])
for side in ("left", "right", "top"):
    ax.spines[side].set_visible(False)
ax.tick_params(axis="x", length=3.3)
ax.grid(axis="x", color="#e0e5eb", linewidth=0.65)
ax.axvline(0, color="#76808c", linewidth=1.2, linestyle="--", zorder=2)

label_transform = ax.get_yaxis_transform()
label_columns = (-0.54, -0.24, 1.06)
ax.text(label_columns[0], 4.36, "Gene and cohort", transform=label_transform,
        va="center", fontweight="bold")
ax.text(label_columns[2], 4.36, "Estimate (95% CI)", transform=label_transform,
        va="center", fontweight="bold")
ax.plot([label_columns[0], 1.44], [2.17, 2.17], transform=label_transform,
        color="#e0e5eb", lw=0.8, clip_on=False)

for (gene, cohort), y in zip(keys, positions):
    row = records[(gene, cohort)]
    estimate, low, high = (float(row[field]) for field in ("estimate", "low95", "high95"))
    label, color, marker = cohorts[cohort]
    ax.errorbar(estimate, y, xerr=[[estimate - low], [high - estimate]], fmt=marker,
                color=color, markersize=5.4, elinewidth=1.4, capsize=3.4, capthick=1.2,
                zorder=3)
    if cohort == "rat":
        ax.text(label_columns[0], y, gene, transform=label_transform, va="center",
                fontweight="bold", fontstyle="italic")
    ax.text(label_columns[1], y, label, transform=label_transform, va="center", color=color)
    ax.text(label_columns[2], y, f"{signed(estimate)}  ({signed(low)}, {signed(high)})",
            transform=label_transform, va="center")

fig.savefig(args.output_base.with_suffix(".pdf"), facecolor="white",
            metadata={"CreationDate": None, "ModDate": None})
fig.savefig(args.output_base.with_suffix(".png"), facecolor="white", dpi=360)
plt.close(fig)
