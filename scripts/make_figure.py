#!/usr/bin/env python3
"""Draw the single-panel cross-omic estimate figure from the archived rows."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

parser = argparse.ArgumentParser()
parser.add_argument("effects", type=Path)
parser.add_argument("output_base", type=Path)
args = parser.parse_args()
with args.effects.open() as f:
    index = {(r["gene"], r["layer"]): r for r in csv.DictReader(f, delimiter="\t")}
pairs = [(g,l) for g in ("Cyp4b1","Fads1") for l in ("RNA20","protein20","protein24")]
records = [index[k] for k in pairs]
positions = [5.1, 4.1, 3.1, 1.7, .7, -.3]
layers = {"RNA20": "RNA (n = 20)", "protein20": "Matched protein (n = 20)", "protein24": "Full protein (n = 24)"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42})
fig, ax = plt.subplots(figsize=(7.05, 3.15))
fig.subplots_adjust(left=.40, right=.84, bottom=.22, top=.90)
ax.set(xlim=(-.45,.05), ylim=(-.83,5.63), xlabel="Trained minus sedentary coefficient (log₂ scale)")
ax.set_xticks([-.4,-.3,-.2,-.1,0])
ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
ax.set_yticks([])
for name in ("left","right","top"):
    ax.spines[name].set_visible(False)
ax.spines["bottom"].set_color("#536271")
ax.tick_params(axis="x",length=3, color="#536271")
ax.axvline(0, color="#83919b", linewidth=.9, linestyle=(0, (4, 3)), zorder=0)
label_transform = ax.get_yaxis_transform()
ax.text(-.845, 5.90, "Gene and assay", transform=label_transform, va="bottom", ha="left", weight="bold")
ax.text(1.08, 5.90, "Original q", transform=label_transform, va="bottom", ha="left", weight="bold")
ax.plot([-.845,1.27], [5.70,5.70], transform=label_transform, color="#9aa7b0", lw=.55, clip_on=False)
ax.plot([-.845,1.27], [2.40,2.40], transform=label_transform, color="#d3d9de", lw=.65, clip_on=False)
assay_labels = []
for pos, row in zip(positions, records):
    n = {"RNA20": 20, "protein20": 20, "protein24": 24}[row["layer"]]
    assert int(row["n"]) == n
    x, lo, hi, q = (float(row[k]) for k in ("estimate","CI95_low","CI95_high","q_original"))
    color = "#23567c" if row["layer"] == "RNA20" else "#242b30"
    mark = {"RNA20":"o","protein20":"s","protein24":"D"}[row["layer"]]
    ax.errorbar(x, pos, xerr=[[x-lo], [hi-x]], fmt=mark, markersize=5.0, color=color,
                elinewidth=1.1, capsize=2.6, capthick=1.0, zorder=2)
    if row["layer"] == "RNA20":
        ax.text(-.845, pos, row["gene"], transform=label_transform, va="center", ha="left",
                style="italic", weight="bold")
    label = ax.text(-.565, pos, layers[row["layer"]], transform=label_transform, va="center", ha="left")
    assay_labels.append((label, lo, pos))
    ax.text(1.105, pos, f"{q:.5f}", transform=label_transform, va="center", ha="left")
fig.canvas.draw()
for label, low, pos in assay_labels:
    assert ax.transData.transform((low, pos))[0] - label.get_window_extent().x1 > 9
fig.savefig(args.output_base.with_suffix(".pdf"), facecolor="white")
fig.savefig(args.output_base.with_suffix(".png"), facecolor="white", dpi=360)
