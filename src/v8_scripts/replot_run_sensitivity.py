import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import style

#!/usr/bin/env python3
"""Replot V8 sequencing-run sensitivity figures with run-specific terminology."""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "v8_tables"
FIG = ROOT / "figures"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 13,
    "axes.titlesize": 20,
    "axes.labelsize": 18,
    "xtick.labelsize": 13,
    "ytick.labelsize": 14,
    "legend.fontsize": 13,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

def forest(ax, rows, labels, xlim, xlabel, title, colors):
    y = np.arange(len(rows))[::-1]
    for yi, row, color in zip(y, rows, colors):
        ax.plot([row["ci_low"], row["ci_high"]], [yi, yi], color=color, lw=3)
        ax.scatter(row["rho"], yi, s=150, color=color, zorder=3)
    ax.axvline(0, color="#9aa0a6", lw=1.5)
    ax.set_yticks(y, labels)
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel)
    ax.set_title(title, pad=14)

con = pd.read_csv(TAB / "contrasts_by_sequencing_run.csv")
k = con[con.mark.eq("Kpy")].copy()
k["label"] = k["contrast"]
k = k.set_index("contrast").loc[["O1/P1", "O1/P2", "O2/P1", "O2/P2"]].reset_index()
colors = ["#27313D" if x else "#7A56A8" for x in k["within_run"]]



batch = pd.read_csv(ROOT / "tables" / "sequencing_batch_map.csv")
batch["mark_order"] = batch["Mark"].map({"Kpy": 0, "Kla": 1, "Kac": 2})
batch["cond_order"] = batch["Condition"].map({"Oxamate": 0, "PBS": 1})
batch = batch.sort_values(["mark_order", "cond_order", "Replicate"])
flowcells = list(dict.fromkeys(batch["Flowcell:lane"]))
palette = ["#0072B2", "#7A56A8", "#217383", "#995705", "#415569"]
color_map = dict(zip(flowcells, palette))

fig, ax = plt.subplots(1, 2, figsize=(16.5, 6.2), gridspec_kw={"width_ratios": [1.15, 1], "wspace": 0.42})
for yi, mark in enumerate(["Kpy", "Kla", "Kac"]):
    sub = batch[batch["Mark"].eq(mark)]
    for xi, (_, row) in enumerate(sub.reset_index(drop=True).iterrows()):
        ax[0].add_patch(plt.Rectangle((xi - 0.42, yi - 0.34), 0.84, 0.68,
                                      color=color_map[row["Flowcell:lane"]]))
        ax[0].text(xi, yi, row["Flowcell:lane"].split(":")[0], ha="center", va="center",
                   color="white", fontsize=13)
ax[0].set_xlim(-0.65, 3.65)
ax[0].set_ylim(2.55, -0.55)
ax[0].set_yticks(range(3), ["Kpy", "Kla", "Kac"])
ax[0].set_xticks(range(4), ["Oxamate\nrep 1", "Oxamate\nrep 2", "PBS\nrep 1", "PBS\nrep 2"])
ax[0].set_title("Sequencing run of each GSE315216 library", pad=14)
ax[0].tick_params(axis="both", length=0)
for spine in ax[0].spines.values(): spine.set_visible(False)
for fc in flowcells:
    row = batch[batch["Flowcell:lane"].eq(fc)].iloc[0]
    ax[0].plot([], [], marker="s", ls="", color=color_map[fc], ms=12,
               label=f"{row['Instrument']} / run {row['Run ID']} / {fc}")
ax[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), frameon=False, ncol=1,
             handletextpad=0.5, columnspacing=1.0)

sub = k.copy()
y = np.arange(len(sub))[::-1]
for yi, row, col in zip(y, sub.to_dict("records"), colors):
    ax[1].plot([row["ci_low"], row["ci_high"]], [yi, yi], color=col, lw=3)
    ax[1].scatter(row["rho"], yi, s=150, color=col, zorder=3)
ax[1].axvline(0, color="#9aa0a6", lw=1.5)
ax[1].set_yticks(y, sub["label"])
ax[1].set_xlim(-0.085, 0.05)
ax[1].set_xlabel("Kpy–RNA partial rank correlation")
ax[1].set_title("Kpy contrast by sequencing-run match", pad=14)
ax[1].plot([], [], color="#27313D", lw=3, marker="o", label="PBS baseline in same sequencing run")
ax[1].plot([], [], color="#7A56A8", lw=3, marker="o", label="PBS baseline in another sequencing run")
ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), frameon=False)

fig.savefig(FIG / "Supplementary_Figure_S13.png", dpi=300, bbox_inches="tight")

