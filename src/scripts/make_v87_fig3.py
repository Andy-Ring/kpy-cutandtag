import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import style

#!/usr/bin/env python3
"""V8.7 Figure 3: adds the fixed-baseline comparison and confines the null reference.

Two changes on V8.5/V8.6:
  1. a new group, "Kpy response library only", holding the Kla and Kac responses and
     baselines at their pooled values and the Kpy baseline covariate fixed within each
     pair, so that comparing the two rows of one baseline isolates the response library;
  2. the dotted technical-null reference line is drawn across the primary row only,
     since the simulations were never applied to the other rows.

Reads tables/ only; no model is refit. Writes figures/Figure_3.png and
tables/robustness_forest_values_v87.csv.
"""
import argparse, os, pathlib, sys
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image

_ap = argparse.ArgumentParser(description=__doc__)
_ap.add_argument("--outdir", default=None,
                 help="write the figure and its value table here instead of figures/ and tables/, "
                      "and compare the plotted values against the released table. Use this for a "
                      "replay: it leaves the released files untouched.")
_args = _ap.parse_args()

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = pathlib.Path(_args.outdir) if _args.outdir else None
if OUT:
    OUT.mkdir(parents=True, exist_ok=True)
STYLE = pathlib.Path(os.environ.get("KPY_PIPELINE", ROOT.parent / "pipe")) / "scripts"
sys.path.insert(0, str(STYLE)); from figstyle import *   # noqa
T = ROOT / "tables"

SUM = pd.read_csv(T / "null_simulation_recalibrated_summary.csv")
V85 = pd.read_csv(T / "robustness_forest_values_v85.csv")
FB = pd.read_csv(T / "fixed_baseline_comparison.csv")

GRP = "Kpy response library only"
fixed = []
for r in FB.itertuples(index=False):
    kb = r.kpy_baseline_covariate
    fixed.append(dict(group=GRP, label=f"PBS1 response | {kb} base",
                      rho=r.rho_PBS1_response, lo=r.PBS1_ci_low, hi=r.PBS1_ci_high, n=int(r.n)))
    fixed.append(dict(group=GRP, label=f"PBS2 response | {kb} base",
                      rho=r.rho_PBS2_response, lo=r.PBS2_ci_low, hi=r.PBS2_ci_high, n=int(r.n)))

V85 = V85[V85.group != GRP]
V85["group"] = V85.group.replace({"Control library": "Control library, all inputs"})
parts = []
for g_, d in V85.groupby("group", sort=False):
    parts.append(d)
    if g_ == "Control library, all inputs":
        parts.append(pd.DataFrame(fixed))
V2 = pd.concat(parts, ignore_index=True)
V2.to_csv((OUT if OUT else T) / "robustness_forest_values_v87.csv", index=False)

Fz = SUM[SUM.model == "fully_adjusted"]; full_lo, full_hi = Fz["q0.5"].min(), Fz["q99.5"].max()
bsh = SUM[(SUM.model == "basic") & (SUM.scenario == "chromosome circular shift")].iloc[0]
basic_lo, basic_hi = bsh["q2.5"], bsh["q97.5"]

apply_figure_style(sizes=(8, 7, 7))
# Methods: Figure_3.png
# 1. Kpy response = mean index-matched oxamate/PBS log2(CPM+1) ratio; outcome = oxamate RNA log fold
#    change; partial rank correlations (basic: other marks, three chromatin baselines, baseline RNA;
#    fully adjusted adds gene attributes, stress annotations, promoter sequence and accessibility).
# 2. Sensitivity rows change scaling or pseudocount, replace the accessibility covariates, use MANE
#    Select records or single-record genes, add the three marks' library-index differences, build the
#    response on a single PBS library under either baseline rule, or add other RNA responses as
#    covariates; each row uses its own gene set (n at right).
# 3. "Control library, all inputs" rows come from tables/pbs_library_coprimary.csv
#    (scripts/make_v83.py): there the baseline covariates of all three marks move with the PBS library.
# 4. "Kpy response library only" rows come from tables/fixed_baseline_comparison.csv
#    (scripts/fixed_baseline_comparison.py): Kla and Kac responses and baselines held at pooled values,
#    Kpy baseline covariate held fixed at the library named in the row, only the Kpy response varied.
# 5. Points and bars: estimate and pointwise 95% interval from 2,000 resamples of 5 Mb genomic blocks,
#    conditional on the observed libraries and on the deposited RNA response vector.
# 6. Dark band (primary row): union of central 99% ranges of the fully adjusted estimate across 16
#    calibrated-generator and 2 residual-resampling technical nulls; dotted segment: its lower bound,
#    drawn across the primary row only.
# 7. Light band (basic row): central 95% range of the basic-model estimate under the residual shift null.
rows = []; heads = []; y = 0
for g_, d in V2.groupby("group", sort=False):
    heads.append((y, g_)); y += 1
    for _, it in d.iterrows():
        rows.append((y, it)); y += 1
    y += 0.3

fig, ax = plt.subplots(figsize=(6.3, 0.205 * y + 0.9))
yprim = next(yy for yy, it in rows if it.label.startswith("Fully"))
for yy, it in rows:
    isbasic = it.label.startswith("Basic"); isprim = it.label.startswith("Fully")
    isctrl = it.group.startswith("Control library") or it.group == GRP
    if isbasic:
        ax.fill_betweenx([yy - 0.42, yy + 0.42], basic_lo, basic_hi, color="#E4EDF3", lw=0, zorder=0)
    if isprim:
        ax.fill_betweenx([yy - 0.42, yy + 0.42], full_lo, full_hi, color="#BDCEDC", lw=0, zorder=0)
    col = "#9A9A9A" if isbasic else ("#0072B2" if isprim else ("#B5485D" if isctrl else "#27313D"))
    ax.errorbar(it.rho, yy, xerr=[[it.rho - it.lo], [it.hi - it.rho]], fmt="D" if isprim else "o",
                color=col, ms=5 if isprim else 4, capsize=2, lw=1, zorder=3)
    ax.text(0.031, yy, f"{it.rho:.3f}", va="center", fontsize=7)
    ax.text(0.058, yy, f"{int(it.n):,}", va="center", fontsize=7, color="#536779")
# null reference: primary row only
ax.plot([full_lo, full_lo], [yprim - 0.42, yprim + 0.42], color="#536779", lw=1.0, ls=":", zorder=4)
for yy, g_ in heads:
    ax.text(-0.183, yy, g_, va="center", fontsize=8, fontweight="bold")
ax.text(0.031, -0.75, "ρ", fontsize=7, fontweight="bold")
ax.text(0.058, -0.75, "genes", fontsize=7, fontweight="bold")
ax.set_yticks([yy for yy, _ in rows]); ax.set_yticklabels([it.label for _, it in rows])
ax.axvline(0, color="#536779", lw=0.6)
ax.set_ylim(y - 0.2, -0.9); ax.set_xlim(-0.185, 0.08)
ax.set_xticks([-0.15, -0.10, -0.05, 0.0])
ax.set_xlabel("Kpy partial rank correlation with oxamate RNA")
ax.set_title("Control library and baseline act together on the estimate")
ax.legend(handles=[Patch(color="#E4EDF3", label="basic-model null, 95%"),
                   Patch(color="#BDCEDC", label="technical nulls, 99% (primary model)"),
                   Line2D([], [], color="#536779", ls=":", label="its lower bound (primary row only)"),
                   Line2D([], [], color="#B5485D", marker="o", ls="", ms=4,
                          label="control-library and baseline sensitivity")],
          loc="upper center", bbox_to_anchor=(0.45, -0.055), ncol=2, fontsize=7, frameon=False,
          handlelength=1.5, columnspacing=1.0)

fn = (OUT if OUT else ROOT / "figures") / "Figure_3.png"
fig.savefig(fn)
found = render_check(fig, final_width_in=6.3, min_pt=6.5)
f = {k: v for k, v in found.items() if v}
dpi = round(Image.open(fn).info.get("dpi", (0,))[0], 1) or 400
im = Image.open(fn)
print("Figure_3.png:", round(im.size[0] / dpi, 2), "x", round(im.size[1] / dpi, 2), "in;",
      f or "nothing found")
print("rows:", len(rows), "| groups:", len(heads))
if OUT:
    # A replay compares the plotted DATA, not the PNG bytes: a different Matplotlib build
    # renders the same numbers into a slightly different image.
    rel = T / "robustness_forest_values_v87.csv"
    if rel.is_file():
        a = pd.read_csv(rel).sort_values(["group", "label"]).reset_index(drop=True)
        b = V2.sort_values(["group", "label"]).reset_index(drop=True)
        if list(a.label) != list(b.label):
            print("REPLAY: row labels differ from the released table")
        else:
            worst = max(abs(a[c] - b[c]).max() for c in ["rho", "lo", "hi"])
            print(f"REPLAY: {len(b)} plotted rows; max absolute difference from the released "
                  f"values {worst:.2e}", "(agrees)" if worst < 1e-9 else "(DIFFERS)")
    else:
        print("REPLAY: released value table not found; nothing to compare")
print(V2[V2.group.isin(["Control library, all inputs", GRP])][["group", "label", "rho"]]
      .to_string(index=False))

# panel crops for visual check
