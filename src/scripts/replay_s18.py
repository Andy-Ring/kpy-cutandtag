#!/usr/bin/env python3
"""Recompute Supplementary Table S18 without touching any document.

scripts/make_v83.py computes these numbers but then rewrites the manuscript and
supplement in place, and it assumes Supplementary Table S18 is the last table in
the supplement Word file. Since V8.7 added Supplementary Table S19, that assumption
is false and the document stage fails after the numbers are already correct. Use
this script for a replay: it writes tables only, to a directory of your choosing,
and never opens the manuscript or supplement.

Usage:
    export KPY_PIPELINE=/path/to/extracted/pipeline
    python3 scripts/replay_s18.py --outdir replay_out

Writes <outdir>/pbs_library_coprimary.csv. Compare against the released
v8_tables/pbs_library_coprimary.csv, which is what the supplement reports.
"""
import argparse, os, pathlib
import numpy as np, pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default="replay_out",
                help="directory for the recomputed table (created if absent)")
ap.add_argument("--compare", default=str(ROOT / "tables" / "pbs_library_coprimary.csv"),
                help="released table to compare against; pass '' to skip")
args = ap.parse_args()

PIPE = pathlib.Path(os.environ.get("KPY_PIPELINE", ROOT.parent / "pipe")).resolve()
g = {"INPUTS": PIPE / "inputs", "__name__": "kpy_core"}
exec(open(PIPE / "scripts" / "kpy_core.py").read(), g)
q, cnt, eff, extra, rankdata = g["q"], g["cnt"], g["eff"], g["extra"], g["rankdata"]

SCAL, PC, SEED, NBOOT = "CPM", 1, 912, 2000
KEYS = ["Oxamate_rep1", "Oxamate_rep2", "PBS_rep1", "PBS_rep2"]


def build(resp, basel):
    d = q.drop(columns=[c for c in q if c.startswith(("Kpybase", "Klabase", "Kacbase"))]).copy()
    bcols = []
    for m in ["Kpy", "Kla", "Kac"]:
        lv = {k: np.log2(cnt[f"{m}_{k}"].values / eff[(SCAL, m)][f"{m}_{k}"] * 1e6 + PC) for k in KEYS}
        O1, O2, P1, P2 = (lv[k] for k in KEYS)
        if   resp == "mean":   K = (O1 + O2 - P1 - P2) / 2; B = [(P1 + P2) / 2] if basel == "shared" else [P1, P2]
        elif resp == "O1/P1":  K = O1 - P1; B = [P1] if basel == "shared" else [P2]
        elif resp == "O1/P2":  K = O1 - P2; B = [P2] if basel == "shared" else [P1]
        elif resp == "O2/P1":  K = O2 - P1; B = [P1] if basel == "shared" else [P2]
        elif resp == "O2/P2":  K = O2 - P2; B = [P2] if basel == "shared" else [P1]
        elif resp == "P1only": K = (O1 + O2) / 2 - P1; B = [P1] if basel == "shared" else [P2]
        elif resp == "P2only": K = (O1 + O2) / 2 - P2; B = [P2] if basel == "shared" else [P1]
        d[m] = K
        for i, v in enumerate(B):
            d[f"{m}base_s{i}"] = v; bcols.append(f"{m}base_s{i}")
    return d, bcols


def fit_draws(d, x, y, c):
    A = rankdata(d[[x, y] + c].to_numpy(), axis=0); X = np.c_[np.ones(len(d)), A[:, 2:]]
    v = A[:, :2] - X @ np.linalg.lstsq(X, A[:, :2], rcond=None)[0]; xx_, yy_ = v.T
    M = np.c_[np.ones(len(d)), xx_, yy_, xx_ * xx_, yy_ * yy_, xx_ * yy_]
    S = np.stack([M[i].sum(axis=0)
                  for i in d.groupby([d.seqnames, d.start // 5_000_000], sort=False).indices.values()])
    B = len(S); w = np.random.default_rng(SEED).multinomial(B, np.ones(B) / B, size=NBOOT)
    n_, x1, y1, xx, yy, xy = (w @ S).T
    return (np.corrcoef(v.T)[0, 1],
            (xy - x1 * y1 / n_) / np.sqrt((xx - x1 * x1 / n_) * (yy - y1 * y1 / n_)))


LAB = {"mean": "two-library mean", "P1only": "PBS1-only response", "P2only": "PBS2-only response"}

# Sequencing runs represented in each response, derived from the archived read headers
# (tables/sequencing_batch_map.csv, Supplementary Table S14) rather than asserted. For Kpy the
# two oxamate libraries AND PBS1 share one run; only PBS2 sits in a second run, so a PBS1-only
# response is entirely within one run even when PBS2 supplies an adjustment covariate.
_bm = pd.read_csv(ROOT / "tables" / "sequencing_batch_map.csv")
_kpy = _bm[_bm.Mark == "Kpy"]
RUN_OF = {("O" if c == "Oxamate" else "P") + str(rep): fl
          for c, rep, fl in zip(_kpy["Condition"], _kpy["Replicate"], _kpy["Flowcell:lane"])}
assert set(RUN_OF) == {"O1", "O2", "P1", "P2"}, f"unexpected Kpy libraries: {sorted(RUN_OF)}"

USES = {"mean": ["O1", "O2", "P1", "P2"], "O1/P1": ["O1", "P1"], "O1/P2": ["O1", "P2"],
        "O2/P1": ["O2", "P1"], "O2/P2": ["O2", "P2"],
        "P1only": ["O1", "O2", "P1"], "P2only": ["O1", "O2", "P2"]}


def run_label(resp):
    libs = USES[resp]
    runs = {RUN_OF[l] for l in libs}
    if len(runs) == 1:
        return "within one run"
    if len({l for l in libs if l.startswith("P")}) == 1:
        return "across two runs"
    return "both runs represented"


RUN = {k: run_label(k) for k in USES}
print("run labels derived from the batch map:", RUN)

pts, dws = {}, {}
for resp in ["mean", "O1/P1", "O1/P2", "O2/P1", "O2/P2", "P1only", "P2only"]:
    for basel in ["shared", "separate"]:
        d, bc = build(resp, basel)
        pts[(resp, basel)], dws[(resp, basel)] = fit_draws(d, "Kpy", "ox", ["Kla", "Kac"] + bc + ["oxbase"] + extra)
assert abs(pts[("mean", "shared")] + 0.073827) < 2e-6, "reference setting does not reproduce the lock"
print(f"lock check: {pts[('mean','shared')]:.6f}  n={len(q)}")

rows = []
for (resp, basel), p in pts.items():
    rows.append(dict(response=LAB.get(resp, f"contrast {resp}"), baseline=basel,
                     baseline_definition=("PBS library in the response" if basel == "shared"
                                          else "the other PBS library"),
                     sequencing_run=RUN[resp], scaling=SCAL, pseudocount=PC,
                     n=len(q), rho=p,
                     ci_low=np.quantile(dws[(resp, basel)], .025),
                     ci_high=np.quantile(dws[(resp, basel)], .975)))

sw = np.mean([dws[(c, "shared")] for c in ["O1/P1", "O2/P1"]], axis=0)
sx = np.mean([dws[(c, "shared")] for c in ["O1/P2", "O2/P2"]], axis=0)
pw = np.mean([dws[(c, "separate")] for c in ["O1/P1", "O2/P1"]], axis=0)
px = np.mean([dws[(c, "separate")] for c in ["O1/P2", "O2/P2"]], axis=0)
pd_ = dws[("P1only", "separate")] - dws[("P2only", "separate")]
for name, bdef, est, dd in [
    ("same-run minus cross-run mean, same baseline", "PBS library in the response",
     np.mean([pts[(c, "shared")] for c in ["O1/P1", "O2/P1"]]) - np.mean([pts[(c, "shared")] for c in ["O1/P2", "O2/P2"]]), sw - sx),
    ("same-run minus cross-run mean, separate baseline", "the other PBS library",
     np.mean([pts[(c, "separate")] for c in ["O1/P1", "O2/P1"]]) - np.mean([pts[(c, "separate")] for c in ["O1/P2", "O2/P2"]]), pw - px),
    ("PBS1-only minus PBS2-only, separate baseline", "the other PBS library",
     pts[("P1only", "separate")] - pts[("P2only", "separate")], pd_)]:
    rows.append(dict(response=name, baseline="paired difference", baseline_definition=bdef,
                     sequencing_run="comparison of rows above", scaling=SCAL, pseudocount=PC, n=len(q),
                     rho=est, ci_low=np.quantile(dd, .025), ci_high=np.quantile(dd, .975)))

out = pathlib.Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
new = pd.DataFrame(rows)
new.loc[:1,"baseline_definition"]=["mean of P1 and P2","P1 and P2 as two covariates"]
new.to_csv(out / "pbs_library_coprimary.csv", index=False)
print(f"wrote {out / 'pbs_library_coprimary.csv'} ({len(new)} rows)")

if args.compare:
    ref = pd.read_csv(args.compare, keep_default_na=False)
    key = ["response", "baseline"]
    merged = new.merge(ref[key + ["rho", "ci_low", "ci_high"]], on=key, suffixes=("", "_released"))
    if len(merged) != len(new):
        print(f"WARNING: matched {len(merged)} of {len(new)} rows against the released table")
    worst = max(abs(merged.rho - merged.rho_released).max(),
                abs(merged.ci_low - merged.ci_low_released).max(),
                abs(merged.ci_high - merged.ci_high_released).max())
    print(f"max absolute difference from the released table: {worst:.2e}",
          "(agrees)" if worst < 1e-9 else "(DIFFERS)")
