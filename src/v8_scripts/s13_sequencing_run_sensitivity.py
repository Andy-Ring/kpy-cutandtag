#!/usr/bin/env python3
"""V8 sensitivity analysis: sequencing run as a technical axis.

Outside the V7.9 analysis lock. Nothing here changes the locked primary estimand
(-0.073827, 9,424 genes); this script only asks what happens when the sequencing
run recovered from the archived SRA read headers is used as a grouping variable.

Inputs
  KPY_INPUTS        pipeline/inputs   (default ../../pipeline/inputs)
  KPY_HEADERS       read_header_summary.csv from the raw-read QC handoff

Outputs (../tables, ../figures)
  sequencing_batch_map.csv          run of each library
  run_adjusted_primary_models.csv   primary estimand under three covariate sets
  contrasts_by_sequencing_run.csv   12 separate-baseline contrasts, run-labelled
  kpy_within_vs_cross_run.csv       paired block-bootstrap summary for Kpy
  kpy_run_sensitivity.png
"""
import os, pathlib
import numpy as np, pandas as pd
from scipy.stats import rankdata

HERE = pathlib.Path(__file__).resolve().parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", HERE.parent.parent / "pipeline" / "inputs")).resolve()
HEADERS = pathlib.Path(os.environ.get("KPY_HEADERS",
            HERE.parent.parent / "qc" / "results" / "read_header_summary.csv")).resolve()
TAB = HERE.parent / "tables"; FIG = HERE.parent / "figures"
TAB.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
R = str(INPUTS / "work") + "/"
MARKS = ["Kpy", "Kla", "Kac"]

# ---------------------------------------------------------------- matrix
z = pd.read_csv(R + "Kpy_V6_9_diagnostics/unified_spatial_matrix.csv")
b = pd.read_csv(R + "Kpy_V6_9_controls/gene_annotations.csv")
b["protein_coding"] = (b.biotype == "protein_coding").astype(int)
s = pd.read_csv(R + "Kpy_V6_9_sequence_audit/gene_sequence_ATAC.csv")
z = (z.merge(b.drop(columns=["seqnames", "promoter_records"]), on="SYMBOL", validate="one_to_one")
       .merge(s.drop(columns=["seqnames", "start", "end"]), on="SYMBOL", validate="one_to_one"))
extra = (["gene_span", "promoter_records", "protein_coding"]
         + [c for c in b if c.startswith("HALLMARK_")]
         + ["GC_all", "CpG_OE_all", "islandlike_all", "ATAC_mean_all", "ATAC_peak_fraction_all"])

def fit_draws(q, x, y, c, seed=912, nboot=2000):
    """Partial rank correlation with a 5 Mb block bootstrap; returns point and draws."""
    A = rankdata(q[[x, y] + c].to_numpy(), axis=0)
    X = np.c_[np.ones(len(q)), A[:, 2:]]
    v = A[:, :2] - X @ np.linalg.lstsq(X, A[:, :2], rcond=None)[0]
    xx_, yy_ = v.T
    M = np.c_[np.ones(len(q)), xx_, yy_, xx_ * xx_, yy_ * yy_, xx_ * yy_]
    S = np.stack([M[i].sum(axis=0)
                  for i in q.groupby([q.seqnames, q.start // 5_000_000], sort=False).indices.values()])
    B = len(S)
    w = np.random.default_rng(seed).multinomial(B, np.ones(B) / B, size=nboot)
    n, x1, y1, xx, yy, xy = (w @ S).T
    return np.corrcoef(v.T)[0, 1], (xy - x1 * y1 / n) / np.sqrt((xx - x1 * x1 / n) * (yy - y1 * y1 / n))

def fit(q, x, y, c, seed=912):
    p, d = fit_draws(q, x, y, c, seed)
    return [p, *np.quantile(d, [.025, .975])]

# ------------------------------------------------- sequencing run per library
h = pd.read_csv(HEADERS)
h["mark"] = h.label.str.split("_").str[0]
h["cond"] = h.label.str.split("_").str[1]
h["rep"] = h.label.str.split("_").str[2].str[-1]
RUN = {(r.mark, r.cond, r.rep): r.flowcell_lanes for r in h.itertuples()}
pd.DataFrame([{"mark": m, "condition": c, "replicate": r, "flowcell_lane": v}
              for (m, c, r), v in RUN.items()]).to_csv(TAB / "sequencing_batch_map.csv", index=False)

# run-difference covariate: mean of the library differences that actually span runs
lg = lambda c: np.log2(z[c] + 1)
runcols, batchcols = [], []
for m in MARKS:
    terms = []
    if RUN[(m, "Oxamate", "1")] != RUN[(m, "Oxamate", "2")]:
        terms.append(lg(f"{m}_Oxamate_rep1") - lg(f"{m}_Oxamate_rep2"))
    if RUN[(m, "PBS", "1")] != RUN[(m, "PBS", "2")]:
        terms.append(lg(f"{m}_PBS_rep1") - lg(f"{m}_PBS_rep2"))
    z[m + "_run"] = sum(terms) / len(terms)
    z[m + "_batch"] = ((lg(f"{m}_Oxamate_rep1") - lg(f"{m}_Oxamate_rep2"))
                       + (lg(f"{m}_PBS_rep1") - lg(f"{m}_PBS_rep2"))) / 2
    runcols.append(m + "_run"); batchcols.append(m + "_batch")

# ------------------------------------------- primary estimand, three covariate sets
rows = []
for mark in MARKS:
    others = [m for m in MARKS if m != mark]
    core = others + ["Kpybase", "Klabase", "Kacbase", "oxbase"] + extra
    for label, cov in [("fully adjusted (locked specification)", core),
                       ("+ index differences (V7.x)", core + batchcols),
                       ("+ sequencing-run differences (V8)", core + runcols)]:
        q = z[z.coordinate_eligible].dropna(subset=[mark, "ox"] + cov).reset_index(drop=True)
        rows.append(dict(analysis="two-library mean response", mark=mark, model=label,
                         n=len(q), **dict(zip(["rho", "ci_low", "ci_high"], fit(q, mark, "ox", cov)))))
prim = pd.DataFrame(rows)
prim.to_csv(TAB / "run_adjusted_primary_models.csv", index=False)

# ------------------------- separate-baseline contrasts, labelled by sequencing run
rows = []
for mark in MARKS:
    others = [m for m in MARKS if m != mark]
    for i in (1, 2):
        for j in (1, 2):
            other_base = f"{mark}base{2 if j == 1 else 1}"     # "separate" = the OTHER PBS library
            cov = others + [other_base] + [f"{m}base" for m in others] + ["oxbase"] + extra
            q = z[z.coordinate_eligible].dropna(subset=[f"{mark}{i}{j}", "ox"] + cov).reset_index(drop=True)
            rho, lo, hi = fit(q, f"{mark}{i}{j}", "ox", cov)
            rows.append(dict(mark=mark, contrast=f"O{i}/P{j}",
                             oxamate_run=RUN[(mark, "Oxamate", str(i))], pbs_run=RUN[(mark, "PBS", str(j))],
                             within_run=RUN[(mark, "Oxamate", str(i))] == RUN[(mark, "PBS", str(j))],
                             n=len(q), rho=rho, ci_low=lo, ci_high=hi, index_matched=(i == j)))
con = pd.DataFrame(rows)
con.to_csv(TAB / "contrasts_by_sequencing_run.csv", index=False)

# --------------------------- Kpy: within-run vs cross-run, paired block bootstrap
allneed = ([f"Kpy{i}{j}" for i in (1, 2) for j in (1, 2)]
           + ["ox", "Kla", "Kac", "Kpybase1", "Kpybase2", "Klabase", "Kacbase", "oxbase"] + extra)
q = z[z.coordinate_eligible].dropna(subset=allneed).reset_index(drop=True)
draws, point = {}, {}
for i in (1, 2):
    for j in (1, 2):
        cov = ["Kla", "Kac", f"Kpybase{2 if j == 1 else 1}", "Klabase", "Kacbase", "oxbase"] + extra
        point[f"O{i}/P{j}"], draws[f"O{i}/P{j}"] = fit_draws(q, f"Kpy{i}{j}", "ox", cov)
within = [k for k in draws if RUN[("Kpy", "Oxamate", k[1])] == RUN[("Kpy", "PBS", k[4])]]
cross = [k for k in draws if k not in within]
dw = np.mean([draws[k] for k in within], axis=0); dc = np.mean([draws[k] for k in cross], axis=0)
pw = np.mean([point[k] for k in within]); pc = np.mean([point[k] for k in cross]); gap = dw - dc
pd.DataFrame([dict(n_genes=len(q), within_contrasts=";".join(within), cross_contrasts=";".join(cross),
                   within_point=pw, within_lo=np.quantile(dw, .025), within_hi=np.quantile(dw, .975),
                   cross_point=pc, cross_lo=np.quantile(dc, .025), cross_hi=np.quantile(dc, .975),
                   gap_point=pw - pc, gap_lo=np.quantile(gap, .025), gap_hi=np.quantile(gap, .975),
                   frac_gap_positive=float(np.mean(gap > 0)))]
            ).to_csv(TAB / "kpy_within_vs_cross_run.csv", index=False)

print(prim.round(4).to_string(index=False))
print()
print(con.drop(columns=["oxamate_run", "pbs_run"]).round(4).to_string(index=False))
print(f"\nKpy within-run {pw:+.4f} [{np.quantile(dw,.025):+.4f},{np.quantile(dw,.975):+.4f}]  "
      f"cross-run {pc:+.4f} [{np.quantile(dc,.025):+.4f},{np.quantile(dc,.975):+.4f}]  "
      f"gap {pw-pc:+.4f} [{np.quantile(gap,.025):+.4f},{np.quantile(gap,.975):+.4f}]")
