#!/usr/bin/env python3
"""Fixed-baseline control-library comparison (V8.7).

The V8.5/V8.6 control-library rows (tables/pbs_library_coprimary.csv) switch the
response AND the baseline covariates of all three marks at once when the PBS
library changes, and the other-PBS rows use PBS2 as the baseline for one row and
PBS1 for the other. The difference between those rows therefore confounds several
model inputs.

This script isolates the response library. Kla and Kac responses and baseline
covariates are held at their pooled (two-library mean, shared-baseline) values in
every row; only the PBS library used to build the Kpy response changes; and within
each comparison the Kpy baseline covariate is held fixed at PBS1, PBS2 or the
pooled mean. Intervals use the package's paired 5 Mb genomic-block resampling.

Reference setting: CPM scaling, pseudocount 1 (the setting that reproduces the
locked primary estimate of -0.073827).

Usage:
    KPY_PIPELINE=/path/to/pipeline python3 scripts/fixed_baseline_comparison.py

Writes tables/fixed_baseline_comparison.csv.
"""
import argparse, os, pathlib
import numpy as np, pandas as pd

_ap = argparse.ArgumentParser(description=__doc__)
_ap.add_argument("--outdir", default=None,
                 help="write the tables here instead of tables/, and compare against the released "
                      "values. Use this for a replay: it leaves the released files untouched.")
_args = _ap.parse_args()

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = pathlib.Path(_args.outdir) if _args.outdir else ROOT / "tables"
OUT.mkdir(parents=True, exist_ok=True)
PIPE = pathlib.Path(os.environ.get("KPY_PIPELINE", ROOT.parent / "pipe")).resolve()
g = {"INPUTS": PIPE / "inputs", "__name__": "kpy_core"}
exec(open(PIPE / "scripts" / "kpy_core.py").read(), g)
q, cnt, eff, extra, rankdata = g["q"], g["cnt"], g["eff"], g["extra"], g["rankdata"]

SCAL, PC, SEED, NBOOT = "CPM", 1, 912, 2000
MARKS = ["Kpy", "Kla", "Kac"]
KEYS = ["Oxamate_rep1", "Oxamate_rep2", "PBS_rep1", "PBS_rep2"]
L = {m: {k: np.log2(cnt[f"{m}_{k}"].values / eff[(SCAL, m)][f"{m}_{k}"] * 1e6 + PC) for k in KEYS}
     for m in MARKS}


def fit_draws(d, x, y, c, seed=SEED, nboot=NBOOT):
    """Partial rank correlation with a 5 Mb genomic-block bootstrap.

    Identical in form to fit() in kpy_core.py, but also returns the draws so that
    paired differences between specifications can be taken on common resamples.
    """
    A = rankdata(d[[x, y] + c].to_numpy(), axis=0)
    X = np.c_[np.ones(len(d)), A[:, 2:]]
    v = A[:, :2] - X @ np.linalg.lstsq(X, A[:, :2], rcond=None)[0]
    xx_, yy_ = v.T
    M = np.c_[np.ones(len(d)), xx_, yy_, xx_ * xx_, yy_ * yy_, xx_ * yy_]
    S = np.stack([M[i].sum(axis=0)
                  for i in d.groupby([d.seqnames, d.start // 5_000_000], sort=False).indices.values()])
    B = len(S)
    w = np.random.default_rng(seed).multinomial(B, np.ones(B) / B, size=nboot)
    n_, x1, y1, xx, yy, xy = (w @ S).T
    return (np.corrcoef(v.T)[0, 1],
            (xy - x1 * y1 / n_) / np.sqrt((xx - x1 * x1 / n_) * (yy - y1 * y1 / n_)))


def frame(kpy_response, kpy_baseline):
    """Kla/Kac pooled throughout; only the Kpy response library and its baseline vary."""
    d = q.drop(columns=[c for c in q if c.startswith(("Kpybase", "Klabase", "Kacbase"))]).copy()
    for m in MARKS:
        O1, O2, P1, P2 = (L[m][k] for k in KEYS)
        if m == "Kpy":
            d[m] = (O1 + O2) / 2 - (P1 if kpy_response == "PBS1" else P2)
            d["Kpybase_s0"] = {"PBS1": P1, "PBS2": P2, "pooled": (P1 + P2) / 2}[kpy_baseline]
        else:
            d[m] = (O1 + O2 - P1 - P2) / 2
            d[f"{m}base_s0"] = (P1 + P2) / 2
    return d


BCOLS = ["Kpybase_s0", "Klabase_s0", "Kacbase_s0"]
COVS = ["Kla", "Kac"] + BCOLS + ["oxbase"] + extra

# Lock check: the primary specification, rebuilt by the same code path.
_d = q.drop(columns=[c for c in q if c.startswith(("Kpybase", "Klabase", "Kacbase"))]).copy()
for _m in MARKS:
    _O1, _O2, _P1, _P2 = (L[_m][k] for k in KEYS)
    _d[_m] = (_O1 + _O2 - _P1 - _P2) / 2
    _d[f"{_m}base_s0"] = (_P1 + _P2) / 2
_lock, _ = fit_draws(_d, "Kpy", "ox", COVS)
assert abs(_lock + 0.073827) < 2e-6, f"reference setting does not reproduce the lock: {_lock:.6f}"
print(f"lock check: {_lock:.6f}  n={len(q)}")

pts, dws = {}, {}
for kb in ["PBS1", "PBS2", "pooled"]:
    for kr in ["PBS1", "PBS2"]:
        pts[(kb, kr)], dws[(kb, kr)] = fit_draws(frame(kr, kb), "Kpy", "ox", COVS)

rows = []
for kb in ["PBS1", "PBS2", "pooled"]:
    a, b = pts[(kb, "PBS1")], pts[(kb, "PBS2")]
    gg = dws[(kb, "PBS1")] - dws[(kb, "PBS2")]
    rows.append(dict(
        kpy_baseline_covariate=kb,
        rho_PBS1_response=a, PBS1_ci_low=np.quantile(dws[(kb, "PBS1")], .025),
        PBS1_ci_high=np.quantile(dws[(kb, "PBS1")], .975),
        rho_PBS2_response=b, PBS2_ci_low=np.quantile(dws[(kb, "PBS2")], .025),
        PBS2_ci_high=np.quantile(dws[(kb, "PBS2")], .975),
        difference=a - b, diff_ci_low=np.quantile(gg, .025), diff_ci_high=np.quantile(gg, .975),
        scaling=SCAL, pseudocount=PC, n=len(q)))

# Direct paired comparison of the two single-library baseline results: how much the
# estimated control-library difference itself moves when the fixed baseline is switched.
_g1 = dws[("PBS1", "PBS1")] - dws[("PBS1", "PBS2")]
_g2 = dws[("PBS2", "PBS1")] - dws[("PBS2", "PBS2")]
_dd = _g2 - _g1
BASELINE_SWITCH = dict(
    quantity="difference in the control-library difference, PBS2 baseline minus PBS1 baseline",
    estimate=(pts[("PBS2", "PBS1")] - pts[("PBS2", "PBS2")]) - (pts[("PBS1", "PBS1")] - pts[("PBS1", "PBS2")]),
    ci_low=np.quantile(_dd, .025), ci_high=np.quantile(_dd, .975), n=len(q))
pd.DataFrame([BASELINE_SWITCH]).to_csv(OUT / "baseline_switch_contrast.csv", index=False)

out = pd.DataFrame(rows)
out.to_csv(OUT / "fixed_baseline_comparison.csv", index=False)

print("\nKpy baseline |  PBS1 resp  |  PBS2 resp  |  PBS1 - PBS2 (95% genomic-block interval)")
for r in rows:
    print("  %8s   |  %+.3f     |  %+.3f     |  %+.3f (%+.3f to %+.3f)"
          % (r["kpy_baseline_covariate"], r["rho_PBS1_response"], r["rho_PBS2_response"],
             r["difference"], r["diff_ci_low"], r["diff_ci_high"]))
print("\nbaseline switch (PBS2 baseline minus PBS1 baseline): %+.3f (%+.3f to %+.3f)"
      % (BASELINE_SWITCH["estimate"], BASELINE_SWITCH["ci_low"], BASELINE_SWITCH["ci_high"]))
print(f"\nwrote {OUT}/fixed_baseline_comparison.csv and {OUT}/baseline_switch_contrast.csv")

if _args.outdir:
    # A replay compares VALUES, not bytes: repeated runs of the same linear algebra differ in the
    # last couple of digits, so the released CSV is never byte-identical even when nothing changed.
    _rel = ROOT / "tables" / "fixed_baseline_comparison.csv"
    if _rel.is_file():
        _a = pd.read_csv(_rel).set_index("kpy_baseline_covariate")
        _b = out.set_index("kpy_baseline_covariate")
        _cols = ["rho_PBS1_response", "rho_PBS2_response", "difference", "diff_ci_low", "diff_ci_high"]
        _worst = max(abs(_a.loc[_b.index, c] - _b[c]).max() for c in _cols)
        print(f"replay: max absolute difference from the released table {_worst:.2e}",
              "(agrees)" if _worst < 1e-9 else "(DIFFERS)")
    else:
        print("replay: released table not found; nothing to compare")
