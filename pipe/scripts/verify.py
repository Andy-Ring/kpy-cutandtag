"""Compare regenerated tables in outputs/ with the released tables.

Usage: python scripts/verify.py RELEASED_DIR
For each released CSV with the same name in outputs/, rows are matched in order and every shared column is
compared: text exactly, numbers to a relative/absolute tolerance of 1e-9. Writes outputs/verification.csv.
Exit status 0 only if every compared table matches.
"""
import sys, pathlib, json
import numpy as np, pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
rel = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "released_tables")
if not rel.is_absolute():
    rel = ROOT / rel
out = ROOT / "outputs"
rows = []
released_csv = {f.name for f in rel.glob("*.csv")}
released_json = {f.name for f in rel.glob("*.json")}
for f in sorted(rel.glob("*.csv")):
    g = out / f.name
    if not g.exists():
        rows.append([f.name, "not regenerated", "", ""]); continue
    a = pd.read_csv(f, low_memory=False); b = pd.read_csv(g, low_memory=False)
    if a.shape[0] != b.shape[0]:
        rows.append([f.name, "MISMATCH", f"rows {a.shape[0]} vs {b.shape[0]}", ""]); continue
    bad = []; maxd = 0.0
    missing = [c for c in a.columns if c not in b.columns]
    for c in a.columns:
        if c not in b.columns:
            continue
        x, y = a[c], b[c]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            xv, yv = x.to_numpy(float), y.to_numpy(float)
            both = ~(np.isnan(xv) & np.isnan(yv))
            d = np.abs(xv - yv)[both]
            if d.size:
                maxd = max(maxd, float(np.nanmax(d)))
            if not np.allclose(xv, yv, rtol=1e-9, atol=1e-9, equal_nan=True):
                bad.append(c)
        else:
            if not (x.astype(str).values == y.astype(str).values).all():
                bad.append(c)
    status = "MISMATCH" if bad else "match"
    rows.append([f.name, status, ";".join(bad) + (f" (missing columns: {';'.join(missing)})" if missing else ""), f"{maxd:.3g}"])
for f in sorted(rel.glob("*.json")):
    g = out / f.name
    if g.exists():
        same = json.loads(f.read_text()) == json.loads(g.read_text())
        rows.append([f.name, "match" if same else "MISMATCH", "", ""])
# Verification ledgers are audit products, not analysis outputs that need to be
# duplicated under released_tables/.
generated_csv = {f.name for f in out.glob("*.csv")} - {"verification.csv", "figure_verification.csv"}
generated_json = {f.name for f in out.glob("*.json")}
for name in sorted(generated_csv - released_csv):
    rows.append([name, "UNREGISTERED", "generated output is not in released_tables", ""])
for name in sorted(generated_json - released_json):
    rows.append([name, "UNREGISTERED", "generated output is not in released_tables", ""])
R = pd.DataFrame(rows, columns=["table", "status", "differing_columns", "max_abs_numeric_difference"])
R.to_csv(out / "verification.csv", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 80)
print(R.to_string(index=False))
sys.exit(0 if (R.status.eq("match")).all() else 1)
