"""Shared data loading and functions for the Kpy revision analyses (exec'd by the pipeline scripts; needs INPUTS defined)."""
import numpy as np, pandas as pd, json, hashlib, re, gzip
from scipy.stats import rankdata, spearmanr
R = str(INPUTS / 'work') + '/'
rec = pd.read_csv(INPUTS / 'deposited' / 'deposited_promoter_counts.csv.gz'); rec['SYMBOL'] = rec.SYMBOL.astype(str).str.strip()
libs = [c for c in rec.columns if c.startswith(('Kpy_', 'Kla_', 'Kac_'))]
tot = rec[libs].sum(); sym = rec.groupby('SYMBOL')[libs].sum()
z = pd.read_csv(R + 'Kpy_V6_9_diagnostics/unified_spatial_matrix.csv')
b = pd.read_csv(R + 'Kpy_V6_9_controls/gene_annotations.csv'); b['protein_coding'] = (b.biotype == 'protein_coding').astype(int)
s = pd.read_csv(R + 'Kpy_V6_9_sequence_audit/gene_sequence_ATAC.csv')
z = z.merge(b.drop(columns=['seqnames', 'promoter_records']), on='SYMBOL', validate='one_to_one').merge(s.drop(columns=['seqnames', 'start', 'end']), on='SYMBOL', validate='one_to_one')
extra = ['gene_span', 'promoter_records', 'protein_coding'] + [c for c in b if c.startswith('HALLMARK_')] + ['GC_all', 'CpG_OE_all', 'islandlike_all', 'ATAC_mean_all', 'ATAC_peak_fraction_all']
cs = ['GC_all', 'CpG_OE_all', 'islandlike_all', 'ATAC_mean_all', 'ATAC_peak_fraction_all', 'gene_span', 'promoter_records', 'protein_coding']
basic0 = ['Kla', 'Kac', 'Kpybase', 'Klabase', 'Kacbase', 'oxbase']
q = z[z.coordinate_eligible].dropna(subset=['Kpy', 'ox'] + basic0 + extra).reset_index(drop=True)
n = len(q); genes = q.SYMBOL.values; cnt = sym.reindex(genes)
klibs = ['Kpy_Oxamate_rep1', 'Kpy_Oxamate_rep2', 'Kpy_PBS_rep1', 'Kpy_PBS_rep2']

def fit(d, x, y, c, seed=912):
    A = rankdata(d[[x, y] + c].to_numpy(), axis=0); X = np.c_[np.ones(len(d)), A[:, 2:]]
    v = A[:, :2] - X @ np.linalg.lstsq(X, A[:, :2], rcond=None)[0]; xx_, yy_ = v.T
    M = np.c_[np.ones(len(d)), xx_, yy_, xx_ * xx_, yy_ * yy_, xx_ * yy_]
    S = np.stack([M[ii].sum(axis=0) for ii in d.groupby([d.seqnames, d.start // 5000000], sort=False).indices.values()]); B = len(S)
    w = np.random.default_rng(seed).multinomial(B, np.ones(B) / B, size=2000); nn, x1, y1, xx, yy, xy = (w @ S).T
    rho = (xy - x1 * y1 / nn) / np.sqrt((xx - x1 * x1 / nn) * (yy - y1 * y1 / nn))
    return [np.corrcoef(v.T)[0, 1], *np.quantile(rho, [.025, .975])]

# ---- normalization
def mr_factors(C):
    pos = (C > 0).all(axis=1); lg = np.log(C[pos]); gm = lg.mean(axis=1)
    sf = np.exp((lg.sub(gm, axis=0)).median(axis=0)); return sf * np.exp(np.log(C.sum()).mean())
def tmm_factors(C, N):
    uq = C.quantile(0.75) / N; ref = C.columns[np.argmin(np.abs(uq - uq.mean()))]; f = {}
    for j in C.columns:
        x, r = C[j].values.astype(float), C[ref].values.astype(float); Nx, Nr = N[j], N[ref]
        ok = (x > 0) & (r > 0); x, r = x[ok], r[ok]
        M = np.log2((x / Nx) / (r / Nr)); A = 0.5 * np.log2((x / Nx) * (r / Nr)); v = (Nx - x) / (Nx * x) + (Nr - r) / (Nr * r)
        k = len(M); loM, hiM = np.floor(k * 0.3) + 1, k + 1 - np.floor(k * 0.3); loA, hiA = np.floor(k * 0.05) + 1, k + 1 - np.floor(k * 0.05)
        rM = rankdata(M); rA = rankdata(A); keep = (rM >= loM) & (rM <= hiM) & (rA >= loA) & (rA <= hiA)
        f[j] = 2 ** (np.sum(M[keep] / v[keep]) / np.sum(1 / v[keep]))
    f = pd.Series(f); f = f / np.exp(np.log(f).mean()); return N * f
eff = {}
for m in ['Kpy', 'Kla', 'Kac']:
    L = [f'{m}_{k}' for k in ['Oxamate_rep1', 'Oxamate_rep2', 'PBS_rep1', 'PBS_rep2']]
    eff[('CPM', m)] = tot[L]; eff[('median-ratio', m)] = mr_factors(sym[L]); eff[('TMM', m)] = tmm_factors(sym[L], tot[L])

def build(scal, pc, resp, basel):
    d = q.drop(columns=[c for c in q if c.startswith(('Kpybase', 'Klabase', 'Kacbase'))]).copy(); bcols = []
    for m in ['Kpy', 'Kla', 'Kac']:
        lv = {k: np.log2(cnt[f'{m}_{k}'].values / eff[(scal, m)][f'{m}_{k}'] * 1e6 + pc) for k in ['Oxamate_rep1', 'Oxamate_rep2', 'PBS_rep1', 'PBS_rep2']}
        O1, O2, P1, P2 = lv['Oxamate_rep1'], lv['Oxamate_rep2'], lv['PBS_rep1'], lv['PBS_rep2']
        if resp == 'mean': K = (O1 + O2 - P1 - P2) / 2; Bs = [(P1 + P2) / 2] if basel == 'shared' else [P1, P2]
        elif resp == 'O1/P1': K = O1 - P1; Bs = [P1] if basel == 'shared' else [P2]
        else: K = O2 - P2; Bs = [P2] if basel == 'shared' else [P1]
        d[m] = K
        for i, v in enumerate(Bs): d[f'{m}base_s{i}'] = v; bcols.append(f'{m}base_s{i}')
    return d, bcols

# ---- fast partial correlation for simulated Kpy libraries (primary specification)
def qr_resid(F):
    Qm, _ = np.linalg.qr(np.c_[np.ones(n), F]); return lambda v: v - Qm @ (Qm.T @ v)
_d0, _ = build('CPM', 1, 'mean', 'shared')
FIX = {}
for model in ['basic', 'fully adjusted']:
    fixed = ['Kla', 'Kac', 'Klabase_s0', 'Kacbase_s0', 'oxbase'] + (extra if model == 'fully adjusted' else [])
    res = qr_resid(rankdata(_d0[fixed].to_numpy(), axis=0)); FIX[model] = (res, res(rankdata(_d0.ox.values)))
def partial_from_logcpm(O1, O2, P1, P2):
    K = (O1 + O2 - P1 - P2) / 2; Bv = (P1 + P2) / 2; out = []
    for model in ['basic', 'fully adjusted']:
        res, oxr = FIX[model]; kr = res(rankdata(K)); bb = res(rankdata(Bv)); bb = bb / np.linalg.norm(bb)
        kr = kr - bb * (bb @ kr); o = oxr - bb * (bb @ oxr); out.append(kr @ o / np.sqrt((kr @ kr) * (o @ o)))
    return out
def partial_counts(C, totals=None):
    T = C.sum() if totals is None else totals
    L = [np.log2(C[l].values / T[l] * 1e6 + 1) for l in klibs]; return partial_from_logcpm(*L)

# ---- calibrated generator
qc = pd.read_csv(R + 'Kpy_V6_9_sequence_audit/library_depth_promoter_QC.csv').set_index('label')
depth = qc.loc[klibs, 'promoter_count_sum'].values * (n / 20432)
Lreal = {l: np.log2(q[l].values + 1) for l in klibs}
real_batch = ((Lreal[klibs[0]] - Lreal[klibs[1]]) + (Lreal[klibs[2]] - Lreal[klibs[3]])) / 2
covcols = ['Kpybase', 'Klabase', 'Kacbase', 'oxbase'] + extra
Xc = np.c_[np.ones(n), rankdata(q[covcols].to_numpy(), axis=0)]
def covfit(v): f = Xc @ np.linalg.lstsq(Xc, v, rcond=None)[0]; return f, v - f
batch_fit, batch_res = covfit(real_batch); treat_fit, _ = covfit(q.Kpy.values)
mu = (q[klibs[2]].values + q[klibs[3]].values) / 2 + 0.5
hiQ = mu >= np.quantile(mu, 0.75); cpg_hi = q.CpG_OE_all.values >= np.median(q.CpG_OE_all.values)
def block_ids(mb): return pd.factorize(q.seqnames + ':' + (q.start // (mb * 1_000_000)).astype(str))[0]
bin1 = block_ids(1); bin5 = block_ids(5)
rna_rank = (rankdata(q.ox.values) - (n + 1) / 2) / n
try:   # written by s11 (generator recalibration); absent on the first run
    CAL = json.load(open('null_calibration_parameters.json'))
    REF = dict(sd=CAL['sd'], cf=CAL['cf'], cr=CAL['cr'], ts=CAL['ts'], shift=CAL['shift'])
except FileNotFoundError:
    CAL = REF = None
# contamination profile: linear combination of Kla response, accessibility and GC/CpG (ranked, standardized, scaled to the SD of the Kpy response)
_cz = lambda v: (rankdata(v) - (n + 1) / 2) / (n / np.sqrt(12))
contam_profile = (_cz(q.Kla.values) + _cz(q.ATAC_mean_all.values) + _cz(q.CpG_OE_all.values) + _cz(q.GC_all.values)) / 2.0
contam_profile = contam_profile / contam_profile.std() * q.Kpy.std()

def sim2(rng, sd=0.3, cf=0.5, cr=0.5, ts=0.7, shift=0.7, block_sd=0.0, block_mb=1, lib_field_sd=0.0, lib_field_mb=1,
         batch_mode='matched', gamma=0.0, shift_set='hiQ', contam=0.0):
    perm = rng.permutation(n); bvec = cf * batch_fit + cr * batch_res[perm]
    sset = hiQ if shift_set == 'hiQ' else cpg_hi
    t = ts * treat_fit + np.where(sset, np.log2(shift), 0.0) + (gamma * rna_rank if gamma else 0.0)
    if contam: t = (1 - contam) * t + contam * contam_profile
    bid = bin1 if block_mb == 1 else bin5; fid = bin1 if lib_field_mb == 1 else bin5
    fields = {}
    if lib_field_sd > 0:   # spatial efficiency fields specific to library index 1 or 2 (shared by the O and P library of that index)
        fields = {1: rng.normal(0, lib_field_sd, fid.max() + 1)[fid], 2: rng.normal(0, lib_field_sd, fid.max() + 1)[fid]}
    C = {}
    for k, l in enumerate(klibs):
        isO = k < 2; idx1 = k in (0, 2)
        bb = (bvec / 2 if idx1 else -bvec / 2) if (batch_mode == 'matched' or not isO) else 0.0
        blk = rng.normal(0, block_sd, bid.max() + 1)[bid] if block_sd > 0 else 0.0
        fld = fields[1 if idx1 else 2] if fields else 0.0
        lam = 2 ** (np.log2(mu) + (t if isO else 0) + bb + blk + fld + rng.normal(0, sd, n)); lam = lam / lam.sum() * depth[k]
        C[l] = rng.poisson(lam).astype(float)
    return pd.DataFrame(C)
