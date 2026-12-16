"""Library-index diagnostics (batch_diagnostics.csv).
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
if 'z0' not in globals():
    import numpy as np, pandas as pd
    from scipy.stats import rankdata, spearmanr
    R=str(INPUTS/'work')+'/'
    z0=pd.read_csv(R+'Kpy_V6_9_diagnostics/unified_spatial_matrix.csv')
    seq=pd.read_csv(R+'Kpy_V6_9_sequence_audit/gene_sequence_ATAC.csv')
    at=pd.read_csv(R+'Kpy_V6_9_controls/gene_annotations.csv'); at['protein_coding']=(at.biotype=='protein_coding').astype(int)
    marks=['Kpy','Kla','Kac']
    cs=['GC_all','CpG_OE_all','islandlike_all','ATAC_mean_all','ATAC_peak_fraction_all','gene_span','promoter_records','protein_coding']
g=z0[z0.coordinate_eligible].merge(seq.drop(columns=['seqnames','start','end']),on='SYMBOL').merge(at.drop(columns=['seqnames','promoter_records']),on='SYMBOL')
g=g.dropna(subset=cs).reset_index(drop=True); N=len(g); print('coordinate-eligible complete-case genes',N)
L={c:np.log2(g[c].values+1) for c in g.columns if '_Oxamate_rep' in c or '_PBS_rep' in c}
bins=(g.seqnames+':'+(g.start//5_000_000).astype(str)).values; ub,binid=np.unique(bins,return_inverse=True); nb=len(ub)
rng=np.random.default_rng(7); NB=2000
def boot_corr(a,b):
    ra=rankdata(a); rb=rankdata(b); ra=(ra-ra.mean()); rb=(rb-rb.mean())
    sab=np.bincount(binid,ra*rb,nb); saa=np.bincount(binid,ra*ra,nb); sbb=np.bincount(binid,rb*rb,nb); sa=np.bincount(binid,ra,nb); sb=np.bincount(binid,rb,nb); cnt=np.bincount(binid,None,nb)
    est=(sab.sum())/np.sqrt(saa.sum()*sbb.sum()); bs=[]
    for _ in range(NB):
        w=np.bincount(rng.integers(0,nb,nb),minlength=nb); m=(w*cnt).sum()
        ma=(w*sa).sum()/m; mb=(w*sb).sum()/m
        cab=(w*sab).sum()-m*ma*mb; caa=(w*saa).sum()-m*ma*ma; cbb=(w*sbb).sum()-m*mb*mb
        bs.append(cab/np.sqrt(caa*cbb))
    return est,*np.quantile(bs,[.025,.975])
X=np.column_stack([np.ones(N),rankdata(g[cs].to_numpy(),axis=0)])
def resid(v): r=rankdata(v); return r-X@np.linalg.lstsq(X,r,rcond=None)[0]
rows=[]
for m in marks:
    O1,O2,P1,P2=[L[f'{m}_{c}'] for c in ['Oxamate_rep1','Oxamate_rep2','PBS_rep1','PBS_rep2']]
    dO=O1-O2; dP=P1-P2
    e=boot_corr(dO,dP); rows.append(dict(mark=m,quantity='index difference shared, (O1-O2) vs (P1-P2)',rho=e[0],lo=e[1],hi=e[2]))
    for lab,(a,b) in {'indexed agreement, O1/P1 vs O2/P2':(O1-P1,O2-P2),'crossed agreement, O1/P2 vs O2/P1':(O1-P2,O2-P1)}.items():
        e=boot_corr(a,b); rows.append(dict(mark=m,quantity=lab,rho=e[0],lo=e[1],hi=e[2]))
        e=boot_corr(resid(a),resid(b)); rows.append(dict(mark=m,quantity=lab+' | sequence+ATAC+gene covariates',rho=e[0],lo=e[1],hi=e[2]))
    bd=(dO+dP)/2
    for cov in ['GC_all','CpG_OE_all','ATAC_mean_all','gene_span']:
        e=boot_corr(bd,g[cov].values); rows.append(dict(mark=m,quantity=f'mean index difference vs {cov}',rho=e[0],lo=e[1],hi=e[2]))
    e=boot_corr(resid(dO),resid(dP)); rows.append(dict(mark=m,quantity='index difference shared | covariates',rho=e[0],lo=e[1],hi=e[2]))
bt=pd.DataFrame(rows); pd.set_option('display.width',200); pd.set_option('display.max_colwidth',80)
print(bt.round(3).to_string(index=False))
# cross-mark sharing of index differences (PBS and oxamate pooled mean)
bdm=pd.DataFrame({m:(L[f'{m}_Oxamate_rep1']-L[f'{m}_Oxamate_rep2']+L[f'{m}_PBS_rep1']-L[f'{m}_PBS_rep2'])/2 for m in marks})
print('cross-mark Spearman of mean index difference:\n',bdm.corr('spearman').round(3))
bt.to_csv('batch_diagnostics.csv',index=False)
