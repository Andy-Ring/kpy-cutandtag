"""Basic, fully adjusted and 2-DG-conditioned estimates (robustness_extra_estimates.csv).
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
import numpy as np, pandas as pd
from scipy.stats import rankdata
R=str(INPUTS/'work')+'/'
z=pd.read_csv(R+'Kpy_V6_9_diagnostics/unified_spatial_matrix.csv')
b=pd.read_csv(R+'Kpy_V6_9_controls/gene_annotations.csv'); b['protein_coding']=(b.biotype=='protein_coding').astype(int)
s=pd.read_csv(R+'Kpy_V6_9_sequence_audit/gene_sequence_ATAC.csv')
z=z.merge(b.drop(columns=['seqnames','promoter_records']),on='SYMBOL',validate='one_to_one').merge(s.drop(columns=['seqnames','start','end']),on='SYMBOL',validate='one_to_one')
z=z[z.coordinate_eligible].reset_index(drop=True)
extra=['gene_span','promoter_records','protein_coding']+[c for c in b if c.startswith('HALLMARK_')]+['GC_all','CpG_OE_all','islandlike_all','ATAC_mean_all','ATAC_peak_fraction_all']
def fit(q,x,y,c,seed=912):
    A=rankdata(q[[x,y]+c].to_numpy(),axis=0);X=np.c_[np.ones(len(q)),A[:,2:]];v=A[:,:2]-X@np.linalg.lstsq(X,A[:,:2],rcond=None)[0];xx_,yy_=v.T
    M=np.c_[np.ones(len(q)),xx_,yy_,xx_*xx_,yy_*yy_,xx_*yy_];S=np.stack([M[ii].sum(axis=0) for ii in q.groupby([q.seqnames,q.start//5000000],sort=False).indices.values()]);B=len(S)
    w=np.random.default_rng(seed).multinomial(B,np.ones(B)/B,size=2000);n,x1,y1,xx,yy,xy=(w@S).T;rho=(xy-x1*y1/n)/np.sqrt((xx-x1*x1/n)*(yy-y1*y1/n))
    return [np.corrcoef(v.T)[0,1],*np.quantile(rho,[.025,.975])]
basic=['Kla','Kac','Kpybase','Klabase','Kacbase','oxbase']; full=basic+extra
q1=z.dropna(subset=['Kpy','ox']+basic).reset_index(drop=True)
q2=z.dropna(subset=['Kpy','ox']+full).reset_index(drop=True)
q3=z.dropna(subset=['Kpy','ox','dg','dgbase']+full).reset_index(drop=True)
rows=[['basic model (coordinate-eligible)',len(q1),*fit(q1,'Kpy','ox',basic)],
      ['basic model (primary complete-case genes)',len(q2),*fit(q2,'Kpy','ox',basic)],
      ['fully adjusted (primary)',len(q2),*fit(q2,'Kpy','ox',full)],
      ['fully adjusted, both RNA baselines (2-DG subset)',len(q3),*fit(q3,'Kpy','ox',full+['dgbase'])],
      ['conditioned on 2-DG RNA',len(q3),*fit(q3,'Kpy','ox',full+['dgbase','dg'])]]
out=pd.DataFrame(rows,columns=['analysis','n','rho','ci_low','ci_high']); print(out.round(4).to_string(index=False))
out.to_csv('robustness_extra_estimates.csv',index=False)
