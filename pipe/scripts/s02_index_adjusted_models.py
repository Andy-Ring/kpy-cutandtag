"""Kpy-RNA models with library-index differences (batch_adjusted_RNA_models.csv).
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
extra=['gene_span','promoter_records','protein_coding']+[c for c in b if c.startswith('HALLMARK_')]+['GC_all','CpG_OE_all','islandlike_all','ATAC_mean_all','ATAC_peak_fraction_all']
for m in ['Kpy','Kla','Kac']:
    l=lambda c: np.log2(z[f'{m}_{c}']+1)
    z[m+'_batch']=((l('Oxamate_rep1')-l('Oxamate_rep2'))+(l('PBS_rep1')-l('PBS_rep2')))/2
def fit(q,x,y,c,seed=912):
    A=rankdata(q[[x,y]+c].to_numpy(),axis=0);X=np.c_[np.ones(len(q)),A[:,2:]];v=A[:,:2]-X@np.linalg.lstsq(X,A[:,:2],rcond=None)[0];xx_,yy_=v.T
    M=np.c_[np.ones(len(q)),xx_,yy_,xx_*xx_,yy_*yy_,xx_*yy_];S=np.stack([M[ii].sum(axis=0) for ii in q.groupby([q.seqnames,q.start//5000000],sort=False).indices.values()]);B=len(S)
    w=np.random.default_rng(seed).multinomial(B,np.ones(B)/B,size=2000);n,x1,y1,xx,yy,xy=(w@S).T;rho=(xy-x1*y1/n)/np.sqrt((xx-x1*x1/n)*(yy-y1*y1/n))
    return [np.corrcoef(v.T)[0,1],*np.quantile(rho,[.025,.975])]
batch=['Kpy_batch','Kla_batch','Kac_batch']
rows=[]
for rna,rb in [('ox','oxbase'),('dg','dgbase')]:
    allcov=['Kla','Kac','Kpybase','Klabase','Kacbase',rb]+extra+batch
    q=z[z.coordinate_eligible].dropna(subset=['Kpy',rna]+allcov).reset_index(drop=True)
    for mark in ['Kpy','Kla','Kac']:
        others=[m for m in ['Kpy','Kla','Kac'] if m!=mark]
        core=others+['Kpybase','Klabase','Kacbase',rb]+extra
        rows.append([rna,mark,'V6.9 fully adjusted',len(q),*fit(q,mark,rna,core)])
        rows.append([rna,mark,'+ batch differences (3 marks)',len(q),*fit(q,mark,rna,core+batch)])
    rows.append([rna,'Kpy_batch','batch difference itself vs RNA (fully adjusted)',len(q),*fit(q,'Kpy_batch',rna,['Kpy','Kla','Kac','Kpybase','Klabase','Kacbase',rb]+extra)])
out=pd.DataFrame(rows,columns=['RNA','mark','model','n','rho','ci_low','ci_high'])
pd.set_option('display.width',200); print(out.round(4).to_string(index=False))
out.to_csv('batch_adjusted_RNA_models.csv',index=False)
