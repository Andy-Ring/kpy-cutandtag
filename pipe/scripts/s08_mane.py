"""MANE Select promoter sensitivity (mane_promoter_sensitivity.csv).
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
import numpy as np, pandas as pd, gzip, re
from scipy.stats import rankdata
R=str(INPUTS/'work')+'/'; I=str(INPUTS/'inv/investigations')+'/'
rec=pd.read_csv(str(INPUTS/'deposited/deposited_promoter_counts.csv.gz')); rec['SYMBOL']=rec.SYMBOL.astype(str).str.strip()
libs=[c for c in rec.columns if c.startswith(('Kpy_','Kla_','Kac_'))]
tot=rec[libs].sum()
z=pd.read_csv(R+'Kpy_V6_9_diagnostics/unified_spatial_matrix.csv')
# 1. reproduce symbol-level CPM and responses from record-level counts
sym=rec.groupby('SYMBOL')[libs].sum(); cpm=sym/tot*1e6
chk=z.set_index('SYMBOL')[libs].join(cpm,rsuffix='_r',how='inner')
print('max |CPM diff| vs unified matrix:',float(np.max(np.abs(chk[libs].values-chk[[l+'_r' for l in libs]].values))))
def responses(c):
    out={}
    for m in ['Kpy','Kla','Kac']:
        l=lambda k: np.log2(c[f'{m}_{k}']+1)
        out[m]=((l('Oxamate_rep1')-l('PBS_rep1'))+(l('Oxamate_rep2')-l('PBS_rep2')))/2
        out[m+'base']=(l('PBS_rep1')+l('PBS_rep2'))/2
    return pd.DataFrame(out)
r_all=responses(cpm)
cc=z.set_index('SYMBOL')[['Kpy','Kpybase']].join(r_all[['Kpy','Kpybase']],rsuffix='_r',how='inner').dropna()
print('max |Kpy response diff|:',float(np.abs(cc.Kpy-cc.Kpy_r).max()),' max |Kpybase diff|:',float(np.abs(cc.Kpybase-cc.Kpybase_r).max()))
# 2. MANE Select TSS from GENCODE v44 basic
mane={}
with gzip.open(I+'03-promoter-annotations/data/gencode.v44.basic.annotation.gtf.gz','rt') as f:
    for line in f:
        if line.startswith('#'): continue
        p=line.split('\t')
        if p[2]!='transcript' or 'MANE_Select' not in p[8]: continue
        gn=re.search('gene_name "([^"]+)',p[8]).group(1)
        tss=int(p[3]) if p[6]=='+' else int(p[4]); mane[gn]=(p[0],tss)
print('MANE Select genes:',len(mane))
rec['center']=(rec.start+rec.end)/2
rec['mane_chr']=rec.SYMBOL.map(lambda g: mane.get(g,(None,None))[0]); rec['mane_tss']=rec.SYMBOL.map(lambda g: mane.get(g,(None,None))[1])
m=rec[(rec.mane_chr==rec.seqnames)].copy(); m['dist']=np.abs(m.center-m.mane_tss)
pick=m.sort_values('dist').drop_duplicates('SYMBOL')
print('genes with a MANE-matched record:',len(pick),'| median |centre - MANE TSS| (bp):',float(pick.dist.median()),'| within 2 kb of centre:',float((pick.dist<=2000).mean()))
# 3. MANE-record-only counts -> responses (CPM relative to full library totals)
mc=pick.set_index('SYMBOL')[libs]/tot*1e6
r_mane=responses(mc)
# 4. covariates and model, as in V6.9 fully adjusted
b=pd.read_csv(R+'Kpy_V6_9_controls/gene_annotations.csv'); b['protein_coding']=(b.biotype=='protein_coding').astype(int)
s=pd.read_csv(R+'Kpy_V6_9_sequence_audit/gene_sequence_ATAC.csv')
base=z.merge(b.drop(columns=['seqnames','promoter_records']),on='SYMBOL',validate='one_to_one').merge(s.drop(columns=['seqnames','start','end']),on='SYMBOL',validate='one_to_one')
extra=['gene_span','promoter_records','protein_coding']+[c for c in b if c.startswith('HALLMARK_')]+['GC_all','CpG_OE_all','islandlike_all','ATAC_mean_all','ATAC_peak_fraction_all']
def fit(q,x,y,c,seed=912):
    A=rankdata(q[[x,y]+c].to_numpy(),axis=0);X=np.c_[np.ones(len(q)),A[:,2:]];v=A[:,:2]-X@np.linalg.lstsq(X,A[:,:2],rcond=None)[0];xx_,yy_=v.T
    M=np.c_[np.ones(len(q)),xx_,yy_,xx_*xx_,yy_*yy_,xx_*yy_];S=np.stack([M[ii].sum(axis=0) for ii in q.groupby([q.seqnames,q.start//5000000],sort=False).indices.values()]);B=len(S)
    w=np.random.default_rng(seed).multinomial(B,np.ones(B)/B,size=2000);n,x1,y1,xx,yy,xy=(w@S).T;rho=(xy-x1*y1/n)/np.sqrt((xx-x1*x1/n)*(yy-y1*y1/n))
    return [np.corrcoef(v.T)[0,1],*np.quantile(rho,[.025,.975])]
cols=['Kpy','Kla','Kac','Kpybase','Klabase','Kacbase']
rows=[]
for rna,rb in [('ox','oxbase'),('dg','dgbase')]:
    cov_names=['Kla','Kac','Kpybase','Klabase','Kacbase',rb]+extra
    q0=base[base.coordinate_eligible].dropna(subset=['Kpy',rna]+cov_names).reset_index(drop=True)
    rows.append([rna,'primary (sum of records, highest-baseline coordinates)',len(q0),*fit(q0,'Kpy',rna,cov_names)])
    # (a) same counts, MANE coordinates for spatial blocks
    qa=q0.merge(pick[['SYMBOL','seqnames','start']].rename(columns={'seqnames':'mchr','start':'mstart'}),on='SYMBOL')
    qa=qa.assign(seqnames=qa.mchr,start=qa.mstart)
    rows.append([rna,'same counts, MANE-record coordinates (genes with MANE record)',len(qa),*fit(qa,'Kpy',rna,cov_names)])
    qa0=q0[q0.SYMBOL.isin(qa.SYMBOL)].reset_index(drop=True)
    rows.append([rna,'primary restricted to the same genes',len(qa0),*fit(qa0,'Kpy',rna,cov_names)])
    # (b) MANE-record-only counts and coordinates
    qb=base[base.coordinate_eligible].drop(columns=cols).merge(r_mane.reset_index().rename(columns={'index':'SYMBOL'}),on='SYMBOL')
    qb=qb.merge(pick[['SYMBOL','seqnames','start']].rename(columns={'seqnames':'mchr','start':'mstart'}),on='SYMBOL')
    qb=qb.assign(seqnames=qb.mchr,start=qb.mstart).dropna(subset=['Kpy',rna]+cov_names).reset_index(drop=True)
    for mk in ['Kpy','Kla','Kac']:
        others=[x for x in ['Kpy','Kla','Kac'] if x!=mk]
        rows.append([rna,f'MANE-record counts and coordinates: {mk}',len(qb),*fit(qb,mk,rna,others+['Kpybase','Klabase','Kacbase',rb]+extra)])
res=pd.DataFrame(rows,columns=['RNA','analysis','n','rho','ci_low','ci_high'])
pd.set_option('display.width',220); pd.set_option('display.max_colwidth',80); print(res.round(4).to_string(index=False))
res.to_csv('mane_promoter_sensitivity.csv',index=False)
same=(pick.set_index('SYMBOL').start.reindex(z.set_index('SYMBOL').index)==z.set_index('SYMBOL').start).mean()
print('fraction of genes whose MANE record equals the highest-baseline representative record: %.3f'%same)
