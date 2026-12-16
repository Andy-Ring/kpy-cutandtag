"""Shared-response decomposition (shared_axis_decomposition.csv).
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
import numpy as np, pandas as pd, gzip, re
from scipy.stats import rankdata
R=str(INPUTS/'work')+'/'; I=str(INPUTS/'inv/investigations')+'/'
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
# ---- comparator effects ----
gm={}
with gzip.open(I+'03-promoter-annotations/data/gencode.v44.basic.annotation.gtf.gz','rt') as f:
    for line in f:
        if line.startswith('#'): continue
        p=line.split('\t',9)
        if p[2]!='gene': continue
        gm[re.search('gene_id "([^".]+)',p[8]).group(1)]=re.search('gene_name "([^"]+)',p[8]).group(1)
def effects_counts(df,ctrl,trt):
    df=df.copy(); df['SYMBOL']=df.index.map(gm); df=df.dropna(subset=['SYMBOL'])
    cnt=df.groupby('SYMBOL')[ctrl+trt].sum(); l=np.log2(cnt/cnt.sum()*1e6+1); keep=cnt[ctrl].sum(axis=1)>=10
    return (l[trt].mean(axis=1)-l[ctrl].mean(axis=1))[keep]
D=I+'02-hek293t-rnaseq-controls/data/'
hs=pd.read_csv(D+'GSE292106_readcount.txt.gz',sep='\t',comment='#').set_index('Geneid'); hs.index=hs.index.str.split('.').str[0]
aa=pd.read_csv(D+'GSE153034_count_tbl.tsv.gz',sep='\t').set_index('ensembl_gene_id'); aa.index=aa.index.str.split('.').str[0]
ifn=pd.read_csv(D+'GSE252140_genes_fpkm_expression.txt.gz',sep='\t',usecols=lambda c: c=='gene_id' or c.startswith('count.')).set_index('gene_id'); ifn.index=ifn.index.str.split('.').str[0]
C={}
C['heat_shock']=effects_counts(hs,['WT-1.bam','WT-2.bam'],['H1-1.bam','H1-2.bam'])
C['IFN_beta']=effects_counts(ifn,['count.Vec_1','count.Vec_2','count.Vec_3'],['count.Vec_IFN_b_1','count.Vec_IFN_b_2','count.Vec_IFN_b_3'])
C['AA_withdrawal']=effects_counts(aa,['HEK_Full_A','HEK_Full_B','HEK_Full_C'],['HEK_noAA_A','HEK_noAA_B','HEK_noAA_C'])
C['glucose_deprivation_rep']=effects_counts(aa,['HEK_Full_A','HEK_Full_B','HEK_Full_C'],['HEK_Gluc_A','HEK_Gluc_B','HEK_Gluc_C'])
e=pd.read_csv(R+'Kpy_V6_9_controls/external_RNA_effects.csv').rename(columns={'Unnamed: 0':'SYMBOL'}); e=e[e.norm=='CPM']
for ds,d in e.groupby('dataset'): C[ds]=d.set_index('SYMBOL').ext
w=pd.read_csv(R+'Kpy_V6_9_controls/WT_control_effects.csv')
for t,d in w.groupby('treatment'): C['GSE97384_'+t]=d.drop_duplicates('gene_id',keep=False).set_index('gene_id').ext
C['2DG']=z.set_index('SYMBOL').dg
unrelated=['heat_shock','IFN_beta','AA_withdrawal','GSE97384_torin','GSE97384_tunicamycin','GSE271951_H2O2_WT_rescue','GSE271951_H2O2_vector','GSE271951_arsenite_WT_rescue','GSE271951_arsenite_vector','GSE249158_TG_single']
glyco=['glucose_deprivation_rep','GSE249158_GD_single','2DG']
E=pd.DataFrame(C)
cov=['Kla','Kac','Kpybase','Klabase','Kacbase','oxbase']+extra
def run(setname,cols,min_frac=1.0):
    q=z.merge(E[cols],left_on='SYMBOL',right_index=True).dropna(subset=['Kpy','ox']+cov+cols).reset_index(drop=True)
    Rk=rankdata(q[cols].to_numpy(),axis=0); Rk=(Rk-Rk.mean(0))/Rk.std(0)
    U,S,Vt=np.linalg.svd(Rk,full_matrices=False); ve=S**2/np.sum(S**2)
    for k in range(min(5,len(cols))): q[f'PC{k+1}']=U[:,k]*S[k]
    pc1_load=pd.Series(Vt[0],index=cols)
    # how much of oxamate RNA rank variance do comparators explain
    X=np.c_[np.ones(len(q)),Rk]; yo=rankdata(q.ox); r2=1-np.sum((yo-X@np.linalg.lstsq(X,yo,rcond=None)[0])**2)/np.sum((yo-yo.mean())**2)
    out=[]
    for lab,extra_c in [('fully adjusted (same genes)',[]),('+ PC1',['PC1']),('+ PC1-3',['PC1','PC2','PC3']),(f'+ all {len(cols)} comparator responses',cols)]:
        out.append([setname,lab,len(q),*fit(q,'Kpy','ox',cov+extra_c)])
    out.append([setname,'Kpy response vs PC1 (fully adjusted)',len(q),*fit(q,'Kpy','PC1',cov)])
    print(f'{setname}: n={len(q)}, comparators={len(cols)}, PC1-3 variance share={np.round(ve[:3],3)}, R2 of oxamate RNA ranks on comparators={r2:.3f}')
    print('  PC1 loadings:',pc1_load.round(2).to_dict())
    print('  corr(PC1, oxamate RNA rank) = %.3f'%np.corrcoef(q.PC1,yo)[0,1])
    return out,r2
rows=[];r2s={}
for name,cols in [('unrelated (10)',unrelated),('unrelated + glycolysis-related (13)',unrelated+glyco),('unrelated, replicated only (9)',[c for c in unrelated if 'single' not in c])]:
    o,r2=run(name,cols); rows+=o; r2s[name]=r2
res=pd.DataFrame(rows,columns=['comparator_set','model','n','rho','ci_low','ci_high'])
base=res[res.model=='fully adjusted (same genes)'].set_index('comparator_set').rho
res['fraction_of_fully_adjusted_retained']=res.apply(lambda r: r.rho/base[r.comparator_set] if not r.model.startswith('Kpy response') else np.nan,axis=1)
res['R2_oxRNA_on_comparators']=res.comparator_set.map(r2s)
pd.set_option('display.width',220); print(res.round(3).to_string(index=False))
res.to_csv('shared_axis_decomposition.csv',index=False)
