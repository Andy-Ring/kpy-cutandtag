"""Leave-one-GEO-series-out stability (shared_axis_leave_one_dataset_out.csv).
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
cov=['Kla','Kac','Kpybase','Klabase','Kacbase','oxbase']+extra
def fit(q,x,y,c,seed=912,boot=True):
    A=rankdata(q[[x,y]+c].to_numpy(),axis=0);X=np.c_[np.ones(len(q)),A[:,2:]];v=A[:,:2]-X@np.linalg.lstsq(X,A[:,:2],rcond=None)[0];xx_,yy_=v.T
    est=np.corrcoef(v.T)[0,1]
    if not boot: return [est,np.nan,np.nan]
    M=np.c_[np.ones(len(q)),xx_,yy_,xx_*xx_,yy_*yy_,xx_*yy_];S=np.stack([M[ii].sum(axis=0) for ii in q.groupby([q.seqnames,q.start//5000000],sort=False).indices.values()]);B=len(S)
    w=np.random.default_rng(seed).multinomial(B,np.ones(B)/B,size=2000);n,x1,y1,xx,yy,xy=(w@S).T;rho=(xy-x1*y1/n)/np.sqrt((xx-x1*x1/n)*(yy-y1*y1/n))
    return [est,*np.quantile(rho,[.025,.975])]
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
e=pd.read_csv(R+'Kpy_V6_9_controls/external_RNA_effects.csv').rename(columns={'Unnamed: 0':'SYMBOL'}); e=e[e.norm=='CPM']
for ds,d in e.groupby('dataset'): C[ds]=d.set_index('SYMBOL').ext
w=pd.read_csv(R+'Kpy_V6_9_controls/WT_control_effects.csv')
for t,d in w.groupby('treatment'): C['GSE97384_'+t]=d.drop_duplicates('gene_id',keep=False).set_index('gene_id').ext
E=pd.DataFrame(C)
series={'GSE292106':['heat_shock'],'GSE252140':['IFN_beta'],'GSE153034':['AA_withdrawal'],'GSE97384':['GSE97384_torin','GSE97384_tunicamycin'],
        'GSE271951':['GSE271951_H2O2_WT_rescue','GSE271951_H2O2_vector','GSE271951_arsenite_WT_rescue','GSE271951_arsenite_vector'],'GSE249158':['GSE249158_TG_single']}
allc=sum(series.values(),[])
q0=z.merge(E[allc],left_on='SYMBOL',right_index=True).dropna(subset=['Kpy','ox']+cov+allc).reset_index(drop=True); print('genes',len(q0))
def pcs(q,cols):
    Rk=rankdata(q[cols].to_numpy(),axis=0); Rk=(Rk-Rk.mean(0))/Rk.std(0)
    U,S,Vt=np.linalg.svd(Rk,full_matrices=False); return U[:,0]*S[0],pd.Series(Vt[0],index=cols),S[0]**2/np.sum(S**2)
pc_full,load_full,ve_full=pcs(q0,allc)
base=fit(q0,'Kpy','ox',cov)
rows=[['none left out',len(allc),ve_full,1.0,np.nan,*base,*fit(q0.assign(PC1=pc_full),'Kpy','ox',cov+['PC1']),*fit(q0,'Kpy','ox',cov+allc)]]
for ser,cols in series.items():
    keep=[c for c in allc if c not in cols]
    pc,ld,ve=pcs(q0,keep)
    sgn=np.sign(np.corrcoef(pc,pc_full)[0,1])
    rows.append([f'without {ser}',len(keep),ve,abs(np.corrcoef(pc,pc_full)[0,1]),np.corrcoef(ld.values,load_full[keep].values)[0,1]*sgn,*base,*fit(q0.assign(PC1=pc),'Kpy','ox',cov+['PC1']),*fit(q0,'Kpy','ox',cov+keep)])
lodo=pd.DataFrame(rows,columns=['left_out','n_comparators','PC1_var_share','PC1_corr_with_full_PC1','loading_corr_with_full','base_rho','base_lo','base_hi','plusPC1_rho','plusPC1_lo','plusPC1_hi','plusAll_rho','plusAll_lo','plusAll_hi'])
pd.set_option('display.width',260); print(lodo.round(3).to_string(index=False))
print('full PC1 loadings:',load_full.round(2).to_dict())
lodo.to_csv('shared_axis_leave_one_dataset_out.csv',index=False)
# each comparator alone as covariate
single=[[c,*fit(q0,'Kpy','ox',cov+[c],boot=False)[:1]] for c in allc]
print(pd.DataFrame(single,columns=['comparator','rho_with_this_covariate']).round(3).to_string(index=False))
