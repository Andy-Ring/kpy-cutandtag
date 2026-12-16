"""Replicated external comparators and accessibility sensitivity.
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
hall=[c for c in b if c.startswith('HALLMARK_')]
base_extra=['gene_span','promoter_records','protein_coding']+hall
seqc=['GC_all','CpG_OE_all','islandlike_all']; atac_sc=['ATAC_mean_all','ATAC_peak_fraction_all']
def fit(q,x,y,c,seed=912):
    A=rankdata(q[[x,y]+c].to_numpy(),axis=0);X=np.c_[np.ones(len(q)),A[:,2:]];v=A[:,:2]-X@np.linalg.lstsq(X,A[:,:2],rcond=None)[0];xx_,yy_=v.T
    M=np.c_[np.ones(len(q)),xx_,yy_,xx_*xx_,yy_*yy_,xx_*yy_];S=np.stack([M[ii].sum(axis=0) for ii in q.groupby([q.seqnames,q.start//5000000],sort=False).indices.values()]);B=len(S)
    w=np.random.default_rng(seed).multinomial(B,np.ones(B)/B,size=2000);n,x1,y1,xx,yy,xy=(w@S).T;rho=(xy-x1*y1/n)/np.sqrt((xx-x1*x1/n)*(yy-y1*y1/n))
    return [np.corrcoef(v.T)[0,1],*np.quantile(rho,[.025,.975])]
# gene_id -> symbol from GENCODE v44
gm={}
with gzip.open(I+'03-promoter-annotations/data/gencode.v44.basic.annotation.gtf.gz','rt') as f:
    for line in f:
        if line.startswith('#'): continue
        p=line.split('\t',9)
        if p[2]!='gene': continue
        gid=re.search('gene_id "([^".]+)',p[8]).group(1); gn=re.search('gene_name "([^"]+)',p[8]).group(1); gm[gid]=gn
print('GENCODE genes',len(gm))
def effects_counts(df,ctrl,trt,label):
    df=df.copy(); df['SYMBOL']=df.index.map(gm); df=df.dropna(subset=['SYMBOL'])
    cnt=df.groupby('SYMBOL')[ctrl+trt].sum()
    cpm=cnt/cnt.sum()*1e6; l=np.log2(cpm+1)
    keep=cnt[ctrl].sum(axis=1)>=10
    out=pd.DataFrame({'ext':(l[trt].mean(1)-l[ctrl].mean(1)),'extbase':l[ctrl].mean(1)})[keep]
    out['dataset']=label; return out.reset_index()
D=I+'02-hek293t-rnaseq-controls/data/'
hs=pd.read_csv(D+'GSE292106_readcount.txt.gz',sep='\t',comment='#').set_index('Geneid'); hs.index=hs.index.str.split('.').str[0]
aa=pd.read_csv(D+'GSE153034_count_tbl.tsv.gz',sep='\t').set_index('ensembl_gene_id'); aa.index=aa.index.str.split('.').str[0]
ifn=pd.read_csv(D+'GSE252140_genes_fpkm_expression.txt.gz',sep='\t',usecols=lambda c: c in ['gene_id'] or c.startswith('count.')).set_index('gene_id'); ifn.index=ifn.index.str.split('.').str[0]
comps=[effects_counts(hs,['WT-1.bam','WT-2.bam'],['H1-1.bam','H1-2.bam'],'Heat shock 1 h (GSE292106)'),
       effects_counts(ifn,['count.Vec_1','count.Vec_2','count.Vec_3'],['count.Vec_IFN_b_1','count.Vec_IFN_b_2','count.Vec_IFN_b_3'],'IFN-beta (GSE252140)'),
       effects_counts(aa,['HEK_Full_A','HEK_Full_B','HEK_Full_C'],['HEK_noAA_A','HEK_noAA_B','HEK_noAA_C'],'Amino-acid withdrawal (GSE153034)'),
       effects_counts(aa,['HEK_Full_A','HEK_Full_B','HEK_Full_C'],['HEK_Gluc_A','HEK_Gluc_B','HEK_Gluc_C'],'Glucose deprivation (GSE153034)')]
ext=pd.concat(comps)
cov_full=['Kla','Kac','Kpybase','Klabase','Kacbase','oxbase','extbase']+base_extra+seqc+atac_sc
rows=[]
for ds,d in ext.groupby('dataset',sort=False):
    q=z[z.coordinate_eligible].merge(d[['SYMBOL','ext','extbase']],on='SYMBOL',validate='one_to_one').dropna(subset=['Kpy','ox','ext']+cov_full).reset_index(drop=True)
    cr=np.corrcoef(rankdata(q.ext),rankdata(q.ox))[0,1]
    rows.append([ds,len(q),cr,*fit(q,'Kpy','ext',cov_full),*fit(q,'Kpy','ox',cov_full),*fit(q,'Kpy','ox',cov_full+['ext'])])
nc=pd.DataFrame(rows,columns=['dataset','n','rho_ext_vs_oxRNA','external_rho','external_low','external_high','ox_rho','ox_low','ox_high','ox_cond_rho','ox_cond_low','ox_cond_high'])
pd.set_option('display.width',250); print(nc.round(3).to_string(index=False))
nc.to_csv('replicated_external_controls.csv',index=False)
# ---- accessibility / CpG island sensitivity ----
pa=pd.read_csv(I+'03-promoter-annotations/promoter_annotations_20432.csv').rename(columns={'gene':'SYMBOL'})
ac=pd.read_csv(I+'03-promoter-annotations/accessibility/promoter_accessibility_20432.csv').rename(columns={'gene':'SYMBOL'})
z2=z.merge(pa[['SYMBOL','cpg_island_fraction','gc_fraction']],on='SYMBOL',how='left').merge(ac[['SYMBOL','dnase_ENCFF529BOG_mean','dnase_ENCFF285OXK_overlap_fraction','atac_GSE270033_WT_rep1_mean','atac_GSE270033_WT_peak_in_2of3_reps','atac_GSE235010_EZH2WT_mean_of_reps','atac_GSE235010_EZH2WT_peak_in_both_reps']],on='SYMBOL',how='left')
for c in ['atac_GSE270033_WT_peak_in_2of3_reps','atac_GSE235010_EZH2WT_peak_in_both_reps']: z2[c]=z2[c].astype(float)
specs={'V6.9 (scNanoATAC)':atac_sc,'ENCODE DNase':['dnase_ENCFF529BOG_mean','dnase_ENCFF285OXK_overlap_fraction'],
       'bulk ATAC GSE270033':['atac_GSE270033_WT_rep1_mean','atac_GSE270033_WT_peak_in_2of3_reps'],
       'bulk ATAC GSE235010':['atac_GSE235010_EZH2WT_mean_of_reps','atac_GSE235010_EZH2WT_peak_in_both_reps'],
       'all accessibility':atac_sc+['dnase_ENCFF529BOG_mean','dnase_ENCFF285OXK_overlap_fraction','atac_GSE270033_WT_rep1_mean','atac_GSE270033_WT_peak_in_2of3_reps','atac_GSE235010_EZH2WT_mean_of_reps','atac_GSE235010_EZH2WT_peak_in_both_reps']}
allacc=specs['all accessibility']
rows=[]
for rna,rb in [('ox','oxbase'),('dg','dgbase')]:
    common=['Kpy','Kla','Kac',rna,'Kpybase','Klabase','Kacbase',rb]+base_extra+seqc+allacc+['cpg_island_fraction']
    q=z2[z2.coordinate_eligible].dropna(subset=common).reset_index(drop=True)
    for name,acc in specs.items():
        for seqset,sl in [('sequence proxy',seqc),('UCSC CpG island',['GC_all','CpG_OE_all','cpg_island_fraction'])]:
            for mark in ['Kpy','Kla','Kac']:
                others=[m for m in ['Kpy','Kla','Kac'] if m!=mark]
                rows.append([rna,name,seqset,mark,len(q),*fit(q,mark,rna,others+['Kpybase','Klabase','Kacbase',rb]+base_extra+sl+acc)])
acc=pd.DataFrame(rows,columns=['RNA','accessibility','CpG_term','mark','n','rho','ci_low','ci_high'])
print(acc[acc.mark=='Kpy'].round(3).to_string(index=False))
print(acc[(acc.CpG_term=='sequence proxy')].pivot_table(index=['RNA','accessibility'],columns='mark',values='rho').round(3))
acc.to_csv('accessibility_sensitivity.csv',index=False)
