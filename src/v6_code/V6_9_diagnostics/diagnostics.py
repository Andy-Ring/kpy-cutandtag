from pathlib import Path
import argparse, numpy as np, pandas as pd
from scipy.stats import rankdata, spearmanr
p=argparse.ArgumentParser();p.add_argument('--tables',type=Path,required=True);p.add_argument('--rna',type=Path,required=True);p.add_argument('--out',type=Path,required=True);args=p.parse_args();out=args.out;out.mkdir(exist_ok=True,parents=True)
marks=['Kpy','Kla','Kac']; d=pd.read_csv(args.tables/'gene_counts.csv').set_index('gene'); assert d.index.is_unique and len(d)==20432; c=pd.read_csv(args.tables/'gene_coordinates.csv').set_index('gene'); assert c.index.is_unique
m=d.div(d.sum())*1e6; a=c.join(m); a=a[a.coordinate_eligible].copy(); a['baseline']=a[['Kpy_PBS_rep1','Kpy_PBS_rep2']].mean(axis=1)
for k in marks:
 for i in (1,2):
  a[f'{k}base{i}']=np.log2(a[f'{k}_PBS_rep{i}']+1)
  for j in (1,2): a[f'{k}{i}{j}']=np.log2((a[f'{k}_Oxamate_rep{i}']+1)/(a[f'{k}_PBS_rep{j}']+1))
 a[k]=(a[k+'11']+a[k+'22'])/2; a[k+'base']=(a[k+'base1']+a[k+'base2'])/2
rna={}
for acc,tag in [('GSE315215','ox'),('GSE295252','dg')]:
 r=pd.read_excel(next(args.rna.glob(acc+'*.xlsx')),usecols=range(11 if tag=='ox' else 13)); fc=r.columns[1];r[tag+'base']=r[[x for x in r if x.lower().startswith('ctrl')]].mean(axis=1);r=r.drop_duplicates('Geneid',keep=False).set_index('Geneid');rna[tag]=r[[fc,tag+'base']].rename(columns={fc:tag});a=a.join(rna[tag])
def rho(x,y):return spearmanr(x,y).statistic
def residual(z,x,y,cov):
 v=z[[x,y]+cov].apply(rankdata).to_numpy();X=np.column_stack([np.ones(len(z)),v[:,2:]]);R=v[:,:2]-X@np.linalg.lstsq(X,v[:,:2],rcond=None)[0];return R

def corr(R):return np.corrcoef(R.T)[0,1]
def block_ci(z,R1,R2=None,seed=31):
 # fixed full-sample rank residuals; block bootstrap with centering in each sample
 def sums(R):
  x,y=R.T;return np.column_stack([np.ones(len(R)),x,y,x*x,y*y,x*y])
 V=sums(R1) if R2 is None else np.column_stack([sums(R1),sums(R2)])
 b=z.groupby([z.seqnames,z.start//5000000],sort=False).indices; B=len(b); S=np.stack([V[g].sum(0) for g in b.values()]);w=np.random.default_rng(seed).multinomial(B,np.ones(B)/B,size=2000);v=w@S
 def calc(s):
  n,x,y,xx,yy,xy=s.T;return (xy-x*y/n)/np.sqrt((xx-x*x/n)*(yy-y*y/n))
 s=calc(v[:,:6]);s=s if R2 is None else s-calc(v[:,6:]);return np.quantile(s,[.025,.975])
rows=[]; agree=[]; strata=[]; cond=[]; signrows=[]
shared=rna['ox'].join(rna['dg'],how='inner').dropna();print('RNA overlap all',len(shared),rho(shared.ox,shared.dg))
for tag in ('ox','dg'):
 z=a.dropna(subset=[tag,tag+'base']).copy(); q=pd.qcut(z.baseline,4,labels=False);z['q']=q
 for label,g in [('all',z)]+[(str(i+1),z[z.q==i]) for i in range(4)]:
  for k in marks:
   for u,v in [('11','22'),('12','21')]:
    agree.append([tag,label,k,u,v,len(g),rho(g[k+u],g[k+v]),np.mean(np.sign(g[k+u])==np.sign(g[k+v]))])
  for k in marks:
   cov=[x for x in marks if x!=k]+[x+'base' for x in marks]+[tag+'base']; R=residual(g,k,tag,cov);strata.append([tag,label,k,len(g),rho(g[k],g[tag]),corr(R)])
 for k in marks:
  for i in (1,2):
   for j in (1,2):
    ij=f'{i}{j}';x=k+ij
    for mode,b in [('shared',j),('separate',3-j)]:
     cov=[v+ij for v in marks if v!=k]+[v+'base'+str(b) for v in marks]+[tag+'base'];R=residual(z,x,tag,cov);rows.append([tag,k,ij,mode,len(z),rho(z[x],z[tag]),corr(R),*block_ci(z,R)])
 # directional agreement groups, post-selection descriptive
 for u,v in [('11','22'),('12','21')]:
  same=(np.sign(z['Kpy'+u])==np.sign(z['Kpy'+v]))&(z['Kpy'+u]!=0)&(z['Kpy'+v]!=0)
  for label,g in [('same_nonzero',z[same]),('other',z[~same])]:
   cov=['Kla','Kac']+[x+'base' for x in marks]+[tag+'base'];R=residual(g,'Kpy',tag,cov);signrows.append([tag,u,v,label,len(g),rho(g.Kpy,g[tag]),corr(R),*block_ci(g,R)])
z=a.dropna(subset=['ox','dg','oxbase','dgbase']).copy(); print('common chromatin RNA',len(z),rho(z.ox,z.dg));
for tag,other in [('ox','dg'),('dg','ox')]:
 for k in marks:
  for mode,ij,b in [('mean','',''),('separate11','11','2'),('separate22','22','1')]:
   x=k+ij;cov=[v+ij for v in marks if v!=k]+[v+'base'+b for v in marks]+['oxbase','dgbase'];r1=residual(z,x,tag,cov);r2=residual(z,x,tag,cov+[other]);cond.append([tag,k,mode,len(z),rho(z[x],z[tag]),corr(r1),corr(r2),*block_ci(z,r2),*block_ci(z,r1,r2)])
for name,data,cols in [('library_contrasts',rows,['RNA','mark','contrast','baseline','n','raw_rho','partial_rho','ci_low','ci_high']),('response_agreement',agree,['RNA','quartile','mark','contrast_a','contrast_b','n','rho','same_sign_fraction']),('stratified_association',strata,['RNA','quartile','mark','n','raw_rho','partial_rho']),('direction_selection',signrows,['RNA','contrast_a','contrast_b','subset','n','raw_rho','partial_rho','ci_low','ci_high']),('conditional_RNA',cond,['RNA','mark','model','n','raw_rho','partial_before','partial_after','ci_low','ci_high','difference_ci_low','difference_ci_high'])]:pd.DataFrame(data,columns=cols).to_csv(out/(name+'.csv'),index=False)
print(pd.read_csv(out/'conditional_RNA.csv').round(4).to_string(index=False));print(pd.read_csv(out/'library_contrasts.csv').query("mark=='Kpy'").round(4).to_string(index=False));print(pd.read_csv(out/'response_agreement.csv').query("mark=='Kpy'").round(4).to_string(index=False));print(pd.read_csv(out/'direction_selection.csv').round(4).to_string(index=False))
# common matrix for all downstream analyses; no legacy exclusion
# keep only unambiguous coordinates for spatial analyses
a.index.name='SYMBOL';a.to_csv(out/'unified_spatial_matrix.csv')
