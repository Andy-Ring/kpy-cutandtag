from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from types import SimpleNamespace
o=Path('audit/legacy')
w=Path('pipe/inputs/work')
z=pd.read_csv(o/'unified_spatial_matrix.csv')
a=SimpleNamespace(attributes=next(w.glob('*/gene_annotations.csv')))
rep=pd.read_csv(next(w.glob('*/gene_sequence_ATAC.csv')))
exec('\n'.join(next(Path('src/v6_code').glob('V6_9_seq*/atac_sequence_models.py')).read_text().splitlines()[18:23]))
exec('\n'.join(next(Path('src/v6_code').glob('V6_9_seq*/atac_sequence_models.py')).read_text().splitlines()[19:23]).replace('(431)','(912)'))
feat=['Kla','Kac','Kpybase','Klabase','Kacbase','oxbase']+extra+['GC_all','CpG_OE_all','islandlike_all']
full=feat+['ATAC_mean_all','ATAC_peak_fraction_all']
x=pd.read_csv(next(w.glob('*/external_RNA_effects.csv')),index_col=0).query("norm=='CPM'")
y=pd.read_csv(next(w.glob('*/WT_control_effects.csv')),index_col=0).rename(columns={'treatment':'dataset'})
rows=[]
for name,df in list(x.groupby('dataset'))+list(y.groupby('dataset'))+[('2-DG',z.set_index('SYMBOL')[['dg','dgbase']].rename(columns={'dg':'ext','dgbase':'extbase'}))]:
 g=z.join(df[['ext','extbase']],on='SYMBOL').dropna(subset=full+['Kpy','ox','ext','extbase'])
 c=full+['extbase']
 rows.append([name,'deposited' if name=='2-DG' else ('Cuffdiff' if name in y.dataset.values else 'CPM'),len(g),*fit(g,'Kpy','ext',c),*fit(g,'Kpy','ox',c),*fit(g,'Kpy','ox',c+['ext'])])
ref=pd.read_csv(next(Path('src/tables/legacy').glob('V6_9_path*/fully_adjusted_controls.csv')))
pd.DataFrame(rows,columns=ref.columns).to_csv(o/'fully_adjusted_controls.csv',index=False)
weights={}
exec('\n'.join(next(Path('src/v6_code').glob('V6_9_seq*/atac_sequence_models.py')).read_text().splitlines()[19:23]))
acc=pd.read_csv(next(Path('pipe/inputs/inv').rglob('promoter_accessibility_20432.csv'))).rename(columns={'gene':'SYMBOL'})
z=z.merge(acc,on='SYMBOL',how='left',suffixes=('','_other'))
rows=[]
for r in ['ox','dg']:
 for nm,ad in zip(['V6.9_external_ATAC','ENCODE_DNase','GSE270033_ATAC','GSE270033_peaks','GSE235010_EZH2WT'],[full[-2:],['dnase_ENCFF529BOG_mean','dnase_ENCFF285OXK_overlap_fraction'],['atac_GSE270033_WT_rep1_mean','atac_GSE270033_WT_peak_in_2of3_reps'],['atac_GSE270033_WT_rep1_overlap_fraction','atac_GSE270033_WT_peak_in_2of3_reps'],['atac_GSE235010_EZH2WT_mean_of_reps','atac_GSE235010_EZH2WT_peak_in_both_reps']]):
  for m in marks:
   c=[j for j in marks if j!=m]+feat[2:5]+[r+'base']+feat[6:]+ad
   g=z.dropna(subset=c+[m,r]).copy();g[ad]=g[ad].astype(float)
   rows.append([r,nm,m,len(g),*fit(g,m,r,c)])
pd.DataFrame(rows,columns='RNA accessibility_model mark n rho ci_low ci_high'.split()).to_csv(o/'alternative.csv',index=False)
rows=[]
for r in ['ox','dg']:
 g=z.dropna(subset=full[:5]+full[6:]+[r+'base','Kpy',r]).copy()
 v=[]
 for m in marks:
  c=[j for j in marks if j!=m]+full[2:5]+[r+'base']+full[6:]
  X=g[c].rank().values;X-=X.mean(0);Y=g[[m,r]].rank().values;Y-=Y.mean(0)
  x,y=(Y-X@np.linalg.lstsq(X,Y,rcond=None)[0]).T
  b=g.groupby(['seqnames',g.start//5000000],sort=False).indices
  s=np.column_stack([np.ones(len(x)),x,y,x*x,y*y,x*y]);k=len(b)
  n,h,j,xx,yy,xy=(np.random.default_rng(431).multinomial(k,np.ones(k)/k,2000)@np.stack([s[i].sum(0) for i in b.values()])).T
  v.append(np.r_[np.corrcoef(x,y)[0,1],(xy-h*j/n)/np.sqrt((xx-h*h/n)*(yy-j*j/n))])
 for i,j in [(0,1),(0,2),(1,2)]:
  delta=v[i]-v[j];rows.append([r,len(g),marks[i]+'-'+marks[j],delta[0],*np.quantile(delta[1:],[.025,.975])])
pd.DataFrame(rows,columns='RNA n comparison difference ci_low ci_high'.split()).to_csv(o/'fully_adjusted_differences.csv',index=False)
