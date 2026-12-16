from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
import glob
t=Path('src/tables');o=Path('audit/legacy');g=pd.read_csv(o/'Figure_1/gene_counts.csv',index_col=0);m=g/g.sum()*1e6
a=[]
for k in ['Kpy','Kla','Kac']:
 x=m[[k+'_'+c+'_rep'+str(i) for c in ['Oxamate','PBS'] for i in (1,2)]]
 for pc in [.1,1]:
  l,r,b,d=np.log2(x+pc).values.T
  a.append([k,pc,len(x),spearmanr(l-b,r-d).statistic,spearmanr(l-d,r-b).statistic,spearmanr((l+r-b-d)/2,(b+d)/2).statistic])
ref=pd.read_csv(next((t/'legacy').glob('*diag*/whole_matrix_agreement.csv')))
pd.DataFrame(a,columns=ref.columns).to_csv(o/'whole_matrix_agreement.csv',index=False)
pr=pd.read_csv(next(Path('pipe/inputs/work').glob('*seq*/library_depth*')))
for r in pr.itertuples():
 assert g[r.label].sum()==r.promoter_count_sum and abs(r.promoter_count_sum/r.spots*1e6-r.counts_per_million_spots)<1e-8
q=pd.read_csv('src/raw_read_qc_full/results/library_qc_aligned.csv')
for method in ['dedup','nodedup','allq']:
 c=pd.read_csv('src/raw_read_qc_full/results/recomputed_symbol_counts_'+method+'.csv',index_col=0)
 for r in q.itertuples():
  assert c[r.label].sum()==getattr(r,'sum_'+method)
  a=pd.read_csv(t/"deposit_comparison.csv").query("method==@method and label==@r.label and scope=='all'");assert abs(a.rho.iloc[0]-getattr(r,"rho_vs_deposited_"+method))<1e-9
u=pd.read_csv(t/'raw_read_qc_read_headers.csv').set_index('run');r=pd.read_csv(t/'sequencing_batch_map.csv')
for _,v in r.iterrows():
 d=u.loc[v['SRA run']]
 assert (d.instruments,d.run_ids,d.flowcell_lanes)==(v.Instrument,v['Run ID'],v['Flowcell:lane'])
print('QC ok')
