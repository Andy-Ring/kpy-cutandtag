from pathlib import Path
import pandas as pd,numpy as np
ROOT=Path('pipe').resolve()
INPUTS=ROOT/'inputs'
exec((ROOT/'scripts/kpy_core.py').read_text())
z1=pd.read_csv('audit/legacy/unified_spatial_matrix.csv')
assert set(z1.SYMBOL)==set(z.SYMBOL)
ref=pd.read_csv('audit/S13_refit.csv')
for strategy in ref.count_strategy.unique():
 C=sym if strategy=='deposited' else pd.read_csv('src/raw_read_qc_full/results/recomputed_symbol_counts_'+strategy+'.csv',index_col=0)
 for m in ['Kpy','Kla','Kac']:eff['CPM',m]=C.sum()
 for r in ['ox','dg']:
  q=z[z.coordinate_eligible].dropna(subset=['Kpy',r,'Kla','Kac','Kpybase','Klabase','Kacbase',r+'base']+extra).reset_index(drop=True)
  cnt=C.loc[q.SYMBOL]
  d,bc=build('CPM',1,'mean','shared')
  for m in ['Kpy','Kla','Kac'] if r=='ox' else ['Kpy']:
   v=fit(d,m,r,[k for k in ['Kpy','Kla','Kac'] if k!=m]+bc+[r+'base']+extra)
   target=ref[(ref.mark==m)&(ref.condition==('oxamate' if r=='ox' else '2-DG'))&(ref.count_strategy==strategy)]
   e=np.max(np.abs(target[['rho','low','high']].values[0]-v));assert e<1e-10
   print(strategy,m,r,len(d),e)
