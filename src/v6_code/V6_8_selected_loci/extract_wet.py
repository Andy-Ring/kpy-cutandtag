from pathlib import Path
import argparse,openpyxl,pandas as pd,numpy as np
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,default=Path('.'));a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
s=openpyxl.load_workbook(next(a.source.glob('*MOESM14_ESM.xlsx')),data_only=True).active
ratio=lambda r,c,n: np.mean([s.cell(r,i).value for i in range(c+n,c+2*n)])/np.mean([s.cell(r,i).value for i in range(c,c+n)])
rows=[]
for cond,rr in [('2-DG',range(8,11)),('Oxamate',range(16,20))]:
 for r in rr:
  g=s.cell(r,2).value; assert g==s.cell(r,11).value
  rows.append(dict(condition=cond,gene=g,RNA=ratio(r,3,3),Kpy=ratio(r,12,3),Kla=ratio(r,18,3),Kac=ratio(r,24,3),luciferase=ratio(r+11,3,6) if cond=='Oxamate' else np.nan))
pd.DataFrame(rows).to_csv(a.out/'figure4_fold_changes.csv',index=False)
s=openpyxl.load_workbook(next(a.source.glob('*MOESM17_ESM.xlsx')),data_only=True).active
rows=[]
for r in range(6,9):
 v=[s.cell(r,c).value for c in range(9,12)];rows.append([s.cell(r,8).value,*v,np.mean(v),np.std(v,ddof=1)])
pd.DataFrame(rows,columns=['dose','rep1','rep2','rep3','mean','SD']).to_csv(a.out/'pyruvate.csv',index=False)
