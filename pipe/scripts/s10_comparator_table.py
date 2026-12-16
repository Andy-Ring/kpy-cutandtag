"""Direct and conditional comparator associations (comparator_direct_and_conditional.csv).
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
import numpy as np, pandas as pd
old=pd.read_csv(str(INPUTS/'legacy/fully_adjusted_controls.csv'))
new=pd.read_csv('replicated_external_controls.csv')
lab_old={'2-DG':'2-DG (reuses oxamate chromatin)','GSE249158_GD_single':'Glucose deprivation*','GSE249158_TG_single':'Thapsigargin*','GSE271951_H2O2_WT_rescue':'H2O2, TXNL1 WT rescue',
         'GSE271951_H2O2_vector':'H2O2, TXNL1 vector','GSE271951_arsenite_WT_rescue':'Arsenite, TXNL1 WT rescue','GSE271951_arsenite_vector':'Arsenite, TXNL1 vector','torin':'Torin 1','tunicamycin':'Tunicamycin'}
lab_new={'Heat shock 1 h (GSE292106)':'Heat shock 1 h (rep.)','IFN-beta (GSE252140)':'IFN-β (rep.)','Amino-acid withdrawal (GSE153034)':'Amino-acid withdrawal (rep.)','Glucose deprivation (GSE153034)':'Glucose deprivation (rep.)'}
R=[]
for _,r in old.iterrows():
    R.append(dict(label=lab_old[r.dataset],cls='glycolysis-related' if r.dataset in ('2-DG','GSE249158_GD_single') else 'unrelated',source='original',n=r.n,
                  ext=r.external_rho,ext_lo=r.external_low,ext_hi=r.external_high,ox=r.ox_rho,ox_lo=r.ox_low,ox_hi=r.ox_high,cond=r.ox_cond_rho,cond_lo=r.ox_cond_low,cond_hi=r.ox_cond_high))
for _,r in new.iterrows():
    R.append(dict(label=lab_new[r.dataset],cls='glycolysis-related' if 'Glucose' in r.dataset else 'unrelated',source='replicated, added',n=r.n,
                  ext=r.external_rho,ext_lo=r.external_low,ext_hi=r.external_high,ox=r.ox_rho,ox_lo=r.ox_low,ox_hi=r.ox_high,cond=r.ox_cond_rho,cond_lo=r.ox_cond_low,cond_hi=r.ox_cond_high))
T=pd.DataFrame(R); T['order']=T.cls.map({'glycolysis-related':0,'unrelated':1}); T=T.sort_values(['order','source','label']).reset_index(drop=True)
T.drop(columns='order').to_csv('comparator_direct_and_conditional.csv',index=False)
