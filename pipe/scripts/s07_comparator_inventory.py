"""Comparator inventory (comparator_inventory.csv).
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
import numpy as np, pandas as pd
inv=pd.DataFrame([
 ['GSE97384','Torin 1','WT HEK293T','2 vs 2','V6.9 (8 comparisons)','yes','unrelated'],
 ['GSE97384','Tunicamycin','WT HEK293T','2 vs 2','V6.9 (8 comparisons)','yes','unrelated'],
 ['GSE271951','H2O2','TXNL1 WT rescue','3 vs 3','V6.9 (8 comparisons)','yes','unrelated'],
 ['GSE271951','H2O2','TXNL1 vector','3 vs 3','V6.9 (8 comparisons)','yes','unrelated'],
 ['GSE271951','Arsenite','TXNL1 WT rescue','3 vs 3','V6.9 (8 comparisons)','yes','unrelated'],
 ['GSE271951','Arsenite','TXNL1 vector','3 vs 3','V6.9 (8 comparisons)','yes','unrelated'],
 ['GSE249158','Thapsigargin','WT HEK293T','1 vs 1','V6.9 (8 comparisons)','yes','unrelated'],
 ['GSE249158','Glucose deprivation','WT HEK293T','1 vs 1','V6.9 (8 comparisons)','no','glycolysis-related'],
 ['GSE292106','Heat shock 1 h','WT HEK293T','2 vs 2','new replicated','yes','unrelated'],
 ['GSE252140','IFN-beta','empty-vector HEK293T','3 vs 3','new replicated','yes','unrelated'],
 ['GSE153034','Amino-acid withdrawal','WT HEK293T','3 vs 3','new replicated','yes','unrelated'],
 ['GSE153034','Glucose deprivation','WT HEK293T','3 vs 3','new replicated','no','glycolysis-related'],
 ['GSE295252','2-DG','WT HEK293T','deposited fold change','primary study','no','glycolysis-related']],
 columns=['GEO_series','perturbation','background','replicates_treated_vs_control','source','in_10_unrelated_decomposition','class'])
inv.to_csv('comparator_inventory.csv',index=False)
