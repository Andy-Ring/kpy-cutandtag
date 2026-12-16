"""Figure 3 values (robustness_forest_values.csv, robustness_forest_values_v76.csv), primary gene set and analysis lock."""
import os, pathlib, json, hashlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.chdir(ROOT / "outputs")
import numpy as np, pandas as pd
def r(df,key,lbl,c=('rho','ci_low','ci_high'),n=None):
    return dict(label=lbl,rho=df.loc[key,c[0]],lo=df.loc[key,c[1]],hi=df.loc[key,c[2]],n=int(n if n is not None else df.loc[key,'n']))
ex=pd.read_csv('robustness_extra_estimates.csv').set_index('analysis')
acc=pd.read_csv('accessibility_sensitivity.csv'); acc=acc[(acc.RNA=='ox')&(acc.mark=='Kpy')&(acc.CpG_term=='sequence proxy')].set_index('accessibility')
mane=pd.read_csv('mane_promoter_sensitivity.csv'); mane=mane[mane.RNA=='ox'].set_index('analysis')
bat=pd.read_csv('batch_adjusted_RNA_models.csv'); bat=bat[(bat.RNA=='ox')&(bat.mark=='Kpy')].set_index('model')
rep=pd.read_csv('replicated_external_controls.csv').set_index('dataset')
lodo=pd.read_csv('shared_axis_leave_one_dataset_out.csv').set_index('left_out')
G=[('Model',[r(ex,'basic model (primary complete-case genes)','Basic (other marks, baselines)'),r(ex,'fully adjusted (primary)','Fully adjusted (primary estimand)')]),
   ('Accessibility covariate',[r(acc,'ENCODE DNase','ENCODE DNase'),r(acc,'bulk ATAC GSE270033','Bulk ATAC, GSE270033'),r(acc,'bulk ATAC GSE235010','Bulk ATAC, GSE235010'),r(acc,'all accessibility','All accessibility sources')]),
   ('Promoter definition',[r(mane,'same counts, MANE-record coordinates (genes with MANE record)','MANE record coordinates'),r(mane,'MANE-record counts and coordinates: Kpy','MANE record counts and coordinates')]),
   ('Library index',[r(bat,'+ batch differences (3 marks)','+ index differences of 3 marks')]),
   ('Conditioned on other RNA responses',[r(ex,'conditioned on 2-DG RNA','| 2-DG RNA')]+
     [r(rep,k,l,c=('ox_cond_rho','ox_cond_low','ox_cond_high')) for l,k in [('| heat-shock RNA','Heat shock 1 h (GSE292106)'),('| IFN-β RNA','IFN-beta (GSE252140)'),('| amino-acid withdrawal RNA','Amino-acid withdrawal (GSE153034)'),('| glucose deprivation RNA','Glucose deprivation (GSE153034)')]]+
     [r(lodo,'without GSE252140','| 9 unrelated responses (no IFN-β)',c=('plusAll_rho','plusAll_lo','plusAll_hi'),n=4927),
      r(lodo,'none left out','| all 10 unrelated responses',c=('plusAll_rho','plusAll_lo','plusAll_hi'),n=4927)])]
V=pd.DataFrame([dict(group=g,**it) for g,items in G for it in items]); V.to_csv('robustness_forest_values.csv',index=False)
NM=pd.read_csv('normalization_sensitivity_matrix.csv'); PSS=pd.read_csv('promoter_selection_sensitivity.csv')
def nmrow(scal,pc,label):
    x=NM.query("scaling==@scal and pseudocount==@pc and response=='mean' and baseline=='shared' and model=='fully adjusted'").iloc[0]
    return dict(group='Normalization',label=label,rho=x.rho,lo=x.ci_low,hi=x.ci_high,n=int(x.n))
new=[nmrow('median-ratio',1.0,'Median-ratio scaling'),nmrow('TMM',1.0,'TMM scaling'),nmrow('CPM',0.1,'Pseudocount 0.1'),nmrow('CPM',5.0,'Pseudocount 5')]
sr=PSS[PSS.stratum=='single record'].iloc[0]
prom=dict(group='Promoter definition',label='Single-record genes only',rho=sr.rho,lo=sr.ci_low,hi=sr.ci_high,n=int(sr.n))
parts=[]
for g_,d in V.groupby('group',sort=False):
    parts.append(d)
    if g_=='Model': parts.append(pd.DataFrame(new))
    if g_=='Promoter definition': parts.append(pd.DataFrame([prom]))
pd.concat(parts,ignore_index=True).to_csv('robustness_forest_values_v76.csv',index=False)
# primary gene set and lock
exec(open(ROOT/'scripts'/'kpy_core.py').read())
pd.Series(genes).to_csv('primary_gene_set_9424.csv',index=False,header=['SYMBOL'])
gl=sorted(pd.read_csv('primary_gene_set_9424.csv').SYMBOL.astype(str))
prim=NM.query("scaling=='CPM' and pseudocount==1.0 and response=='mean' and baseline=='shared' and model=='fully adjusted'").rho.item()
lock={"locked_on":"2026-12-13","primary_gene_set":{"file":"primary_gene_set_9424.csv","n":len(gl),"sha256":hashlib.sha256("\n".join(gl).encode()).hexdigest(),
       "definition":"coordinate-eligible genes with complete Kpy response, oxamate RNA log2 fold change and all fully adjusted covariates"},
      "primary_estimate":{"value":round(prim,6),"label":"fully adjusted Kpy–oxamate RNA partial rank correlation",
        "source":{"file":"normalization_sensitivity_matrix.csv","row":{"scaling":"CPM","pseudocount":"1.0","response":"mean","baseline":"shared","model":"fully adjusted"},"column":"rho"},
        "interval":"5-Mb genomic block bootstrap, 2,000 draws, seed 912"},
      "primary_model":{"response":"Kpy = mean of log2(CPM+1) oxamate minus mean of log2(CPM+1) PBS (equivalently the mean of the two index-matched contrasts)",
        "outcome":"oxamate RNA log2 fold change (GSE315215)","covariates":["Kla","Kac","Kpybase","Klabase","Kacbase","oxbase"]+extra,
        "method":"Spearman partial correlation via residuals of rank regression on ranked covariates"},
      "secondary_classification":{"sensitivity":["basic model","index-difference adjusted","alternative accessibility","MANE records","normalization matrix","2-DG RNA","comparator conditioning"],
        "exploratory":["pathway analyses","selected loci","enzyme screens","shared-response decomposition","positive-control effect-size scan"],
        "calibration":["technical-null simulations (recalibrated generator, null_calibration_parameters.json)"]}}
json.dump(lock,open('analysis_lock.json','w'),indent=1,ensure_ascii=False)
print('lock written: primary %.6f, genes %d'%(prim,len(gl)))
