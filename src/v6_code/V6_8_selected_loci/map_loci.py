from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import rankdata,spearmanr
import argparse
p=argparse.ArgumentParser();p.add_argument('--tables',type=Path,required=True);p.add_argument('--rna',type=Path,required=True);p.add_argument('--out',type=Path,required=True);args=p.parse_args()
m=args.tables/'Figure_1'; raw=args.rna; wet=pd.read_csv(args.out/'figure4_fold_changes.csv'); d=pd.read_csv(m/'gene_counts.csv').set_index('gene'); coords=pd.read_csv(m/'gene_coordinates.csv').set_index('gene'); cpm=d.div(d.sum())*1e6; marks=['Kpy','Kla','Kac']; rows=[]
for acc,cond in [('GSE315215','Oxamate'),('GSE295252','2-DG')]:
 r=pd.read_excel(next(raw.glob(acc+'*.xlsx')),usecols=range(11 if acc=='GSE315215' else 13)); fc=r.columns[1]; print(acc,fc);r['rb']=r[[c for c in r if c.lower().startswith('ctrl')]].mean(axis=1);r=r.drop_duplicates('Geneid',keep=False).set_index('Geneid');a=d.join(r[[fc,'rb']],how='inner').join(coords[['seqnames','start','coordinate_eligible']],how='inner');a=a[a.coordinate_eligible].dropna();
 for mark in marks:
  t=cpm.loc[a.index,[f'{mark}_Oxamate_rep{i}' for i in [1,2]]].to_numpy();b=cpm.loc[a.index,[f'{mark}_PBS_rep{i}' for i in [1,2]]].to_numpy();a[mark]=(np.log2(t+1)-np.log2(b+1)).mean(1);a[mark+'base']=np.log2(b+1).mean(1)
 a['base_cpm']=cpm.loc[a.index,['Kpy_PBS_rep1','Kpy_PBS_rep2']].mean(axis=1);a['quartile']=pd.qcut(a.base_cpm,4,labels=False)+1
 v=a[marks+[fc]+[x+'base' for x in marks]+['rb']].apply(rankdata); C=[x for x in v.columns if x not in ['Kpy',fc]];X=np.column_stack([np.ones(len(v)),v[C]]);res=v[['Kpy',fc]].to_numpy()-X@np.linalg.lstsq(X,v[['Kpy',fc]],rcond=None)[0];a['Kpy_resid']=res[:,0];a['RNA_resid']=res[:,1];a['Kpy_resid_pct']=a.Kpy_resid.rank(pct=True)*100;a['RNA_resid_pct']=a.RNA_resid.rank(pct=True)*100; print('n',len(a),'rho',np.corrcoef(res.T)[0,1]);
 for _,w in wet[wet.condition==cond].iterrows():
  g=w.gene;row=dict(condition=cond,gene=g,n=len(a),wet_RNA=w.RNA,wet_Kpy=w.Kpy,wet_Kla=w.Kla,wet_Kac=w.Kac,wet_luciferase=w.luciferase,eligible=g in a.index)
  if g in a.index:
   z=a.loc[g];row.update({k:z[k] for k in ['base_cpm','quartile','Kpy','Kla','Kac','Kpy_resid_pct','RNA_resid_pct']});row['RNA_log2FC']=z[fc];row['raw_same_sign']=np.sign(z.Kpy)==np.sign(z[fc]);row['residual_same_sign']=np.sign(z.Kpy_resid)==np.sign(z.RNA_resid)
  rows.append(row)
res=pd.DataFrame(rows);res.to_csv(args.out/'locus_mapping.csv',index=False);print(res.to_string(index=False))
