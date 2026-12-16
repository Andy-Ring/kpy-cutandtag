import pandas as pd,numpy as np,json
from pathlib import Path
T=Path('src/tables');L=T/'legacy';A=Path('audit');out=[]
def compare(f,h):
 if not h.exists():return
 if f.suffix=='.json':
  out.append([str(h.relative_to(T)),1,1,0,'match' if json.load(open(f))==json.load(open(h)) else 'check']);return
 a,b=[pd.read_csv(x,low_memory=False) for x in (f,h)]
 if f.name=='sequencing_batch_map.csv':
  a=a.rename(columns=dict(zip(a.columns,['Mark','Condition','Replicate','Flowcell:lane'])));b=b[a.columns]
 if f.name=='unified_ORA.csv':
  a,b=[x.sort_values(['library','term']).reset_index(drop=True) for x in (a,b)]
 bad=[];mx=0
 if set(a)!=set(b) or len(a)!=len(b):bad.append('shape')
 if len(a)==len(b):
  for c in a.columns.intersection(b.columns):
   if a[c].dtype.kind in 'iuf' and b[c].dtype.kind in 'iuf':
    er=(a[c]-b[c]).abs().max();mx=max(mx,er)
    if not np.allclose(a[c],b[c],equal_nan=True,atol=1e-9,rtol=0):bad.append(c)
   elif not a[c].fillna('MISSING').equals(b[c].fillna('MISSING')):bad.append(c)
 out.append([str(h.relative_to(T)),len(a),len(a.columns),mx,','.join(bad) or 'match'])
for d in [Path('pipe/outputs'),A/'tables',A/'legacy']:
 for f in sorted(d.glob('*')):
  if f.suffix not in ('.csv','.json'):continue
  h=next(L.rglob(f.name),T/f.name) if d.name=='legacy' else T/f.name
  if f.name=="alternative.csv":h=next(L.glob("V7_3*/accessibility_sensitivity.csv"))
  compare(f,h)
df=pd.DataFrame(out,columns=['released','rows','columns','max_abs_error','status']);df.to_csv(A/'comparisons.csv',index=False);print(len(df));print(df[df.status!='match'].to_string(index=False))
assert len(df)==72, 'Unexpected number of comparisons'
for r in df.itertuples():
 if r.status=='match':continue
 assert r.released.endswith('/sequence_ATAC_models.csv') and r.max_abs_error<2e-8
 pd.testing.assert_frame_equal(pd.read_csv(A/'legacy/sequence_ATAC_models.csv').round(6),pd.read_csv(T/r.released).round(6))
print('72 comparisons passed at documented precision')
