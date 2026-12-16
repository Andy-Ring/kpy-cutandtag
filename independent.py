from rank_model import partial_rank
"""Independent rank regression and paired block resampling. Run from directory containing src/ and pipe/."""
from pathlib import Path
import pandas as pd,numpy as np,json
w=Path('pipe/inputs/work')
t=Path('src/tables')
q=pd.read_csv(next(w.glob('*diagn*/unified*'))).set_index('SYMBOL')
for f in ['*/gene_annotations.csv','*/gene_sequence_ATAC.csv']:
 a=pd.read_csv(next(w.glob(f))).set_index('SYMBOL')
 q=q.join(a[a.columns.difference(q.columns)],validate='1:1')
q['protein_coding']=q.biotype.eq('protein_coding').astype(int)
features=json.load(open(t/'analysis_lock.json'))['primary_model']['covariates'][6:]
marks=['Kpy','Kla','Kac']
q=q[q.coordinate_eligible]
def cohort(r):
 return q.dropna(subset=features+[r,r+'base']+marks+[m+'base' for m in marks])
d=cohort('ox')
assert sorted(d.index)==sorted(pd.read_csv(t/'primary_gene_set_9424.csv').SYMBOL)
def design(g):
 b=np.empty(len(g),dtype=int)
 for i,ix in enumerate(g.groupby(['seqnames',g.start//5000000],sort=False).indices.values()):b[ix]=i
 k=b.max()+1
 return b,np.random.default_rng(912).multinomial(k,np.full(k,1/k),2000).astype(float)
def calc(g,vals,r,mark,designs,full=True):
 a=pd.DataFrame({m:vals[m][0] for m in marks})
 for m in marks:
  for j,v in enumerate(vals[m][1]):a[m+str(j)]=v
 a=a.loc[g.index].join(g[[r,r+'base']+(features if full else [])]).rank()
 assert not a.isna().any().any()
 return partial_rank(a,r,mark,designs)
def summarize(v):return [v[0],*np.percentile(v[1:],[2.5,97.5])]
raw=pd.read_csv('pipe/inputs/deposited/deposited_promoter_counts.csv.gz')
raw.SYMBOL=raw.SYMBOL.astype(str).str.strip()
cols=[c for c in raw if c.startswith(tuple(marks))]
c=raw.groupby('SYMBOL')[cols].sum()
def logs(c):
 return np.log2(c.div(c.sum())*1e6+1)
def spec(L,i=0,j=0,base='shared'):
 vals={}
 for m in marks:
  o,p=[[L[f'{m}_{cond}_rep{k}'] for k in (1,2)] for cond in ['Oxamate','PBS']]
  mean=sum(p)/2
  x=(o[i-1] if i else sum(o)/2)-(p[j-1] if j else mean)
  bs=([p[j-1]] if j else [mean]) if base=='shared' else ([p[2-j]] if j else p)
  vals[m]=(x,bs)
 return vals
L=logs(c); D=design(d)
z={}
for i,j in [(0,0),(1,1),(1,2),(2,1),(2,2),(0,1),(0,2)]:
 for h in ['shared','separate']:z[i,j,h]=calc(d,spec(L,i,j,h),'ox','Kpy',D)
v=list(z.values())
for h in ['shared','separate']:v.append(sum(z[i,1,h]-z[i,2,h] for i in [1,2])/2)
v.append(z[0,1,'separate']-z[0,2,'separate'])
checks=[]
def check(name,results,target):
 for i,(a,b) in enumerate(zip(results,target)):
  for j,(x,y) in enumerate(zip(a,b)):checks.append([name,i+1,j+1,x,y,abs(x-y)])
check('S18',list(map(summarize,v)),pd.read_csv(t/'pbs_library_coprimary.csv')[['rho','ci_low','ci_high']].values)
diff=[];out=[]
for b in [1,2,0]:
 pair=[]
 for j in [1,2]:
  u=spec(L);u['Kpy']=(spec(L,0,j)['Kpy'][0],spec(L,0,b)['Kpy'][1])
  pair.append(calc(d,u,'ox','Kpy',D))
 diff.append(pair[0]-pair[1]);out.append(sum([summarize(r) for r in pair+[diff[-1]]],[]))
check('S19',out,pd.read_csv(t/'fixed_baseline_comparison.csv').iloc[:,1:10].values)
check('switch',[summarize(diff[1]-diff[0])],pd.read_csv(t/'baseline_switch_contrast.csv').iloc[:,1:4].values)
check('basic',[summarize(calc(d,spec(L),'ox','Kpy',D,False))],pd.read_csv(t/'normalization_sensitivity_matrix.csv').query("scaling=='CPM' and pseudocount==1 and response=='mean' and baseline=='shared' and model=='basic'")[['rho','ci_low','ci_high']].values)
a=pd.DataFrame(checks,columns=['test','row','field_in_numeric_block','new','released','abs_error']);a.to_csv('audit/independent.csv',index=False);print(a.groupby('test').abs_error.max())
rows=[]
for r in ['ox','dg']:
 g=cohort(r);B=design(g)
 for strategy in ['deposited','dedup','nodedup','allq']:
  l=L if strategy=='deposited' else logs(pd.read_csv(f'src/raw_read_qc_full/results/recomputed_symbol_counts_{strategy}.csv',index_col=0))
  for m in (marks if r=='ox' else ['Kpy']):
   rows.append(['oxamate' if r=='ox' else '2-DG',m,strategy,len(g),*summarize(calc(g,spec(l),r,m,B))])
a=pd.DataFrame(rows,columns=['condition','mark','count_strategy','n','rho','low','high']).merge(pd.read_csv(t/'raw_count_sensitivity.csv'))
a['delta']=a.rho-a.estimate;a.to_csv('audit/S13_refit.csv',index=False);print(a.iloc[:,:7].round(6))
assert len(checks)==84 and max(x[-1] for x in checks)<1e-9
assert len(a)==16 and np.allclose(a[['rho','low','high']],a[['estimate','interval_low','interval_high']].values,atol=1e-9,rtol=0)
print('Primary, S13, S18, S19 and baseline switch verified')
