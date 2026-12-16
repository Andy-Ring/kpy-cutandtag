from pathlib import Path
p=next(Path('pipe/scripts').glob('s03_*'))
s=p.read_text().split('# order for chromosome')[0].replace('ROOT = pathlib.Path(__file__).resolve().parent.parent','ROOT = pathlib.Path("pipe").resolve()').replace('os.chdir(ROOT / "outputs")','').replace('M={}','M={};names={}').replace('rows=[];cols=[];t=0','rows=[];cols=[];t=0;names[col]=[]').replace('t+=1','t+=1;names[col].append(x[0])')
exec(s)
out=[]
for k,A in M.items():
 for model,y in models.items():
  E=eff(A,rankdata(y,axis=0))
  out.extend([[k,model,t,m,*v] for t,m,v in zip(names[k],np.ravel(A.sum(axis=1)),E)])
o=Path('audit/legacy')
pd.DataFrame(out,columns=['collection','model','term','size',*marks]).to_csv(o/'pathway_covariate_effects.csv',index=False)
