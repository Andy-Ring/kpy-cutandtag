from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata,spearmanr
from scipy.sparse import csr_matrix
import argparse
parser=argparse.ArgumentParser(); parser.add_argument('--tables',type=Path,required=True); parser.add_argument('--rna',type=Path,required=True); parser.add_argument('--genesets',type=Path,required=True); parser.add_argument('--out',type=Path,required=True); args=parser.parse_args(); raw=args.rna; m=args.tables; out=args.out; out.mkdir(parents=True,exist_ok=True)
marks=['Kpy','Kla','Kac']; d=pd.read_csv(m/'Figure_1/gene_counts.csv').set_index('gene'); coords=pd.read_csv(m/'Figure_1/gene_coordinates.csv').set_index('gene'); g=pd.read_csv(m/'Figure_1/gene_effects.csv').set_index('gene'); cpm=d.div(d.sum())*1e6
# use exact archived band boundaries from keratinization member annotations
k=pd.read_csv(m/'Figure_4/keratinization_genes.csv'); bands=k[['cytoband','seqnames','band_start','band_end']].drop_duplicates().dropna(); regions=['1q21.3','12q13.13','17q21.2']; masks={}
for b in regions:
 a=bands[bands.cytoband==b]; assert len(a)==1; a=a.iloc[0]; masks[b]=(coords.seqnames==a.seqnames)&(coords.start>=a.band_start)&(coords.start<a.band_end)
filters={'all':np.ones(len(g),bool),**{b:~v.reindex(g.index).to_numpy() for b,v in masks.items()},'combined':~pd.DataFrame(masks).any(axis=1).reindex(g.index).to_numpy()}
# rank-biserial effect = 2 U/(n_in*n_out)-1. verify against historical values before interpreting.
rows=[]; baseline=pd.read_csv(m/'Figure_3/continuous_landscape.csv').set_index(['ontology','term']);
for ont,file in [('Hallmark','h.all.v2024.1.Hs.symbols.gmt.txt'),('GO_BP','c5.go.bp.v2024.1.Hs.symbols.txt'),('Reactome','c2.cp.reactome.v2024.1.Hs.symbols.txt')]:
 defs={x[0]:set(x[2:]) for x in (line.rstrip().split('\t') for line in open(args.genesets/file))}; terms=baseline.loc[ont].index; terms=[t for t in terms if t in defs];
 for label,keep in filters.items():
  z=g.loc[keep]; ix={x:i for i,x in enumerate(z.index)}; rr=[];cc=[]
  for i,t in enumerate(terms):
   jj=[ix[x] for x in defs[t] if x in ix];rr.extend([i]*len(jj));cc.extend(jj)
  A=csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(terms),len(z))); n=np.asarray(A.sum(1)).ravel(); N=len(z); valid=(n>=10)&(n<N); eff=(2*(A@z[[x+'_mean' for x in marks]].apply(rankdata).to_numpy())-n[:,None]*(n[:,None]+1))/(n[:,None]*(N-n[:,None]))-1
  if label=='all':
   ref=baseline.loc[ont].loc[terms,['effect__'+x+'_mean' for x in marks]].to_numpy(); err=np.nanmax(abs(eff-ref)); print(ont,'matched',len(terms),'max abs error',err,flush=True); assert len(terms)==len(baseline.loc[ont]) and err<1e-10
  rows.append([ont,label,N,valid.sum(),spearmanr(eff[valid,0],eff[valid,1]).statistic,spearmanr(eff[valid,0],eff[valid,2]).statistic])
pd.DataFrame(rows,columns=['collection','removed','genes','terms','Kpy_Kla','Kpy_Kac']).to_csv(out/'region.csv',index=False)
# baseline strata and alternative library scaling; rank residuals within stratum
rows=[]; boot=[]; rng=np.random.default_rng(20261213)
for acc in ['GSE315215','GSE295252']:
 r=pd.read_excel(next(raw.glob(acc+'*.xlsx')),usecols=range(11 if acc=='GSE315215' else 13));fc=r.columns[1];r['rb']=r[[c for c in r if c.lower().startswith('ctrl')]].mean(axis=1);r=r.drop_duplicates('Geneid',keep=False).set_index('Geneid'); a=d.join(r[[fc,'rb']],how='inner').join(coords[['seqnames','start','coordinate_eligible']],how='inner');a=a[a.coordinate_eligible].dropna(); base=cpm.loc[a.index,['Kpy_PBS_rep1','Kpy_PBS_rep2']].mean(axis=1); q=pd.qcut(base,4,labels=False); a['q']=q
 # median ratio computed on all positive genes, normalized to comparable CPM scale
 geom=np.exp(np.log(d.loc[(d>0).all(axis=1)]).mean(axis=1)); sf=d.loc[geom.index].div(geom,axis=0).median(); alt=d.div(sf)*1e6/d.div(sf).sum().median();
 for norm,mat in [('CPM',cpm),('median_ratio',alt)]:
  for pc in [.1,1,5]:
   for independent in [False,True]:
    for mark in marks:
     t=mat.loc[a.index,[f'{mark}_Oxamate_rep{i}' for i in [1,2]]].to_numpy();b=mat.loc[a.index,[f'{mark}_PBS_rep{i}' for i in [1,2]]].to_numpy();a[mark]=(np.log2(t+pc)-np.log2(b+pc)).mean(1) if not independent else np.log2((t[:,0]+pc)/(b[:,0]+pc));a[mark+'base']=np.log2(b+pc).mean(1) if not independent else np.log2(b[:,1]+pc)
    strata=[('all',a)] + [(str(i+1),a[a.q==i]) for i in range(4)] if not independent else [('all',a)]+[(str(i+1),a.loc[pd.qcut(cpm.loc[a.index,'Kpy_PBS_rep2'],4,labels=False)==i]) for i in range(4)]
    for lab,z in strata:
     v=z[marks+[fc]+[x+'base' for x in marks]+['rb']].apply(rankdata); P=np.linalg.pinv(v.corr().to_numpy()); rho=-P[:3,3]/np.sqrt(P.diagonal()[:3]*P[3,3]);rows.append([acc,norm,pc,independent,lab,len(z),*rho])
     if norm=='CPM' and pc==1 and lab!='all':
      # fixed-rank residuals, paired genomic blocks across strata; save sufficient sums per block
      c=[x for x in v.columns if x not in ['Kpy',fc]]; X=np.column_stack([np.ones(len(v)),v[c]]);res=v[['Kpy',fc]].to_numpy()-X@np.linalg.lstsq(X,v[['Kpy',fc]],rcond=None)[0]; x,y=res.T; b=z.seqnames.astype(str)+':'+(z.start//5000000).astype(str); s=pd.DataFrame({'block':b,'xx':x*x,'yy':y*y,'xy':x*y}).groupby('block').sum();boot.append((acc,independent,lab,s))
pd.DataFrame(rows,columns=['GEO','norm','pc','independent_baseline','quartile','n',*marks]).to_csv(out/'strata.csv',index=False)
rr=[]
for acc in ['GSE315215','GSE295252']:
 for indep in [False,True]:
  S=[s for a,i,l,s in boot if a==acc and i==indep]; idx=S[0].index.union(S[-1].index); B=len(idx); x=S[0].reindex(idx,fill_value=0).to_numpy(); y=S[-1].reindex(idx,fill_value=0).to_numpy(); w=rng.multinomial(B,np.ones(B)/B,size=2000); u=w@x;v=w@y; delta=v[:,2]/np.sqrt(v[:,0]*v[:,1])-u[:,2]/np.sqrt(u[:,0]*u[:,1]);rr.append([acc,indep,*np.quantile(delta,[.025,.5,.975])])
pd.DataFrame(rr,columns=['GEO','independent_baseline','lo','median','hi']).to_csv(out/'quartile_contrast.csv',index=False)
print(pd.read_csv(out/'region.csv').to_string(index=False));print(pd.read_csv(out/'strata.csv').query("norm=='CPM' and pc==1").to_string(index=False));print(pd.read_csv(out/'quartile_contrast.csv').to_string(index=False))
