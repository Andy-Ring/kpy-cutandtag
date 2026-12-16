from pathlib import Path
import argparse, numpy as np, pandas as pd, tarfile
from scipy.stats import rankdata, spearmanr, hypergeom
from statsmodels.stats.multitest import multipletests
p=argparse.ArgumentParser();p.add_argument('--matrix',type=Path,required=True);p.add_argument('--primary',type=Path,required=True);p.add_argument('--genesets',type=Path,required=True);p.add_argument('--out',type=Path,required=True);args=p.parse_args();out=args.out;out.mkdir(exist_ok=True,parents=True)
a=pd.read_csv(args.matrix,index_col='SYMBOL');marks=['Kpy','Kla','Kac'];rng=np.random.default_rng(51213); rows=[];perm=[]
for tag in ('ox','dg'):
 for cutoff in (0,50):
  z=a[a.baseline>=cutoff].dropna(subset=[tag,tag+'base']).sort_values(['seqnames','start']);cols=marks+[tag]+[m+'base' for m in marks]+[tag+'base'];V=z[cols].apply(rankdata).to_numpy();V=(V-V.mean(0))/V.std(0);W=np.column_stack([np.ones(len(V)),V]);
  def partial(S):
   C=S[...,1:,1:]-S[...,1:,0,None]*S[...,None,0,1:]/S[...,0,0,None,None];P=np.linalg.pinv(C);return -P[...,:3,3]/np.sqrt(np.diagonal(P,axis1=-2,axis2=-1)[...,:3]*P[...,3,3,None])
  obs=partial(W.T@W)
  for mb in (1,5,10):
   groups=z.groupby([z.seqnames,z.start//(mb*1000000)],sort=False).indices;blocks=np.stack([W[g].T@W[g] for g in groups.values()]);B=2000;weights=rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),size=B);sim=partial((weights@blocks.reshape(len(blocks),-1)).reshape(B,9,9));
   for i,j in [(0,1),(0,2),(1,2)]:
    lo,hi=np.quantile(sim[:,i]-sim[:,j],[.025,.975]);rows.append([tag,cutoff,mb,len(z),len(blocks),marks[i]+'-'+marks[j],obs[i]-obs[j],lo,hi])
  for k in marks:
   c=[v for v in marks if v!=k]+[v+'base' for v in marks]+[tag+'base'];v=z[[k,tag]+c].apply(rankdata).to_numpy();X=np.column_stack([np.ones(len(z)),v[:,2:]]);r=v[:,:2]-X@np.linalg.lstsq(X,v[:,:2],rcond=None)[0];x,y=(r/np.linalg.norm(r,axis=0)).T;obs0=x@y;null=np.zeros(1999)
   for g in z.groupby('seqnames',sort=False).indices.values():
    cc=np.fft.ifft(np.conj(np.fft.fft(x[g]))*np.fft.fft(y[g])).real;null+=cc[rng.integers(len(g),size=len(null))]
   exceed=np.sum(abs(null)>=abs(obs0));perm.append([tag,cutoff,k,len(z),obs0,exceed,(1+exceed)/2000])
pd.DataFrame(rows,columns=['RNA','cutoff','block_Mb','n','blocks','contrast','difference','CI_low','CI_high']).to_csv(out/'unified_bootstrap.csv',index=False);pd.DataFrame(perm,columns=['RNA','cutoff','mark','n','rho','exceedances','p_monte_carlo']).to_csv(out/'unified_permutation.csv',index=False)
# Same candidate rule applied to the new common matrix. Crossed pairings are a sensitivity test, not independent replicates.
for ij in ['11','22','12','21']:
 b=ij[1];cols=['Kla'+ij,'Kac'+ij]+[m+'base'+b for m in marks];v=a[cols+['Kpy'+ij]].apply(rankdata);X=np.column_stack([np.ones(len(v)),v[cols]]);r=v['Kpy'+ij]-X@np.linalg.lstsq(X,v['Kpy'+ij],rcond=None)[0];a['resid'+ij]=r/r.std()
z=a.dropna(subset=['ox','dg','oxbase','dgbase']).copy();z=z[(z.baseline>=50)&(z.oxbase>0)&(z.dgbase>0)];s=np.sign(z.Kpy11);base=(s!=0)&(s==-np.sign(z.ox))&(s==-np.sign(z.dg));z['indexed_candidate']=base & (s==np.sign(z.Kpy22))&(s==np.sign(z.resid11))&(s==np.sign(z.resid22));z['all_four_candidate']=z.indexed_candidate & (s==np.sign(z.Kpy12)) & (s==np.sign(z.Kpy21)) & (s==np.sign(z.resid12)) & (s==np.sign(z.resid21));z['score']=np.minimum(abs(z.resid11),abs(z.resid22));z['discovery_sign']=s;z.to_csv(out/'candidate_universe.csv');z[z.indexed_candidate].sort_values('score',ascending=False).to_csv(out/'unified_candidates.csv');print('eligible/candidates/all4',len(z),z.indexed_candidate.sum(),z.all_four_candidate.sum(),flush=True)
# Recover independent perturbation contrasts using original assay-level definitions.
def effect(d,k,t,raw=False):
 d=d[k+t].astype(float); d=d.loc[d.sum(axis=1)>0]
 if raw:
  pos=d.loc[(d>0).all(axis=1)];sf=pos.div(np.exp(np.log(pos).mean(axis=1)),axis=0).median();d=d/sf
 l=np.log2(d+(.5 if raw else .1));return l[k].mean(axis=1)-l[t].mean(axis=1)
p=args.primary;m=pd.read_csv(p/'GSE309350_Processed_TPM.csv.gz');ids=m[['ID','Gene.name']].dropna().copy();ids['ID']=ids.ID.str.split('.').str[0];assert ids.groupby('ID')['Gene.name'].nunique().max()==1;mp=ids.drop_duplicates('ID').set_index('ID')['Gene.name'];d=pd.read_csv(p/'GSE250424_Raw_gene_counts_matrix.txt.gz',sep='\t',index_col=0);d.index=d.index.str.split('.').str[0];d['symbol']=d.index.map(mp);d=d.groupby('symbol').sum(numeric_only=True)
e={};e['EP250']=effect(d,[f'EP300_siRNA_{i}' for i in range(1,6)],[f'NT_siRNA_{i}' for i in range(1,6)],True)
d=pd.read_csv(p/'GSE105951_gene_counts.txt.gz',sep='\t',index_col=0).groupby(level=0).sum();ctr=['PD78.RNA.p300KD_control.R1','PD75.RNA.p300KD_control.R2'];ks=[[f'PD78.RNA.p300KD_shRNA{i}.R1',f'PD75.RNA.p300KD_shRNA{i}.R2'] for i in (1,2)];es=[effect(d,k,ctr,True) for k in ks];e['EP105']=pd.concat(es,axis=1).mean(axis=1);e['EP105_sh1'],e['EP105_sh2']=es
with tarfile.open(p/'GSE158833_RAW.tar') as tar:
 d=pd.concat([pd.read_csv(tar.extractfile(f),compression='gzip',sep='\t',header=None,index_col=0).groupby(level=0).sum()[1].rename(f.name.split('_Sample_')[1].split('_FPKM')[0].split('_',1)[1]) for f in tar if f.isfile()],axis=1)
ss=[]
for line in ['Karpas422','OCILy1','HBL1']:
 for i in (1,2):
  t=effect(d,[f'{line}_shSIRT3_{i}_R{j}' for j in (1,2,3)],[f'{line}_shCTRL_R{j}' for j in (1,2,3)]);ss.append(t);e[f'SIRT158_{line}_{i}']=t
e['SIRT158']=pd.concat(ss,axis=1).mean(axis=1);d=m.dropna(subset=['Gene.name']).groupby('Gene.name').sum(numeric_only=True);k=[f'S3.BR{i}' for i in (1,2,3)];t=[f'N2.BR{i}' for i in (1,2,3)];e['SIRT309']=effect(d,k,t+[f'N1.BR{i}' for i in (1,2,3)]);e['SIRT309_batchB']=effect(d,k,t)
E=pd.DataFrame(e);E.to_csv(out/'external_effects.csv');z=z.join(E);z['abs_ox']=abs(z.ox);z['abs_dg']=abs(z.dg);primary=['EP250','EP105','SIRT158','SIRT309'];rows=[];rng=np.random.default_rng(71213)
# Fixed prediction (EP+/SIRT-) is different from historical phase VI's discovery-sign-dependent rule.
# Evaluate both explicitly, never compare hits across different rules; match discovery sign for signed rule.
for rule in ('fixed','discovery_signed'):
 for name,cols in [('primary',primary),('strict',list(E.columns))]:
  h=z.dropna(subset=cols).copy();sg=np.ones(len(h)) if rule=='fixed' else h.discovery_sign;h['hit']=np.logical_and.reduce([h[n]*sg*(1 if n.startswith('EP') else -1)>0 for n in cols]);
  for flag in ('indexed_candidate','all_four_candidate'):
   for match in ('unmatched','baseline','baseline_RNA'):
    strata=pd.Series('all',index=h.index);variables=[] if match=='unmatched' else ['baseline','oxbase','dgbase'] if match=='baseline' else ['baseline','oxbase','dgbase','abs_ox','abs_dg'];
    for v in variables:strata=strata+'_'+pd.qcut(h[v],4 if match=='baseline' else 2,labels=False,duplicates='drop').astype(str)
    if rule=='discovery_signed':strata=strata+'_'+h.discovery_sign.astype(str)
    sim=np.zeros(20000,dtype=int);expected=0.;used=observed=dropped=0
    for _,g in h.groupby(strata):
     C=g[g[flag]];B=g[~g[flag]];n=len(C);N=len(B);H=int(B.hit.sum());
     if not n:continue
     if n>N:dropped+=n;continue
     sim+=rng.hypergeometric(H,N-H,n,size=len(sim));expected+=n*H/N;used+=n;observed+=int(C.hit.sum())
    rows.append([rule,name,flag,match,len(h),int(h[flag].sum()),used,dropped,observed,expected,*np.quantile(sim,[.025,.975]),(1+(sim>=observed).sum())/(len(sim)+1)])
r=pd.DataFrame(rows,columns=['rule','model','candidate_rule','matching','eligible','total_candidates','used','dropped','observed','expected','null_low','null_high','p_enrichment']);r.to_csv(out/'unified_external_background.csv',index=False);print(r.round(4).to_string(index=False),flush=True)
U=set(z.index);C=set(z.index[z.indexed_candidate]);rows=[]
for lib,fn in [('GO_BP','c5.go.bp.v2024.1.Hs.symbols.txt'),('Reactome','c2.cp.reactome.v2024.1.Hs.symbols.txt')]:
 for line in (args.genesets/fn).read_text().splitlines():
  t=line.split('\t');g=set(t[2:])&U;n=len(g)
  if not 10<=n<=500:continue
  k=len(g&C);rows.append([lib,t[0],len(U),len(C),n,k,hypergeom.sf(k-1,len(U),n,len(C))])
r=pd.DataFrame(rows,columns=['library','term','universe','candidates','set_size','overlap','p']);r['q_global']=multipletests(r.p,method='fdr_bh')[1];r.sort_values('p').to_csv(out/'unified_ORA.csv',index=False);print('ORA',len(r),sum(r.q_global<.05),flush=True)
