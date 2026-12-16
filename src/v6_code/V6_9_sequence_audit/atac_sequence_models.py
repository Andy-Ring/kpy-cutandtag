from pathlib import Path
import argparse,numpy as np,pandas as pd,pyBigWig,subprocess
from scipy.stats import rankdata
p=argparse.ArgumentParser();p.add_argument('--matrix',type=Path,required=True);p.add_argument('--attributes',type=Path,required=True);p.add_argument('--sequence-dir',type=Path,required=True);p.add_argument('--bigwig',type=Path,required=True);p.add_argument('--peaks',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
z=pd.read_csv(a.matrix); d=pd.read_csv(a.sequence_dir/'promoter_interval_sequence.csv'); rep=pd.read_csv(a.sequence_dir/'gene_sequence_covariates.csv'); bw=pyBigWig.open(str(a.bigwig)); chroms=bw.chroms(); vals=[]
for r in d.itertuples(index=False):
 if r.seqnames not in chroms or r.end>chroms[r.seqnames]:vals.append((np.nan,np.nan));continue
 ints=bw.intervals(r.seqnames,r.start-1,r.end) or [];L=r.end-r.start+1
 pairs=[(min(r.end,j)-max(r.start-1,i),v) for i,j,v in ints if np.isfinite(v) and min(r.end,j)>max(r.start-1,i)];n=sum(n for n,v in pairs)
 vals.append((sum(n*v for n,v in pairs)/L,n/L))
bw.close(); d[['ATAC_mean','ATAC_covered']]=vals
# BED is 0-based half-open; merge called peaks before computing fraction of promoter bases covered.
peaks=a.out/'ATAC_peaks_merged.bed';bed=a.out/'promoter_intervals.bed';covfile=a.out/'ATAC_peak_coverage.tsv'
with peaks.open('w') as f:subprocess.run(f'zcat {a.peaks.resolve()} | bedtools sort -i - | bedtools merge -i -',shell=True,stdout=f,check=True)
d.assign(start0=d.start-1,idx=np.arange(len(d)))[['seqnames','start0','end','idx']].to_csv(bed,sep='\t',header=False,index=False)
with covfile.open('w') as f:subprocess.run(['bedtools','coverage','-a',str(bed),'-b',str(peaks)],stdout=f,check=True)
cov=pd.read_csv(covfile,sep='\t',header=None);assert len(cov)==len(d) and (cov[3]==np.arange(len(d))).all();d['ATAC_peak_fraction']=cov[7];d.to_csv(a.out/'ATAC_interval_covariates.csv',index=False)
rep=rep.merge(d[['SYMBOL','seqnames','start','end','ATAC_mean','ATAC_covered','ATAC_peak_fraction']],on=['SYMBOL','seqnames','start','end'],how='left',validate='one_to_one');agg=d.groupby('SYMBOL')[['ATAC_mean','ATAC_peak_fraction','ATAC_covered']].mean().add_suffix('_all');rep=rep.merge(agg,on='SYMBOL',how='left',validate='one_to_one');rep.to_csv(a.out/'gene_sequence_ATAC.csv',index=False);print('ATAC mapped',rep.ATAC_mean.notna().sum(),flush=True)
a0=pd.read_csv(a.attributes);extra=['gene_span','promoter_records','protein_coding']+[c for c in a0 if c.startswith('HALLMARK_')];a0['protein_coding']=(a0.biotype=='protein_coding').astype(int); z=z.merge(a0.drop(columns=['seqnames','promoter_records']),on='SYMBOL',validate='one_to_one').merge(rep.drop(columns=['seqnames','start','end']),on='SYMBOL',validate='one_to_one');marks=['Kpy','Kla','Kac'];out=[];weights={}
def fit(q,x,y,cov):
 V=q[[x,y]+cov].apply(rankdata).to_numpy();X=np.column_stack([np.ones(len(q)),V[:,2:]]);r=V[:,:2]-X@np.linalg.lstsq(X,V[:,:2],rcond=None)[0];x,y=r.T;v=np.column_stack([np.ones(len(q)),x,y,x*x,y*y,x*y]);b=q.groupby([q.seqnames,q.start//5000000],sort=False).indices;B=len(b);S=np.stack([v[k].sum(0) for k in b.values()]);
 if B not in weights:weights[B]=np.random.default_rng(431).multinomial(B,np.ones(B)/B,size=2000)
 n,x1,y1,xx,yy,xy=(weights[B]@S).T;rr=(xy-x1*y1/n)/np.sqrt((xx-x1*x1/n)*(yy-y1*y1/n));return [np.corrcoef(r.T)[0,1],*np.quantile(rr,[.025,.975])]
for s in ['ox','dg']:
 for k in marks:
  for contrast in ['mean','11','12','21','22']:
   # All marks for pooled model; Kpy/Kac library-level comparisons under both baseline specs.
   if contrast!='mean' and (s!='ox' or k=='Kla'):continue
   x=k if contrast=='mean' else k+contrast
   for baseline in (['mean'] if contrast=='mean' else ['shared','separate']):
    b='' if contrast=='mean' else (contrast[1] if baseline=='shared' else str(3-int(contrast[1])))
    cov=[j+('' if contrast=='mean' else contrast) for j in marks if j!=k]+[j+'base'+b for j in marks]+[s+'base']+extra
    seq=['GC','CpG_OE','islandlike_fraction'];seqall=['GC_all','CpG_OE_all','islandlike_all'];atac=['ATAC_mean','ATAC_peak_fraction'];atacall=['ATAC_mean_all','ATAC_peak_fraction_all'];q=z.dropna(subset=[x,s]+cov+seq+seqall+atac+atacall)
    for mode,c in [('attributes',cov),('representative_sequence',cov+seq),('all_promoter_sequence',cov+seqall),('representative_sequence_ATAC',cov+seq+atac),('all_promoter_sequence_ATAC',cov+seqall+atacall)]:out.append([s,k,contrast,baseline,mode,len(q),*fit(q,x,s,c)])
   pd.DataFrame(out,columns=['RNA','mark','contrast','baseline','model','n','rho','ci_low','ci_high']).to_csv(a.out/'sequence_ATAC_models.csv',index=False)
print(pd.read_csv(a.out/'sequence_ATAC_models.csv').query("contrast=='mean'").round(4).to_string(index=False),flush=True)
