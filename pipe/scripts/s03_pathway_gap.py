"""Pathway gaps with chromosome-shift references (pathway_gap_shift_null.csv, pathway_effect_spread.csv).
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
import numpy as np, pandas as pd, scipy.sparse as sp, os
from scipy.stats import rankdata, spearmanr
R=str(INPUTS/'work')+'/'
z0=pd.read_csv(R+'Kpy_V6_9_diagnostics/unified_spatial_matrix.csv')
seq=pd.read_csv(R+'Kpy_V6_9_sequence_audit/gene_sequence_ATAC.csv')
at=pd.read_csv(R+'Kpy_V6_9_controls/gene_annotations.csv'); at['protein_coding']=(at.biotype=='protein_coding').astype(int)
z=z0.merge(seq.drop(columns=['seqnames','start','end']),on='SYMBOL',validate='one_to_one').merge(at.drop(columns=['seqnames','promoter_records']),on='SYMBOL',validate='one_to_one')
marks=['Kpy','Kla','Kac']; base=[m+'base' for m in marks]
cs=['GC_all','CpG_OE_all','islandlike_all','ATAC_mean_all','ATAC_peak_fraction_all','gene_span','promoter_records','protein_coding']
z=z.dropna(subset=base+cs+marks).reset_index(drop=True); n=len(z); print('complete-case genes',n)
raw=np.column_stack([np.log2((z[[m+'_Oxamate_rep1',m+'_Oxamate_rep2']].mean(axis=1)+.1)/(z[[m+'_PBS_rep1',m+'_PBS_rep2']].mean(axis=1)+.1)) for m in marks])
y=rankdata(raw,axis=0); models={'unadjusted':y}
for name,c in [('baseline',base),('sequence_ATAC',cs),('baseline_sequence_ATAC',base+cs)]:
    X=np.column_stack([np.ones(n),rankdata(z[c].to_numpy(),axis=0)]); models[name]=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
idx={g:i for i,g in enumerate(z.SYMBOL)}
gmt={'Hallmark':'h.all.v2024.1.Hs.symbols.gmt','GO':'c5.go.bp.v2024.1.Hs.symbols.gmt','Reactome':'c2.cp.reactome.v2024.1.Hs.symbols.gmt'}
M={}
for col,f in gmt.items():
    rows=[];cols=[];t=0
    for line in open(R+'files/'+f):
        x=line.rstrip('\n').split('\t'); ids=sorted({idx[g] for g in x[2:] if g in idx})
        if 10<=len(ids)<=500 and len(ids)<n: rows+= [t]*len(ids); cols+=ids; t+=1
    M[col]=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(t,n))
def eff(Mc,rr):
    k=np.asarray(Mc.sum(1)).ravel()[:,None]; return 2*(Mc@rr-k*(k+1)/2)/(k*(n-k))-1
# order for chromosome-wise circular shift
order=np.lexsort((z.start.values,z.seqnames.values)); chrom=z.seqnames.values[order]
blocks=[np.where(chrom==c)[0] for c in pd.unique(chrom)]
rng=np.random.default_rng(20261213); B=1000
def shift_perm():
    p=np.empty(n,int)
    for b in blocks:
        s=rng.integers(1,len(b)) if len(b)>1 else 0; p[order[b]]=order[np.roll(b,s)]
    return p
perms=[shift_perm() for _ in range(B)]
out=[];sds=[]
for col,Mc in M.items():
    for mod,yy in models.items():
        rr=rankdata(yy,axis=0); E=eff(Mc,rr)
        kk=spearmanr(E[:,0],E[:,1]).statistic; kc=spearmanr(E[:,0],E[:,2]).statistic; lc=spearmanr(E[:,1],E[:,2]).statistic
        rkla=rankdata(E[:,1]); rkac=rankdata(E[:,2])
        nk=[];nc=[]
        for p in perms:
            e0=rankdata(eff(Mc,rr[p,0:1]).ravel())
            nk.append(np.corrcoef(e0,rkla)[0,1]); nc.append(np.corrcoef(e0,rkac)[0,1])
        nk=np.array(nk);nc=np.array(nc);gap=kk-kc;ng=nk-nc
        out.append(dict(collection=col,model=mod,n_terms=Mc.shape[0],Kpy_Kla=kk,Kpy_Kac=kc,Kla_Kac=lc,gap=gap,
            null_KpyKla_q975=np.quantile(nk,.975),P_KpyKla=(1+(nk>=kk).sum())/(B+1),
            null_gap_q975=np.quantile(ng,.975),null_gap_q95=np.quantile(ng,.95),P_gap=(1+(ng>=gap).sum())/(B+1),exceed_gap=int((ng>=gap).sum())))
        sds.append(dict(collection=col,model=mod,**{m+'_SD':E[:,i].std() for i,m in enumerate(marks)}))
pg=pd.DataFrame(out); sdt=pd.DataFrame(sds)
pd.set_option('display.width',220)
print(pg.round(4).to_string(index=False)); print(sdt.round(4).to_string(index=False))
pg.to_csv('pathway_gap_shift_null.csv',index=False); sdt.to_csv('pathway_effect_spread.csv',index=False)
# Benjamini-Hochberg across the 12 exploratory gap comparisons
pg=pd.read_csv('pathway_gap_shift_null.csv')
p=pg.P_gap.values; o=np.argsort(p); m=len(p); q=np.empty(m); q[o]=np.minimum.accumulate((p[o]*m/np.arange(1,m+1))[::-1])[::-1]
pg['q_gap_BH']=np.minimum(q,1); pg.to_csv('pathway_gap_shift_null.csv',index=False)

