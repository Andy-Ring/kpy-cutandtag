"""Library-pair agreement for three marks and cross-pair similarity.
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
exec(open(ROOT/'scripts'/'kpy_core.py').read())
import time
import scipy.sparse as spm
import scipy.sparse as spm
seq=pd.read_csv(R+'Kpy_V6_9_sequence_audit/gene_sequence_ATAC.csv')
at=pd.read_csv(R+'Kpy_V6_9_controls/gene_annotations.csv'); at['protein_coding']=(at.biotype=='protein_coding').astype(int)
z0=pd.read_csv(R+'Kpy_V6_9_diagnostics/unified_spatial_matrix.csv')
cs=['GC_all','CpG_OE_all','islandlike_all','ATAC_mean_all','ATAC_peak_fraction_all','gene_span','promoter_records','protein_coding']
gA=z0[z0.coordinate_eligible].merge(seq.drop(columns=['seqnames','start','end']),on='SYMBOL').merge(at.drop(columns=['seqnames','promoter_records']),on='SYMBOL').dropna(subset=cs).reset_index(drop=True)
universes={'coordinate-eligible complete-case':gA,'primary RNA-matched set':gA[gA.SYMBOL.isin(set(genes))].reset_index(drop=True)}
gmt={'Hallmark':'h.all.v2024.1.Hs.symbols.gmt','GO BP':'c5.go.bp.v2024.1.Hs.symbols.gmt','Reactome':'c2.cp.reactome.v2024.1.Hs.symbols.gmt'}
def boot_setup(g):
    bins=(g.seqnames+':'+(g.start//5_000_000).astype(str)).values; ub,binid=np.unique(bins,return_inverse=True); return binid,len(ub)
def boot_corr(a,b,binid,nb,NB=2000,seed=7):
    rng=np.random.default_rng(seed)
    ra=rankdata(a); rb=rankdata(b); ra=ra-ra.mean(); rb=rb-rb.mean()
    sab=np.bincount(binid,ra*rb,nb); saa=np.bincount(binid,ra*ra,nb); sbb=np.bincount(binid,rb*rb,nb); sa=np.bincount(binid,ra,nb); sb=np.bincount(binid,rb,nb); cn=np.bincount(binid,None,nb)
    est=sab.sum()/np.sqrt(saa.sum()*sbb.sum())
    W=np.stack([np.bincount(rng.integers(0,nb,nb),minlength=nb) for _ in range(NB)])
    m=W@cn; ma=(W@sa)/m; mb=(W@sb)/m
    bs=((W@sab)-m*ma*mb)/np.sqrt(((W@saa)-m*ma*ma)*((W@sbb)-m*mb*mb))
    return est,*np.quantile(bs,[.025,.975])
rows=[]; prow=[]
for uname,g in universes.items():
    N=len(g); binid,nb=boot_setup(g)
    X=np.column_stack([np.ones(N),rankdata(g[cs].to_numpy(),axis=0)])
    resid=lambda v: (lambda r: r-X@np.linalg.lstsq(X,r,rcond=None)[0])(rankdata(v))
    idx={s:i for i,s in enumerate(g.SYMBOL)}
    M={}
    for col,f in gmt.items():
        rr=[];cc=[];t=0
        for line in open(R+'files/'+f):
            x=line.rstrip('\n').split('\t'); ids=sorted({idx[s] for s in x[2:] if s in idx})
            if 10<=len(ids)<=500: rr+=[t]*len(ids); cc+=ids; t+=1
        M[col]=spm.csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(t,N))
    def pw(v,Mc):
        r=rankdata(v); k=np.asarray(Mc.sum(1)).ravel(); return 2*(Mc@r-k*(k+1)/2)/(k*(N-k))-1
    for m in ['Kpy','Kla','Kac']:
        Lg={c:np.log2(g[f'{m}_{c}'].values+1) for c in ['Oxamate_rep1','Oxamate_rep2','PBS_rep1','PBS_rep2']}
        O1,O2,P1,P2=Lg['Oxamate_rep1'],Lg['Oxamate_rep2'],Lg['PBS_rep1'],Lg['PBS_rep2']
        pairs={'PBS libraries P1 vs P2 (abundance)':(P1,P2),'oxamate libraries O1 vs O2 (abundance)':(O1,O2),
               'index-matched responses O1/P1 vs O2/P2':(O1-P1,O2-P2),'crossed responses O1/P2 vs O2/P1':(O1-P2,O2-P1)}
        for lab,(a,b) in pairs.items():
            for adj in ['unadjusted','promoter-adjusted']:
                aa,bb=(a,b) if adj=='unadjusted' else (resid(a),resid(b))
                e=boot_corr(aa,bb,binid,nb); rows.append([uname,N,m,lab,adj,*e])
                if 'responses' in lab:
                    for col,Mc in M.items():
                        ea,eb=pw(aa,Mc),pw(bb,Mc); prow.append([uname,m,lab,adj,col,Mc.shape[0],spearmanr(ea,eb)[0]])
AG=pd.DataFrame(rows,columns=['gene_universe','n_genes','mark','comparison','covariates','rho','ci_low','ci_high'])
PA=pd.DataFrame(prow,columns=['gene_universe','mark','comparison','covariates','collection','n_terms','rho_across_pathways'])
AG.to_csv('library_pair_agreement_genes.csv',index=False); PA.to_csv('library_pair_agreement_pathways.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',60)
print(AG.pivot_table(index=['gene_universe','comparison','covariates'],columns='mark',values='rho').round(3))
print(PA.pivot_table(index=['gene_universe','comparison','covariates','collection'],columns='mark',values='rho_across_pathways').round(3))

g=gA; N=len(g); X=np.column_stack([np.ones(N),rankdata(g[cs].to_numpy(),axis=0)])
resid=lambda v: (lambda r: r-X@np.linalg.lstsq(X,r,rcond=None)[0])(rankdata(v))
idx={s:i for i,s in enumerate(g.SYMBOL)}; M={}
for col,f in gmt.items():
    rr=[];cc=[];t=0
    for line in open(R+'files/'+f):
        x=line.rstrip('\n').split('\t'); ids=sorted({idx[s] for s in x[2:] if s in idx})
        if 10<=len(ids)<=500: rr+=[t]*len(ids); cc+=ids; t+=1
    M[col]=spm.csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(t,N))
def pw(v,Mc):
    r=rankdata(v); k=np.asarray(Mc.sum(1)).ravel(); return 2*(Mc@r-k*(k+1)/2)/(k*(N-k))-1
C={}
for m in ['Kpy','Kla','Kac']:
    Lg={c:np.log2(g[f'{m}_{c}'].values+1) for c in ['Oxamate_rep1','Oxamate_rep2','PBS_rep1','PBS_rep2']}
    C[(m,'1')]=Lg['Oxamate_rep1']-Lg['PBS_rep1']; C[(m,'2')]=Lg['Oxamate_rep2']-Lg['PBS_rep2']
    C[(m,'mean')]=(C[(m,'1')]+C[(m,'2')])/2
rows=[]
for adj in ['unadjusted','promoter-adjusted']:
    f=(lambda v:v) if adj=='unadjusted' else resid
    for other in ['Kla','Kac']:
        for pa,pb,lab in [('1','1','same index pair (O1/P1 with O1/P1)'),('2','2','same index pair (O2/P2 with O2/P2)'),('1','2','different pairs (O1/P1 with O2/P2)'),('2','1','different pairs (O2/P2 with O1/P1)'),('mean','mean','two-library means (as in main text)')]:
            a=f(C[('Kpy',pa)]); b=f(C[(other,pb)])
            r=[adj,'Kpy–'+other,lab,spearmanr(a,b)[0]]
            for col,Mc in M.items(): r.append(spearmanr(pw(a,Mc),pw(b,Mc))[0])
            rows.append(r)
XP=pd.DataFrame(rows,columns=['covariates','marks','library pairing','gene_rho','Hallmark','GO BP','Reactome'])
XP.to_csv('cross_mark_similarity_by_library_pair.csv',index=False)
print(XP.round(3).to_string(index=False))


