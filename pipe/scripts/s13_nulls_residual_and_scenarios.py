"""Residual-resampling nulls and 16 recalibrated generator scenarios.
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
exec(open(ROOT/'scripts'/'kpy_core.py').read())
import time; t0=time.time()
obs_basic,obs_full=partial_counts(cnt[klibs],totals=tot[klibs])
print('observed via fast path: basic %.4f full %.4f'%(obs_basic,obs_full))
Xg=np.column_stack([np.ones(n),rankdata(q[cs].to_numpy(),axis=0)])
gres=lambda v: (lambda r: r-Xg@np.linalg.lstsq(Xg,r,rcond=None)[0])(rankdata(v))
def stats_L(O1,O2,P1,P2):
    return dict(PBS_pair=spearmanr(P1,P2)[0],index_share=spearmanr(O1-O2,P1-P2)[0],matched_raw=spearmanr(O1-P1,O2-P2)[0],
                matched_adj=np.corrcoef(gres(O1-P1),gres(O2-P2))[0,1],crossed_raw=spearmanr(O1-P2,O2-P1)[0],
                indexdiff_vs_CpG=spearmanr(((O1-O2)+(P1-P2))/2,q.CpG_OE_all.values)[0])
Lobs=[np.log2(cnt[l].values/tot[l]*1e6+1) for l in klibs]
obs_stats=stats_L(*Lobs)
# ---------- (1) residual circular-shift null: keep covariate-explained part, shift residuals of all four libraries jointly along each chromosome
Xr=np.c_[np.ones(n),rankdata(q[extra+['Kla','Kac','Klabase','Kacbase','oxbase']].to_numpy(),axis=0)]
Lm=np.column_stack(Lobs); beta=np.linalg.lstsq(Xr,Lm,rcond=None)[0]; fitted=Xr@beta; E=Lm-fitted
order=np.lexsort((q.start.values,q.seqnames.values)); chrom=q.seqnames.values[order]
blocks=[np.where(chrom==c)[0] for c in pd.unique(chrom)]
rng=np.random.default_rng(20261219)
def shift_idx():
    p=np.empty(n,int)
    for bk in blocks:
        s_=rng.integers(1,len(bk)) if len(bk)>1 else 0; p[order[bk]]=order[np.roll(bk,s_)]
    return p
rows=[]; srow=[]
for mode in ['chromosome circular shift','gene-wise permutation']:
    for r in range(1000):
        p=shift_idx() if mode.startswith('chrom') else rng.permutation(n)
        Ls=fitted+E[p]; ba,fu=partial_from_logcpm(*Ls.T); rows.append([mode,r,ba,fu])
        if r<100: srow.append(dict(null=mode,rep=r,**stats_L(*Ls.T)))
RB=pd.DataFrame(rows,columns=['null','rep','basic','fully_adjusted']); RB.to_csv('residual_shift_null_replicates.csv',index=False)
print('residual null done %.0f s'%(time.time()-t0))
# ---------- (2) sixteen calibrated generator scenarios, 500 each
sd0,cf0,cr0=REF['sd'],REF['cf'],REF['cr']
scen={'reference (calibrated)':{},
 'lower noise':dict(sd=sd0-0.1),'higher noise':dict(sd=sd0+0.1),
 'weaker index effect (x0.6)':dict(cf=cf0*0.6,cr=cr0*0.6),'stronger index effect (x1.6)':dict(cf=cf0*1.6,cr=cr0*1.6),
 'stronger compositional shift (50% loss)':dict(shift=0.5),'shift at CpG-rich promoters':dict(shift_set='cpg'),
 'library-specific spatial noise, 1 Mb':dict(sd=sd0-0.05,block_sd=0.2,block_mb=1),
 'library-specific spatial noise, 5 Mb':dict(sd=sd0-0.05,block_sd=0.2,block_mb=5),
 'index-specific efficiency field, 1 Mb':dict(lib_field_sd=0.2,lib_field_mb=1),
 'index-specific efficiency field, 5 Mb':dict(lib_field_sd=0.2,lib_field_mb=5),
 'index effect only in PBS libraries':dict(batch_mode='pbs_only'),
 'cross-reactivity, 10% of signal':dict(contam=0.1),'cross-reactivity, 20% of signal':dict(contam=0.2),'cross-reactivity, 30% of signal':dict(contam=0.3),
 'combined worst case':dict(sd=sd0+0.1,cf=cf0*1.6,cr=cr0*1.6,shift=0.5,block_sd=0.2,lib_field_sd=0.2,lib_field_mb=5,batch_mode='pbs_only',contam=0.3)}
def kw(name): d=dict(REF); d.update(scen[name]); return d
rows=[]; srow2=[]
for name in scen:
    for r in range(500):
        C=sim2(rng,**kw(name)); ba,fu=partial_counts(C); rows.append([name,r,ba,fu])
        if r<50:
            L=[np.log2(C[l].values/C[l].sum()*1e6+1) for l in klibs]; srow2.append(dict(null=name,rep=r,**stats_L(*L)))
NS=pd.DataFrame(rows,columns=['scenario','rep','basic','fully_adjusted']); NS.to_csv('null_simulation_recalibrated_replicates.csv',index=False)
print('generator nulls done %.0f s'%(time.time()-t0))
def summarize(df,key,label):
    out=[]
    for name,g in df.groupby(key,sort=False):
        for mdl,ob in [('basic',obs_basic),('fully_adjusted',obs_full)]:
            v=g[mdl].values
            out.append([label,name,mdl,len(v),ob,np.median(v),np.quantile(v,.025),np.quantile(v,.975),np.quantile(v,.005),np.quantile(v,.995),v.min(),v.max(),
                        np.mean(np.abs(v)>=abs(ob)),(np.sum(v<=ob)+1)/(len(v)+1)])
    return out
SUM=pd.DataFrame(summarize(RB,'null','residual resampling')+summarize(NS,'scenario','calibrated generator'),
    columns=['family','scenario','model','n_sim','observed','median','q2.5','q97.5','q0.5','q99.5','min','max','frac_abs_ge_observed','P_MC_one_sided'])
SUM.to_csv('null_simulation_recalibrated_summary.csv',index=False)
ST=pd.DataFrame(srow+srow2); stm=ST.groupby('null',sort=False).median(numeric_only=True).drop(columns='rep')
stm.loc['observed']=pd.Series(obs_stats); stm.to_csv('null_structure_by_scenario.csv')
pd.set_option('display.width',260); pd.set_option('display.max_colwidth',42)
print(SUM[SUM.model=='fully_adjusted'][['family','scenario','median','q0.5','min','max','frac_abs_ge_observed','P_MC_one_sided']].round(4).to_string(index=False))
print(SUM[SUM.model=='basic'][['scenario','median','q2.5','q97.5','min']].round(3).to_string(index=False))
print(stm.round(3).to_string())
print('total %.0f s'%(time.time()-t0))

