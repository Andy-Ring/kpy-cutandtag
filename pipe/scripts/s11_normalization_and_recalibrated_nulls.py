"""Normalization matrix, generator recalibration, recalibrated nulls for normalization specifications, positive-control scan.
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
exec(open(ROOT/'scripts'/'kpy_core.py').read())
import time
def build(scal,pc,resp,basel):
    d=q.drop(columns=[c for c in q if c.startswith(('Kpybase','Klabase','Kacbase'))]).copy(); bcols=[]
    for m in ['Kpy','Kla','Kac']:
        lv={k:np.log2(cnt[f'{m}_{k}'].values/eff[(scal,m)][f'{m}_{k}']*1e6+pc) for k in ['Oxamate_rep1','Oxamate_rep2','PBS_rep1','PBS_rep2']}
        O1,O2,P1,P2=lv['Oxamate_rep1'],lv['Oxamate_rep2'],lv['PBS_rep1'],lv['PBS_rep2']
        if resp=='mean':
            K=(O1+O2-P1-P2)/2; B=[(P1+P2)/2] if basel=='shared' else [P1,P2]
        elif resp=='O1/P1': K=O1-P1; B=[P1] if basel=='shared' else [P2]
        else: K=O2-P2; B=[P2] if basel=='shared' else [P1]
        d[m]=K
        for i,v in enumerate(B): d[f'{m}base_s{i}']=v; bcols.append(f'{m}base_s{i}')
    return d,bcols
rows=[]
for scal in ['CPM','median-ratio','TMM']:
    for pc in [0.1,1,5]:
        for resp in ['mean','O1/P1','O2/P2']:
            for basel in ['shared','separate']:
                d,bcols=build(scal,pc,resp,basel)
                bas=['Kla','Kac']+bcols+['oxbase']
                for model,cov in [('basic',bas),('fully adjusted',bas+extra)]:
                    rows.append([scal,pc,resp,basel,model,len(d),*fit(d,'Kpy','ox',cov)])
nm=pd.DataFrame(rows,columns=['scaling','pseudocount','response','baseline','model','n','rho','ci_low','ci_high'])
nm['baseline_definition']=np.where(nm.response=='mean',np.where(nm.baseline=='shared','mean of P1 and P2','P1 and P2 as two covariates'),
                                   np.where(nm.baseline=='shared','PBS library in the contrast','other PBS library'))
nm.to_csv('normalization_sensitivity_matrix.csv',index=False)
g=lambda **k: nm.query(' and '.join(f'{a}=={v!r}' for a,v in k.items()))
print('primary reproduced: %.6f'%g(scaling='CPM',pseudocount=1,response='mean',baseline='shared',model='fully adjusted').rho.item())
print(g(scaling='CPM',pseudocount=1,model='fully adjusted')[['response','baseline','rho','ci_low','ci_high']].round(4).to_string(index=False))
print(g(scaling='CPM',pseudocount=1,model='basic')[['response','baseline','rho']].round(4).to_string(index=False))
pd.set_option('display.width',200)
for k in ['response','baseline','scaling','pseudocount']: print(nm.groupby(['model',k]).rho.agg(['min','max']).round(4))
print(nm.groupby(['model','response','baseline']).rho.agg(['min','max']).round(4))
print('all negative:',(nm.rho<0).all(),' | CI upper < 0:',(nm.ci_high<0).sum(),'of',len(nm))
fa=nm[nm.model=='fully adjusted']; print('fully adjusted overall %.4f to %.4f'%(fa.rho.min(),fa.rho.max()))

import time
from scipy.stats import spearmanr
n=len(q)
klibs=['Kpy_Oxamate_rep1','Kpy_Oxamate_rep2','Kpy_PBS_rep1','Kpy_PBS_rep2']
qc=pd.read_csv(R+'Kpy_V6_9_sequence_audit/library_depth_promoter_QC.csv').set_index('label')
depth=qc.loc[klibs,'promoter_count_sum'].values*(n/20432)
Lreal={l:np.log2(q[l].values+1) for l in klibs}
real_batch=((Lreal['Kpy_Oxamate_rep1']-Lreal['Kpy_Oxamate_rep2'])+(Lreal['Kpy_PBS_rep1']-Lreal['Kpy_PBS_rep2']))/2
covcols=['Kpybase','Klabase','Kacbase','oxbase']+extra
Xc=np.c_[np.ones(n),rankdata(q[covcols].to_numpy(),axis=0)]
def covfit(v): f=Xc@np.linalg.lstsq(Xc,v,rcond=None)[0]; return f,v-f
batch_fit,batch_res=covfit(real_batch); treat_fit,_=covfit(q.Kpy.values)
mu=(q['Kpy_PBS_rep1'].values+q['Kpy_PBS_rep2'].values)/2+0.5
hiQ=mu>=np.quantile(mu,0.75)
binid=pd.factorize(q.seqnames+':'+(q.start//1_000_000).astype(str))[0]; nbin=binid.max()+1
def sim_counts(rng,sd=0.3,c=0.5,ts=0.7,shift=0.7,block_sd=0.0,batch_mode='matched',gamma=0.0,rna_rank=None):
    perm=rng.permutation(n); bvec=c*(batch_fit+batch_res[perm])
    t=ts*treat_fit+np.where(hiQ,np.log2(shift),0.0)
    if gamma: t=t+gamma*rna_rank
    C={}
    blk=None
    for k,l in enumerate(klibs):
        isO=k<2; idx1=k in (0,2)
        bb=(bvec/2 if idx1 else -bvec/2) if (batch_mode=='matched' or not isO) else 0.0
        blk=rng.normal(0,block_sd,nbin)[binid] if block_sd>0 else 0.0
        logmean=np.log2(mu)+(t if isO else 0)+bb+blk+rng.normal(0,sd,n)
        lam=2**logmean; lam=lam/lam.sum()*depth[k]; C[l]=rng.poisson(lam).astype(float)
    return pd.DataFrame(C)
def eff_sizes(C,scal):
    N=C.sum()
    if scal=='CPM': return N
    if scal=='median-ratio': return mr_factors(C)
    return tmm_factors(C,N)
# precompute fixed parts per specification
def qr_resid(F): Qm,_=np.linalg.qr(np.c_[np.ones(n),F]); return lambda v: v-Qm@(Qm.T@v)
specs=[]
for scal in ['CPM','median-ratio','TMM']:
    for pc in [0.1,1,5]:
        for resp in ['mean','O1/P1','O2/P2']:
            for basel in ['shared','separate']:
                d,bcols=build(scal,pc,resp,basel)
                kb=[c for c in bcols if c.startswith('Kpybase')]; ob=[c for c in bcols if not c.startswith('Kpybase')]
                for model in ['basic','fully adjusted']:
                    fixed=['Kla','Kac']+ob+['oxbase']+(extra if model=='fully adjusted' else [])
                    # ranks are computed jointly per column, so fixed covariate ranks do not depend on Kpy
                    F=rankdata(d[fixed].to_numpy(),axis=0); res=qr_resid(F)
                    oxr=res(rankdata(d.ox.values))
                    specs.append(dict(scal=scal,pc=pc,resp=resp,basel=basel,model=model,res=res,oxr=oxr,nkb=len(kb)))
print('specs',len(specs))
def spec_K(C,scal,pc,resp,basel,E):
    lv={k:np.log2(C[l].values/E[l]*1e6+pc) for k,l in zip(['O1','O2','P1','P2'],klibs)}
    if resp=='mean': K=(lv['O1']+lv['O2']-lv['P1']-lv['P2'])/2; B=[(lv['P1']+lv['P2'])/2] if basel=='shared' else [lv['P1'],lv['P2']]
    elif resp=='O1/P1': K=lv['O1']-lv['P1']; B=[lv['P1']] if basel=='shared' else [lv['P2']]
    else: K=lv['O2']-lv['P2']; B=[lv['P2']] if basel=='shared' else [lv['P1']]
    return K,B
def partials(C):
    out=[]; E={s:eff_sizes(C,s) for s in ['CPM','median-ratio','TMM']}; cache={}
    for sp in specs:
        key=(sp['scal'],sp['pc'],sp['resp'],sp['basel'])
        if key not in cache: cache[key]=spec_K(C,*key,E[sp['scal']])
        K,B=cache[key]; res=sp['res']
        kr=res(rankdata(K)); Bm=np.column_stack([res(rankdata(b)) for b in B])
        Qb,_=np.linalg.qr(Bm); kr=kr-Qb@(Qb.T@kr); orr=sp['oxr']-Qb@(Qb.T@sp['oxr'])
        out.append(np.dot(kr,orr)/np.sqrt(np.dot(kr,kr)*np.dot(orr,orr)))
    return np.array(out)
# validation: real counts through the fast path reproduce the matrix
Creal=cnt[klibs].copy()
# real CPM uses full-library totals; emulate by passing those totals
def partials_real():
    E={s:eff[(s,'Kpy')] for s in ['CPM','median-ratio','TMM']}; out=[]
    for sp in specs:
        K,B=spec_K(Creal,sp['scal'],sp['pc'],sp['resp'],sp['basel'],E[sp['scal']]); res=sp['res']
        kr=res(rankdata(K)); Bm=np.column_stack([res(rankdata(b)) for b in B]); Qb,_=np.linalg.qr(Bm)
        kr=kr-Qb@(Qb.T@kr); orr=sp['oxr']-Qb@(Qb.T@sp['oxr']); out.append(np.dot(kr,orr)/np.sqrt(np.dot(kr,kr)*np.dot(orr,orr)))
    return np.array(out)
fast=partials_real(); key=pd.DataFrame([{k:sp[k] for k in ['scal','pc','resp','basel','model']} for sp in specs])
chk=key.assign(fast=fast).merge(nm.rename(columns={'scaling':'scal','pseudocount':'pc','response':'resp','baseline':'basel'}),on=['scal','pc','resp','basel','model'])
print('max |fast - matrix|: %.2e'%np.abs(chk.fast-chk.rho).max())
from scipy.optimize import brentq
Xg=np.column_stack([np.ones(n),rankdata(q[cs].to_numpy(),axis=0)])
gres=lambda v: (lambda r: r-Xg@np.linalg.lstsq(Xg,r,rcond=None)[0])(rankdata(v))
def stats(C,tot_override=None):
    L={l:np.log2(C[l].values/(C[l].sum() if tot_override is None else tot_override[l])*1e6+1) for l in klibs}
    O1,O2,P1,P2=[L[l] for l in klibs]
    return dict(PBS_pair=spearmanr(P1,P2)[0], index_share=spearmanr(O1-O2,P1-P2)[0],
                matched_raw=spearmanr(O1-P1,O2-P2)[0], matched_adj=np.corrcoef(gres(O1-P1),gres(O2-P2))[0,1],
                crossed_raw=spearmanr(O1-P2,O2-P1)[0], indexdiff_vs_CpG=spearmanr(((O1-O2)+(P1-P2))/2,q.CpG_OE_all.values)[0],
                PBS_depth_ratio=C[klibs[2]].sum()/C[klibs[3]].sum())
obs=stats(cnt[klibs],tot_override=tot)   # observed, with full-library CPM as in the main analysis
obs['PBS_depth_ratio']=tot[klibs[2]]/tot[klibs[3]]
rna_rank=(rankdata(q.ox.values)-(n+1)/2)/n
import time
from scipy.optimize import minimize
def sim2(rng,sd=0.3,cf=0.5,cr=0.5,ts=0.7,shift=0.7,block_sd=0.0,batch_mode='matched',gamma=0.0,shift_set='hiQ'):
    perm=rng.permutation(n); bvec=cf*batch_fit+cr*batch_res[perm]
    sset=hiQ if shift_set=='hiQ' else (q.CpG_OE_all.values>=np.median(q.CpG_OE_all.values))
    t=ts*treat_fit+np.where(sset,np.log2(shift),0.0)+(gamma*rna_rank if gamma else 0.0)
    C={}
    for k,l in enumerate(klibs):
        isO=k<2; idx1=k in (0,2)
        bb=(bvec/2 if idx1 else -bvec/2) if (batch_mode=='matched' or not isO) else 0.0
        blk=rng.normal(0,block_sd,nbin)[binid] if block_sd>0 else 0.0
        lam=2**(np.log2(mu)+(t if isO else 0)+bb+blk+rng.normal(0,sd,n)); lam=lam/lam.sum()*depth[k]; C[l]=rng.poisson(lam).astype(float)
    return pd.DataFrame(C)
tgt=['PBS_pair','index_share','matched_raw','crossed_raw','indexdiff_vs_CpG']
obsv=np.array([obs[k] for k in tgt]); print('targets',dict(zip(tgt,obsv.round(3))))
def loss(p,reps=2,seed=11):
    sd,cf,cr,ts,sh=p
    if sd<0 or cf<0 or cr<0 or ts<0 or not (0.3<=sh<=1.0): return 9.0
    rng=np.random.default_rng(seed); v=np.mean([[stats(sim2(rng,sd,cf,cr,ts,sh))[k] for k in tgt] for _ in range(reps)],axis=0)
    return float(np.sum((v-obsv)**2))
t0=time.time(); rng0=np.random.default_rng(99); cand=[]
for i in range(250):
    p=[rng0.uniform(0.1,0.6),rng0.uniform(0,2.0),rng0.uniform(0,1.2),rng0.uniform(0,1.0),rng0.uniform(0.5,1.0)]
    cand.append((loss(p,reps=1),p))
cand.sort(key=lambda x:x[0]); print('random search %.0f s; best 5:'%(time.time()-t0))
for l,p in cand[:5]: print(round(l,5),np.round(p,3))
best=None
for l,p in cand[:3]:
    r=minimize(loss,p,method='Nelder-Mead',options=dict(maxiter=120,xatol=1e-3,fatol=1e-5))
    print('NM',round(r.fun,6),np.round(r.x,3))
    if best is None or r.fun<best.fun: best=r
P=best.x; print('calibrated (sd, cf, cr, ts, shift):',np.round(P,3),'%.0f s'%(time.time()-t0))

t0=time.time()
sd0,cf0,cr0,ts0,sh0=[float(x) for x in P]
ref=dict(sd=sd0,cf=cf0,cr=cr0,ts=ts0,shift=sh0)
json.dump(dict(zip(['sd','cf','cr','ts','shift'],[round(x,4) for x in P])),open('null_calibration_parameters.json','w'),indent=1)
scen={'reference (calibrated)':{},
      'lower noise':dict(sd=sd0-0.1),'higher noise':dict(sd=sd0+0.1),
      'weaker index effect (x0.6)':dict(cf=cf0*0.6,cr=cr0*0.6),'stronger index effect (x1.6)':dict(cf=cf0*1.6,cr=cr0*1.6),
      'stronger compositional shift (50% loss)':dict(shift=0.5),'shift at CpG-rich promoters':dict(shift_set='cpg'),
      'spatially correlated noise (1 Mb blocks)':dict(sd=sd0-0.05,block_sd=0.2),
      'index effect only in PBS libraries':dict(batch_mode='pbs_only'),
      'combined worst case':dict(sd=sd0+0.1,cf=cf0*1.6,cr=cr0*1.6,shift=0.5,block_sd=0.2,batch_mode='pbs_only')}
def kw(name): d=dict(ref); d.update(scen[name]); return d
# (a) parameter recovery, calibrated reference and each scenario (100 reps)
rng=np.random.default_rng(20261217); rr=[]
for name in scen:
    for r in range(100 if name!='reference (calibrated)' else 300): rr.append(dict(scenario=name,rep=r,**stats(sim2(rng,**kw(name)))))
PR2=pd.DataFrame(rr)
keys=['PBS_pair','index_share','matched_raw','matched_adj','crossed_raw','indexdiff_vs_CpG','PBS_depth_ratio']
rows=[]
for name in scen:
    v=PR2[PR2.scenario==name]
    for k in keys: rows.append([name,k,obs[k],v[k].median(),v[k].quantile(.025),v[k].quantile(.975),bool(v[k].quantile(.025)<=obs[k]<=v[k].quantile(.975)),k in tgt])
PRS2=pd.DataFrame(rows,columns=['scenario','statistic','observed','sim_median','sim_q2.5','sim_q97.5','observed_within_95','calibration_target'])
PRS2.to_csv('null_simulation_parameter_recovery.csv',index=False)
print(PRS2[PRS2.scenario=='reference (calibrated)'].round(3).to_string(index=False)); print('(a) %.0f s'%(time.time()-t0))
# (b) ten scenarios, primary specification (basic and fully adjusted), 500 reps
isp=[i for i,s in enumerate(specs) if s['scal']=='CPM' and s['pc']==1 and s['resp']=='mean' and s['basel']=='shared']
def prim(C):
    K,B=spec_K(C,'CPM',1,'mean','shared',C.sum()); out=[]
    for i in isp:
        sp=specs[i]; res=sp['res']; kr=res(rankdata(K)); b=res(rankdata(B[0])); b=b/np.linalg.norm(b); kr=kr-b*(b@kr); o=sp['oxr']-b*(b@sp['oxr']); out.append(kr@o/np.sqrt((kr@kr)*(o@o)))
    return out
obs_basic,obs_full=fast[isp[0]],fast[isp[1]]
rr=[]
for name in scen:
    for r in range(500): rr.append([name,r,*prim(sim2(rng,**kw(name)))])
NS=pd.DataFrame(rr,columns=['scenario','rep','basic','fully_adjusted']); NS.to_csv('null_simulation_recalibrated_replicates.csv',index=False)
rows=[]
for name in scen:
    for mdl,ob in [('basic',obs_basic),('fully_adjusted',obs_full)]:
        v=NS.loc[NS.scenario==name,mdl].values
        rows.append([name,mdl,len(v),ob,np.median(v),np.quantile(v,.025),np.quantile(v,.975),np.quantile(v,.005),np.quantile(v,.995),v.min(),(np.sum(v<=ob)+1)/(len(v)+1)])
NSS=pd.DataFrame(rows,columns=['scenario','model','n_sim','observed','median','q2.5','q97.5','q0.5','q99.5','min','P_MC_one_sided'])
NSS.to_csv('null_simulation_recalibrated_summary.csv',index=False)
print(NSS.round(4).to_string(index=False)); print('(b) %.0f s'%(time.time()-t0))
# (c) positive controls under the calibrated generator
def latent2(gm):
    t=ts0*treat_fit+np.where(hiQ,np.log2(sh0),0.0)+gm*rna_rank
    sp=specs[isp[1]]; res=sp['res']; kr=res(rankdata(t)); b=res(rankdata(np.log2(mu))); b=b/np.linalg.norm(b)
    kr=kr-b*(b@kr); o=sp['oxr']-b*(b@sp['oxr']); return kr@o/np.sqrt((kr@kr)*(o@o))
print('latent with no injected effect: %.4f'%latent2(0.0))
nullref=NS.loc[NS.scenario=='reference (calibrated)','fully_adjusted'].values; thr=np.quantile(nullref,0.005)
rows=[]
for tg in [-0.02,-0.04,-0.06,-0.10,-0.15,-0.20,-0.30]:
    gm=brentq(lambda g_: latent2(g_)-tg,-50,5)
    v=np.array([prim(sim2(rng,gamma=gm,**ref)) for _ in range(200)])
    rows.append([tg,gm,v[:,0].mean(),v[:,1].mean(),np.quantile(v[:,1],.025),np.quantile(v[:,1],.975),(v[:,1]<thr).mean(),v[:,1].mean()/tg])
PC2=pd.DataFrame(rows,columns=['latent_effect','gamma','basic_mean','full_mean','full_q2.5','full_q97.5','fraction_beyond_null_q0.5','recovery_ratio'])
PC2.to_csv('positive_control_summary.csv',index=False); print(PC2.round(4).to_string(index=False)); print('(c) %.0f s'%(time.time()-t0))
# (d) normalization-matrix nulls under the calibrated reference and worst case
rr=[]
for name in ['reference (calibrated)','combined worst case']:
    for r in range(500): rr.append([name,r,*partials(sim2(rng,**kw(name)))])
S2=pd.DataFrame(rr,columns=['scenario','rep']+[f's{i}' for i in range(len(specs))]); S2.to_csv('normalization_null_replicates.csv',index=False)
rows=[]
for i,sp in enumerate(specs):
    for name in ['reference (calibrated)','combined worst case']:
        v=S2.loc[S2.scenario==name,f's{i}'].values
        rows.append([sp['scal'],sp['pc'],sp['resp'],sp['basel'],sp['model'],name,fast[i],np.median(v),np.quantile(v,0.005),np.quantile(v,0.995),v.min(),(np.sum(v<=fast[i])+1)/(len(v)+1)])
NN2=pd.DataFrame(rows,columns=['scaling','pseudocount','response','baseline','model','null','observed','null_median','null_q0.5','null_q99.5','null_min','P_MC_one_sided'])
NN2.to_csv('normalization_null_comparison.csv',index=False)
for model in ['fully adjusted','basic']:
    for name in ['reference (calibrated)','combined worst case']:
        t=NN2[(NN2.model==model)&(NN2.null==name)]
        print(f'{model:15s} {name:24s} obs<null min {(t.observed<t.null_min).sum():3d}/{len(t)}; obs<null 0.5% {(t.observed<t["null_q0.5"]).sum():3d}/{len(t)}')
t=NN2[NN2.model=='fully adjusted']
print(t.groupby(['response','baseline','null']).apply(lambda x: pd.Series(dict(obs=f"{x.observed.min():.3f}..{x.observed.max():.3f}",q05=f"{x['null_q0.5'].min():.3f}..{x['null_q0.5'].max():.3f}",beyond_q05=int((x.observed<x['null_q0.5']).sum())))).to_string())
print('(d) %.0f s'%(time.time()-t0))

rng=np.random.default_rng(20261218); rows=[]
for gm in [0.0,-0.03,-0.06,-0.1,-0.15,-0.2,-0.3]:
    lat=latent2(gm)
    for r in range(100):
        C=sim2(rng,gamma=gm,**ref); b_,f_=prim(C); st=stats(C)
        rows.append([gm,lat,r,b_,f_,st['matched_raw'],st['matched_adj'],st['crossed_raw'],st['index_share'],st['PBS_pair']])
GG=pd.DataFrame(rows,columns=['gamma','latent_effect','rep','basic','fully_adjusted','matched_raw','matched_adj','crossed_raw','index_share','PBS_pair'])
GG.to_csv('positive_control_effect_size_scan.csv',index=False)
gs=GG.groupby(['gamma','latent_effect']).agg(full_mean=('fully_adjusted','mean'),full_q2_5=('fully_adjusted',lambda x:x.quantile(.025)),full_q97_5=('fully_adjusted',lambda x:x.quantile(.975)),
     matched_raw=('matched_raw','median'),matched_adj=('matched_adj','median'),crossed_raw=('crossed_raw','median')).reset_index()
print(gs.round(4).to_string(index=False))
print('observed: full %.4f, matched_raw %.3f, matched_adj %.3f, crossed_raw %.3f'%(obs_full,obs['matched_raw'],obs['matched_adj'],obs['crossed_raw']))


