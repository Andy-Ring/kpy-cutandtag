"""Library statistics under the earlier and recalibrated generators.
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
exec(open(ROOT/'scripts'/'kpy_core.py').read())
Xg=np.column_stack([np.ones(n),rankdata(q[cs].to_numpy(),axis=0)])
gres=lambda v: (lambda r: r-Xg@np.linalg.lstsq(Xg,r,rcond=None)[0])(rankdata(v))
def stats_L(O1,O2,P1,P2):
    return dict(PBS_pair=spearmanr(P1,P2)[0],index_share=spearmanr(O1-O2,P1-P2)[0],matched_raw=spearmanr(O1-P1,O2-P2)[0],
                matched_adj=np.corrcoef(gres(O1-P1),gres(O2-P2))[0,1],crossed_raw=spearmanr(O1-P2,O2-P1)[0],
                indexdiff_vs_CpG=spearmanr(((O1-O2)+(P1-P2))/2,q.CpG_OE_all.values)[0])
rng=np.random.default_rng(20261220); rows=[]
for label,kw in [('V7.5 generator',dict(sd=0.3,cf=0.5,cr=0.5,ts=0.7,shift=0.7)),('recalibrated generator',REF)]:
    for r in range(100):
        C=sim2(rng,**kw); L=[np.log2(C[l].values/C[l].sum()*1e6+1) for l in klibs]; rows.append(dict(model=label,rep=r,**stats_L(*L)))
SR=pd.DataFrame(rows)
st=pd.read_csv('null_structure_by_scenario.csv').set_index('null')
out=[]
for k in ['PBS_pair','index_share','matched_raw','matched_adj','crossed_raw','indexdiff_vs_CpG']:
    for lab in ['V7.5 generator','recalibrated generator']:
        v=SR.loc[SR.model==lab,k]; out.append([k,lab,v.median(),v.quantile(.025),v.quantile(.975)])
    out.append([k,'observed',st.loc['observed',k],np.nan,np.nan])
SRS=pd.DataFrame(out,columns=['statistic','source','median','q2.5','q97.5']); SRS.to_csv('null_structure_recovery_V75_vs_recalibrated.csv',index=False)
print(SRS.round(3).to_string(index=False))

