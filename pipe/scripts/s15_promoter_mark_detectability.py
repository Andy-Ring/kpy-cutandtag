"""Promoter-selection strata, detectability thresholds and residual cross-mark structure.
Generated from the recorded analysis steps; paths are relative to KPY_INPUTS (default ../inputs) and outputs go to ../outputs."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
os.makedirs(ROOT / "outputs", exist_ok=True); os.chdir(ROOT / "outputs")
exec(open(ROOT/'scripts'/'kpy_core.py').read())
import time
I=str(INPUTS/'inv/investigations')+'/'
mane={}
with gzip.open(I+'03-promoter-annotations/data/gencode.v44.basic.annotation.gtf.gz','rt') as f:
    for line in f:
        if line.startswith('#'): continue
        p=line.split('\t')
        if p[2]!='transcript' or 'MANE_Select' not in p[8]: continue
        gn=re.search('gene_name "([^"]+)',p[8]).group(1); mane[gn]=(p[0],int(p[3]) if p[6]=='+' else int(p[4]))
rec['center']=(rec.start+rec.end)/2
rec['mchr']=rec.SYMBOL.map(lambda g: mane.get(g,(None,None))[0]); rec['mtss']=rec.SYMBOL.map(lambda g: mane.get(g,(None,None))[1])
mm=rec[rec.mchr==rec.seqnames].copy(); mm['dist']=np.abs(mm.center-mm.mtss); pick=mm.sort_values('dist').drop_duplicates('SYMBOL').set_index('SYMBOL')
nrec=rec.groupby('SYMBOL').size()
d=q.copy(); d['nrec']=d.SYMBOL.map(nrec).values
d['mane_start']=d.SYMBOL.map(pick.start); d['has_mane']=d.mane_start.notna()
d['concordant']=d.has_mane & (d.mane_start==d.start)
d['rep_to_mane_bp']=np.abs((d.start+d.end)/2-d.SYMBOL.map(pick.mtss))
d['stratum']=np.select([d.nrec==1, d.has_mane & d.concordant, d.has_mane & ~d.concordant],['single record','multiple records, representative = MANE record','multiple records, representative differs from MANE record'],'multiple records, no MANE match')
full=basic0+extra
rows=[['all primary genes',len(d),*fit(d,'Kpy','ox',full)]]
for st,g in d.groupby('stratum'):
    g=g.reset_index(drop=True); rows.append([st,len(g),*fit(g,'Kpy','ox',full)])
g=d[d.nrec>=2].reset_index(drop=True); rows.append(['multiple records (all)',len(g),*fit(g,'Kpy','ox',full)])
PS=pd.DataFrame(rows,columns=['stratum','n','rho','ci_low','ci_high']); 
md=d[d.nrec>=2]
print('multi-record genes %d; with MANE match %d; representative = MANE %.1f%%; median distance representative centre to MANE TSS among discordant %.0f bp'%(
    len(md),md.has_mane.sum(),100*md.concordant[md.has_mane].mean(),md.loc[md.has_mane&~md.concordant,'rep_to_mane_bp'].median()))
# responses under alternative promoter definitions (CPM over full library totals)
def resp(C):
    l=lambda c: np.log2(C[c].values/tot[c]*1e6+1)
    return (l('Kpy_Oxamate_rep1')+l('Kpy_Oxamate_rep2')-l('Kpy_PBS_rep1')-l('Kpy_PBS_rep2'))/2
recg=rec.set_index('SYMBOL')
rep_rec=rec.merge(q[['SYMBOL','seqnames','start']],on=['SYMBOL','seqnames','start']).drop_duplicates('SYMBOL').set_index('SYMBOL')[klibs].reindex(md.SYMBOL)
mane_rec=pick[klibs].reindex(md.SYMBOL)
summ=sym[klibs].reindex(md.SYMBOL)
R_sum,R_rep,R_mane=resp(summ),resp(rep_rec),resp(mane_rec)
ok=~np.isnan(R_mane)&~np.isnan(R_rep)
def cmp(a,b,mask):
    a,b=a[mask],b[mask]; nz=(a!=0)&(b!=0); return spearmanr(a,b)[0],100*np.mean(np.sign(a[nz])!=np.sign(b[nz])),mask.sum()
comp=[['sum of records vs highest-baseline record',*cmp(R_sum,R_rep,~np.isnan(R_rep))],
      ['sum of records vs MANE record',*cmp(R_sum,R_mane,~np.isnan(R_mane))],
      ['highest-baseline record vs MANE record',*cmp(R_rep,R_mane,ok)],
      ['highest-baseline vs MANE record, discordant genes only',*cmp(R_rep,R_mane,ok&~md.concordant.values)]]
PC=pd.DataFrame(comp,columns=['comparison (multi-record genes)','spearman','percent_sign_flip','n'])
# primary model using the highest-baseline record counts only (all genes)
rep_all=rec.merge(q[['SYMBOL','seqnames','start']],on=['SYMBOL','seqnames','start']).drop_duplicates('SYMBOL').set_index('SYMBOL')[klibs].reindex(q.SYMBOL)
dd=q.copy(); dd['Kpy']=resp(rep_all); dd=dd.dropna(subset=['Kpy']).reset_index(drop=True)
PS.loc[len(PS)]=['highest-baseline record counts only (Kpy response)',len(dd),*fit(dd,'Kpy','ox',full)]
PS.to_csv('promoter_selection_sensitivity.csv',index=False); PC.to_csv('promoter_definition_concordance.csv',index=False)
pd.set_option('display.width',220); pd.set_option('display.max_colwidth',70)
print(PS.round(4).to_string(index=False)); print(PC.round(3).to_string(index=False))
# detectable effect
o=fit(q,'Kpy','ox',full); se=(o[2]-o[1])/3.92
NS=pd.read_csv('null_simulation_recalibrated_replicates.csv'); RB=pd.read_csv('residual_shift_null_replicates.csv')
ref_null=NS[NS.scenario=='reference (calibrated)'].fully_adjusted; shift_null=RB[RB.null=='chromosome circular shift'].fully_adjusted
mde=pd.DataFrame([['vs zero, two-sided alpha 0.05, 80% power',-(1.96+0.84)*se],
                  ['vs calibrated technical null (median + 99.5% one-sided, 80% power)',ref_null.quantile(0.005)-0.84*se],
                  ['vs residual circular-shift null (99.5% one-sided, 80% power)',shift_null.quantile(0.005)-0.84*se]],columns=['reference','minimum_detectable_rho'])
mde['block_bootstrap_SE']=se; mde.to_csv('detectable_effect_size.csv',index=False); print(mde.round(4).to_string(index=False))
# residual cross-mark structure (gene attributes, sequence and accessibility removed)
Xa=np.column_stack([np.ones(n),rankdata(q[extra].to_numpy(),axis=0)])
r_=lambda v:(lambda r:r-Xa@np.linalg.lstsq(Xa,r,rcond=None)[0])(rankdata(v))
xm=[]
for a,b_ in [('Kpybase','Klabase'),('Kpybase','Kacbase'),('Klabase','Kacbase'),('Kpy','Kla'),('Kpy','Kac'),('Kla','Kac')]:
    xm.append([a,b_,spearmanr(q[a],q[b_])[0],np.corrcoef(r_(q[a]),r_(q[b_]))[0,1]])
y=r_(q.Kpy); Z=np.c_[np.ones(n),r_(q.Kla),r_(q.Kac)]; r2=np.var(Z@np.linalg.lstsq(Z,y,rcond=None)[0])/np.var(y)
XM=pd.DataFrame(xm,columns=['a','b','raw_rho','residual_rho']); XM.loc[len(XM)]=['Kpy response','Kla+Kac responses (R2)',np.nan,r2]
# does the Kpy–RNA association change when Kla/Kac responses are dropped from the model?
noK=[c for c in full if c not in ('Kla','Kac')]
XM.loc[len(XM)]=['Kpy–RNA, fully adjusted without Kla/Kac responses','rho',np.nan,fit(q,'Kpy','ox',noK)[0]]
XM.loc[len(XM)]=['Kla–RNA, fully adjusted (Kpy, Kac as covariates)','rho',np.nan,fit(q,'Kla','ox',['Kpy','Kac','Kpybase','Klabase','Kacbase','oxbase']+extra)[0]]
XM.to_csv('mark_specificity_residual_structure.csv',index=False); print(XM.round(4).to_string(index=False))

