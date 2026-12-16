import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import style

"""Figure 5 (technical-null calibration).
Generated from the recorded figure steps; reads ../outputs, writes the figure into ../outputs/figures."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
sys.path.insert(0, str(ROOT / "scripts")); from figstyle import *
os.makedirs(ROOT / "outputs" / "figures", exist_ok=True); os.chdir(ROOT / "outputs")
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
apply_figure_style(sizes=(8,7,7))
SRS=pd.read_csv('null_structure_recovery_V75_vs_recalibrated.csv')
SUM=pd.read_csv('null_simulation_recalibrated_summary.csv'); NS=pd.read_csv('null_simulation_recalibrated_replicates.csv'); RB=pd.read_csv('residual_shift_null_replicates.csv')
GG=pd.read_csv('positive_control_effect_size_scan.csv')
OBS=-0.073827; OBSB=-0.143070
# Methods:
# 1. Statistics of the four Kpy libraries (PBS-pair agreement, index-difference sharing, index-matched response agreement before and after promoter adjustment, crossed agreement, index difference vs CpG o/e) were computed on the 9,424-gene primary set for the observed libraries and for 100 datasets simulated by the V7.5 generator and by the recalibrated generator.
# 2. Recalibrated generator: Poisson counts at observed depths with log-normal noise, an index component (covariate-explained part scaled separately from a permuted residual), a covariate-explained treatment component and a loss at high-baseline promoters; five parameters fitted jointly to five observed statistics (adjusted agreement held out).
# 3. Null distributions of the fully adjusted Kpy-RNA partial rank correlation: 16 generator scenarios (500 datasets each) and two residual-resampling nulls (observed covariate-explained values plus residuals of all four libraries shifted along chromosomes or permuted across genes; 1,000 each).
# 4. Positive controls: an RNA-rank-proportional effect of total size gamma (log2 units between lowest- and highest-ranked genes) added to oxamate libraries of the recalibrated generator; 100 datasets per gamma; mean and central 95% range.
lab={'PBS_pair':'PBS-pair agreement','index_share':'Index sharing','matched_raw':'Matched agreement','matched_adj':'Matched, adjusted*','crossed_raw':'Crossed agreement','indexdiff_vs_CpG':'Index diff. vs CpG'}
keys=list(lab); ys=np.arange(len(keys))
o=SRS[SRS.source=='observed'].set_index('statistic').loc[keys]
F=SUM[SUM.model=='fully_adjusted'].reset_index(drop=True)
short={'chromosome circular shift':'Residual shift (chromosome)','gene-wise permutation':'Residual permutation (gene)'}
yl=[]
for i,r in F.iterrows():
    yl.append(short.get(r.scenario,r.scenario))
g=GG.groupby('gamma').agg(f=('fully_adjusted','mean'),flo=('fully_adjusted',lambda x:x.quantile(.025)),fhi=('fully_adjusted',lambda x:x.quantile(.975)),b=('basic','mean')).reset_index().sort_values('gamma')
x=-g.gamma.values
ref=NS[NS.scenario=='reference (calibrated)'].fully_adjusted
import inspect
code=open('/dev/stdin') if False else None
# re-run the previous drawing with a narrower canvas
exec(compile(r'''
fig=plt.figure(figsize=(6.5,8.2))
gs=fig.add_gridspec(2,2,height_ratios=[1,1.45],wspace=0.8,hspace=0.55)
ax=fig.add_subplot(gs[0,0])
for j,(src,col,mk,dy) in enumerate([('V7.5 generator','#9A9A9A','s',-0.18),('recalibrated generator','#0072B2','o',0.18)]):
    d=SRS[SRS.source==src].set_index('statistic').loc[keys]
    ax.errorbar(d['median'],ys+dy,xerr=[d['median']-d['q2.5'],d['q97.5']-d['median']],fmt=mk,color=col,ms=4,lw=1,capsize=0,label=src.replace('V7.5','initial'))
ax.scatter(o['median'],ys,marker='|',s=140,color='#D8891C',lw=2,zorder=4,label='observed')
ax.set_yticks(ys); ax.set_yticklabels([lab[k] for k in keys]); ax.invert_yaxis(); ax.axvline(0,color='#536779',lw=0.6)
ax.set_xlim(-0.4,0.9); ax.set_xticks([-0.25,0,0.25,0.5,0.75]); ax.set_xlabel('Spearman correlation'); ax.set_title('Recalibration reproduces\nlibrary structure',loc='left')
ax.legend(loc='upper center',bbox_to_anchor=(0.3,-0.2),ncol=1,frameon=False,fontsize=7,handlelength=1.2)
panel_letter(ax,'a',dx=-0.8)
ax=fig.add_subplot(gs[0,1])
ax.axhspan(ref.quantile(0.005),ref.quantile(0.995),color='#E4EDF3',lw=0,zorder=0)
ax.fill_between(x,g.flo,g.fhi,color='#0072B2',alpha=0.18,lw=0)
ax.plot(x,g.f,'o-',color='#0072B2',ms=3.5,lw=1,label='fully adjusted (mean, 95%)'); ax.plot(x,g.b,'s--',color='#7F7F7F',ms=3,lw=1,label='basic (mean)')
ax.axhline(OBS,color='#D8891C',ls='--',lw=1,label='observed, fully adjusted')
ax.text(0.30,ref.quantile(0.995)+0.004,'null 99% range',color='#536779',fontsize=7,va='bottom',ha='right')
ax.set_xlabel('Injected effect γ (log2 span\nacross RNA ranks)'); ax.set_ylabel('Recovered Kpy–RNA ρ')
ax.set_title('Estimates track\ninjected effects',loc='left'); ax.set_xlim(-0.01,0.31); ax.set_ylim(-0.29,0.03)
ax.legend(loc='upper center',bbox_to_anchor=(0.45,-0.32),ncol=1,frameon=False,fontsize=7,handlelength=1.6)
panel_letter(ax,'b',dx=-0.42)
ax=fig.add_subplot(gs[1,:])
for i,r in F.iterrows():
    col='#2F95A3' if r.family=='residual resampling' else '#0072B2'
    ax.plot([r['q0.5'],r['q99.5']],[i,i],color='#BBBBBB',lw=3,solid_capstyle='butt',zorder=1)
    ax.plot([r['q2.5'],r['q97.5']],[i,i],color=col,lw=1.6,zorder=2)
    ax.plot(r['min'],i,marker='x',color='#536779',ms=3.5,zorder=3); ax.plot(r['median'],i,'o',mfc='white',mec=col,ms=3.5,zorder=4)
ax.axvline(OBS,color='#D8891C',ls='--',lw=1); ax.text(OBS+0.0015,-1.1,'observed −0.074',color='#D8891C',fontsize=7,ha='left',va='center')
ax.axvline(0,color='#536779',lw=0.6)
ax.set_yticks(range(len(F))); ax.set_yticklabels(yl); ax.set_ylim(len(F)-0.4,-1.7)
ax.set_xlim(-0.085,0.04); ax.set_xlabel('Fully adjusted Kpy–RNA ρ under the null')
ax.set_title('No null dataset reached the observed estimate',loc='left')
ax.legend(handles=[Line2D([],[],color='#2F95A3',lw=1.6,label='residual resampling, 95%'),Line2D([],[],color='#0072B2',lw=1.6,label='calibrated generator, 95%'),Line2D([],[],color='#BBBBBB',lw=3,label='99%'),
                   Line2D([],[],marker='x',color='#536779',ls='',label='most negative')],loc='upper center',bbox_to_anchor=(0.36,-0.11),ncol=2,frameon=False,fontsize=7,handlelength=1.4,columnspacing=1.0)
panel_letter(ax,'c',dx=-0.42,dy=1.01)
''','fig','exec'))
fn='figures/Supplementary_Figure_null_calibration_v76.png'; fig.savefig(fn)
found=render_check(fig,final_width_in=7.2,min_pt=6.5); f={k:v for k,v in found.items() if v}
dpi=round(Image.open(fn).info.get("dpi",(0,))[0],1) or 400; print('width',round(Image.open(fn).size[0]/dpi,2),'in;',f or 'nothing found'); plt.close(fig)

