import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import style

"""Figure 1 (workflow and library-index diagnostics).
Generated from the recorded figure steps; reads ../outputs, writes the figure into ../outputs/figures."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
sys.path.insert(0, str(ROOT / "scripts")); from figstyle import *
os.makedirs(ROOT / "outputs" / "figures", exist_ok=True); os.chdir(ROOT / "outputs")
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image
O=''
def check(fig,fn,ignore_cut=False):
    fig.savefig(fn); found=render_check(fig,final_width_in=7.2,min_pt=7); f={k:v for k,v in found.items() if v and not (ignore_cut and k=='cut')}
    dpi=round(Image.open(fn).info.get("dpi",(0,))[0],1) or 400; print(fn,'width',round(Image.open(fn).size[0]/dpi,2),'in;',f or 'nothing found'); plt.close(fig)
apply_figure_style(sizes=(8,7,7))
C={'Kpy':'#0072B2','Kla':'#D8891C','Kac':'#2F95A3'}; MK={'Kpy':'o','Kla':'s','Kac':'^'}; marks=['Kpy','Kla','Kac']
qc=pd.read_csv(str(INPUTS/'work')+'/Kpy_V6_9_sequence_audit/library_depth_promoter_QC.csv').set_index('label')
bt=pd.read_csv(O+'batch_diagnostics.csv')
def get(mk,qs): r=bt[(bt.mark==mk)&(bt.quantity==qs)].iloc[0]; return r.rho,r.lo,r.hi
# Methods: Figure_1_three_questions.png
# 1. a: analysis workflow organized by the three questions (schematic; no data).
# 2. b: deposited promoter-count rate = promoter count sum per million SRA spots for each GSE315216 library, as log2(library 1 / library 2) per mark and condition; not a mapped yield or FRiP.
# 3. c: Spearman correlation, across 19,823 genes, of the library 1 minus library 2 log2(CPM+1) difference between oxamate and PBS libraries, and of the mean index difference with promoter CpG observed/expected ratio.
# 4. d: index-matched (O1/P1 vs O2/P2) and crossed (O1/P2 vs O2/P1) response agreement, raw and after regressing ranks on promoter sequence, external accessibility and gene-structure covariates.
# 5. Error bars: pointwise 95% intervals from 2,000 resamples of 5 Mb genomic blocks, conditional on the observed libraries.
rows=[('index difference shared, (O1-O2) vs (P1-P2)','shared,\nox. vs PBS'),('mean index difference vs CpG_OE_all','vs CpG o/e')]
qs=['indexed agreement, O1/P1 vs O2/P2','indexed agreement, O1/P1 vs O2/P2 | sequence+ATAC+gene covariates','crossed agreement, O1/P2 vs O2/P1','crossed agreement, O1/P2 vs O2/P1 | sequence+ATAC+gene covariates']
apply_figure_style(sizes=(8,7,7))
# Methods: Figure_1_three_questions.png
# 1. a: analysis workflow organized by the three questions (schematic; no data).
# 2. b: deposited promoter-count rate = promoter count sum per million SRA spots for each GSE315216 library, as log2(library 1 / library 2) per mark and condition; not a mapped yield or FRiP.
# 3. c: Spearman correlation, across 19,823 genes, of the library 1 minus library 2 log2(CPM+1) difference between oxamate and PBS libraries, and of the mean index difference with promoter CpG observed/expected ratio.
# 4. d: index-matched (O1/P1 vs O2/P2) and crossed (O1/P2 vs O2/P1) response agreement, raw and after regressing ranks on promoter sequence, external accessibility and gene-structure covariates.
# 5. Error bars: pointwise 95% intervals from 2,000 resamples of 5 Mb genomic blocks, conditional on the observed libraries.
fig=plt.figure(figsize=(7.2,5.7)); gs=fig.add_gridspec(2,3,height_ratios=[0.85,1.3],width_ratios=[1,1,1.35],hspace=0.55,wspace=0.6)
ax=fig.add_subplot(gs[0,:]); ax.set_xlim(0,10); ax.set_ylim(0,2.2); ax.axis('off')
steps=[('Public data','Kpy, Kla, Kac\npromoter counts;\noxamate vs PBS,\n2 per group + RNA'),
       ('Q1\nReproducible?','library-pair\nagreement; matched\nvs crossed; index'),
       ('Q2\nPromoter context','sequence,\naccessibility, gene\nstructure; pathways'),
       ('\nSensitivity','normalization,\naccessibility, MANE,\nother RNA'),
       ('Q3\nBeyond nulls?','calibrated generator,\nresidual resampling,\npositive controls')]
w=1.82; gap=(10-5*w)/4
for i,(h,t) in enumerate(steps):
    x=i*(w+gap)
    ax.add_patch(FancyBboxPatch((x,0.05),w,2.05,boxstyle='round,pad=0.02,rounding_size=0.08',fc='#E3EEF7' if i==0 else '#F3F7FA',ec='#536779',lw=0.8))
    ax.text(x+w/2,1.72,h,ha='center',va='center',fontsize=7.3,fontweight='bold')
    ax.text(x+w/2,0.80,t,ha='center',va='center',fontsize=7)
    if i<4: ax.annotate('',xy=(x+w+gap-0.03,0.95),xytext=(x+w+0.03,0.95),arrowprops=dict(arrowstyle='-|>',color='#27313D',lw=1))
panel_letter(ax,'a',dx=-0.02,dy=0.98)
ax=fig.add_subplot(gs[1,0])
for i,mk in enumerate(marks):
    for j,cond in enumerate(['Oxamate','PBS']):
        v=np.log2(qc.loc[f'{mk}_{cond}_rep1','counts_per_million_spots']/qc.loc[f'{mk}_{cond}_rep2','counts_per_million_spots'])
        ax.plot(i+(j-0.5)*0.3,v,MK[mk],color=C[mk],mfc=C[mk] if cond=='Oxamate' else 'white',ms=6,mew=1.3)
ax.axhline(0,color='#536779',lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels(marks); ax.set_xlim(-0.6,2.6)
ax.set_ylabel('log2(library 1 / library 2),\npromoter-count rate'); ax.set_title('Count rate by index')
ax.plot([],[],'o',color='#536779',label='oxamate'); ax.plot([],[],'o',mfc='white',color='#536779',label='PBS'); ax.legend(loc='upper left',handletextpad=0.2,fontsize=7)
ax.set_ylim(-0.9,0.45); panel_letter(ax,'b')
ax=fig.add_subplot(gs[1,1])
for k,(qq,lab) in enumerate(rows):
    for i,mk in enumerate(marks):
        r,lo,hi=get(mk,qq); ax.errorbar(k+(i-1)*0.22,r,yerr=[[r-lo],[hi-r]],fmt=MK[mk],color=C[mk],ms=4.5,capsize=2,lw=1,label=mk if k==0 else None)
ax.axhline(0,color='#536779',lw=0.8); ax.set_xticks(range(2)); ax.set_xticklabels([l for _,l in rows]); ax.set_xlim(-0.6,1.6)
ax.set_ylabel('Spearman correlation'); ax.set_title('Index difference'); ax.legend(loc='lower left',fontsize=7,handletextpad=0.1)
panel_letter(ax,'c')
ax=fig.add_subplot(gs[1,2])
for k,qq in enumerate(qs):
    for i,mk in enumerate(marks):
        r,lo,hi=get(mk,qq); ax.errorbar(k+(i-1)*0.22,r,yerr=[[r-lo],[hi-r]],fmt=MK[mk],color=C[mk],ms=4,capsize=2,lw=1)
ax.axhline(0,color='#536779',lw=0.8); ax.set_xticks(range(4)); ax.set_xticklabels(['matched','matched,\nadjusted','crossed','crossed,\nadjusted'],rotation=35,ha='right',rotation_mode='anchor')
ax.set_ylabel('Response agreement'); ax.set_title('Treatment contrasts')
ax.margins(x=0.06); panel_letter(ax,'d')
check(fig,'figures/Figure_1_three_questions.png',ignore_cut=True)

