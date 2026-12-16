import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import style

"""Supplementary Figure S9 (comparator responses).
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
def check(fig,fn,ignore_cut=False):
    fig.savefig(fn); found=render_check(fig,final_width_in=7.2,min_pt=7); f={k:v for k,v in found.items() if v and not (ignore_cut and k=='cut')}
    dpi=round(Image.open(fn).info.get("dpi",(0,))[0],1) or 400; print(fn,'width',round(Image.open(fn).size[0]/dpi,2),'in;',f or 'nothing found'); plt.close(fig)
apply_figure_style(sizes=(8,7,7))
T=pd.read_csv('comparator_direct_and_conditional.csv')
# Methods: Supplementary_Figure_comparators.png
# 1. Thirteen comparator RNA response vectors (2-DG from the primary study; eight from V6.9; four replicated HEK293T responses added later), each matched to the coordinate-eligible chromatin genes with both RNA baselines and the full covariates.
# 2. a: fully adjusted partial rank correlation of the mean Kpy response with each comparator RNA response.
# 3. b: Kpy partial rank correlation with oxamate RNA in the same matched gene set (open) and after adding the comparator response as a covariate (filled).
# 4. Error bars: pointwise 95% intervals from 2,000 resamples of 5 Mb genomic blocks with fixed residuals; asterisk, one sample per condition; (rep.), replicated comparators added after V6.9; orange labels, glycolysis-related comparators.
fig,axs=plt.subplots(1,2,figsize=(6.6,4.6),sharey=True,gridspec_kw=dict(wspace=0.08))
glyc=(T.cls=='glycolysis-related').values
for i,r in T.iterrows():
    axs[0].errorbar(r.ext,i,xerr=[[r.ext-r.ext_lo],[r.ext_hi-r.ext]],fmt='o',color='#D8891C' if glyc[i] else '#27313D',ms=4,capsize=2,lw=1)
    axs[1].errorbar(r.ox,i-0.17,xerr=[[r.ox-r.ox_lo],[r.ox_hi-r.ox]],fmt='o',mfc='white',color='#0072B2',ms=4,capsize=2,lw=1)
    axs[1].errorbar(r.cond,i+0.17,xerr=[[r.cond-r.cond_lo],[r.cond_hi-r.cond]],fmt='o',color='#0072B2',ms=4,capsize=2,lw=1)
for ax,t in zip(axs,['Kpy vs comparator RNA','Kpy vs oxamate RNA']):
    ax.axvline(0,color='#536779',lw=0.6); ax.set_title(t); ax.set_xlabel('Partial rank correlation'); ax.axhline(2.5,color='#BFBFBF',lw=0.6)
axs[0].set_xticks([-0.05,0,0.05,0.10]); axs[1].set_xlim(-0.12,0.0); axs[1].set_xticks([-0.10,-0.05,0.0])
axs[0].set_yticks(range(len(T))); axs[0].set_yticklabels(T.label); axs[0].set_ylim(len(T)-0.4,-0.6)
for lbl,g in zip(axs[0].get_yticklabels(),glyc): lbl.set_color('#B34700' if g else '#000000')
axs[1].plot([],[],'o',mfc='white',color='#0072B2',label='same genes'); axs[1].plot([],[],'o',color='#0072B2',label='| comparator')
axs[1].legend(loc='lower center',bbox_to_anchor=(0.5,1.06),ncol=2,fontsize=7,handletextpad=0.3,columnspacing=1.0)
panel_letter(axs[0],'a'); panel_letter(axs[1],'b')
check(fig,'figures/Supplementary_Figure_comparators.png')
