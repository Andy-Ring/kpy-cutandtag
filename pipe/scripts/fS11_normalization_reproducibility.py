import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import style

"""Supplementary Figure S11 (normalization matrix and three-mark reproducibility).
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
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
NN=pd.read_csv(O+'normalization_null_comparison.csv'); AG=pd.read_csv(O+'library_pair_agreement_genes.csv'); PA=pd.read_csv(O+'library_pair_agreement_pathways.csv')
fa=NN[(NN.model=='fully adjusted')&(NN.null=='reference (calibrated)')].merge(pd.read_csv(O+'normalization_sensitivity_matrix.csv').query("model=='fully adjusted'")[['scaling','pseudocount','response','baseline','ci_low','ci_high']],on=['scaling','pseudocount','response','baseline'])
mk={'CPM':'o','median-ratio':'s','TMM':'^'}; cpc={0.1:'#56B4E9',1.0:'#0072B2',5.0:'#003F66'}
apply_figure_style(sizes=(8,7,7))
# Methods:
# 1. (a) Fully adjusted Kpy–oxamate RNA partial rank correlation on the fixed 9,424-gene set for each response definition (two-library mean, O1/P1, O2/P2), baseline definition (same PBS library or mean of both; other PBS library or both PBS libraries separately) and nine scaling × pseudocount settings (CPM, median-ratio, TMM × 0.1, 1, 5); bars are 95% intervals from 2,000 resamples of 5 Mb blocks.
# 2. (a) Grey ticks: 0.5% quantile of the same specification under the recalibrated reference technical null (500 simulated datasets).
# 3. (b) Spearman agreement between library-pair responses for each mark across 19,823 coordinate-eligible genes, before and after regressing ranks on promoter sequence, accessibility and gene-structure covariates; bars are 95% intervals from 2,000 resamples of 5 Mb blocks.
# 4. (c) Spearman correlation across pathways (Hallmark, GO BP, Reactome; 10-500 genes) of rank-biserial pathway effects computed separately from O1/P1 and O2/P2 responses, before and after the same adjustment.
fig=plt.figure(figsize=(7.0,6.8))
gs=fig.add_gridspec(2,2,height_ratios=[1.1,1],hspace=0.7,wspace=0.42)
ax=fig.add_subplot(gs[0,:])
groups=[('mean','shared','Mean\nmean PBS'),('mean','separate','Mean\nP1, P2 separately'),('O1/P1','shared','O1/P1\nsame PBS'),('O1/P1','separate','O1/P1\nother PBS'),('O2/P2','shared','O2/P2\nsame PBS'),('O2/P2','separate','O2/P2\nother PBS')]
for gi,(rs,bl,lab_) in enumerate(groups):
    d=fa[(fa.response==rs)&(fa.baseline==bl)].sort_values(['scaling','pseudocount']).reset_index(drop=True)
    for k,r in d.iterrows():
        xx=gi+(k-4)*0.085
        ax.plot([xx,xx],[r.ci_low,r.ci_high],color=cpc[r.pseudocount],lw=0.8)
        ax.plot(xx,r.observed,marker=mk[r.scaling],color=cpc[r.pseudocount],ms=3.5,ls='')
        ax.plot([xx-0.035,xx+0.035],[r['null_q0.5']]*2,color='#7F7F7F',lw=1.2)
ax.axhline(0,color='#536779',lw=0.6); ax.set_xticks(range(6)); ax.set_xticklabels([g_[2] for g_ in groups]); ax.set_xlim(-0.6,5.6)
ax.set_ylabel('Fully adjusted Kpy–RNA ρ'); ax.set_title('All 54 fully adjusted specifications are negative; scaling and pseudocount barely matter',loc='left')
h=[Line2D([],[],marker=mk[s],color='#536779',ls='',ms=4,label=s) for s in mk]+[Line2D([],[],color=cpc[p],lw=2,label=f'pseudocount {p:g}') for p in cpc]+[Line2D([],[],color='#7F7F7F',lw=1.2,label='null 0.5% quantile')]
ax.legend(handles=h,loc='upper center',bbox_to_anchor=(0.5,-0.25),ncol=7,frameon=False,fontsize=7,handlelength=1.2,columnspacing=0.8)
panel_letter(ax,'a',dx=-0.08)
ax=fig.add_subplot(gs[1,0])
u=AG[AG.gene_universe=='coordinate-eligible complete-case']; cols={'unadjusted':'#B0B0B0','promoter-adjusted':'#0072B2'}
cmpk=[('index-matched responses O1/P1 vs O2/P2','matched'),('crossed responses O1/P2 vs O2/P1','crossed')]
for mi,m in enumerate(marks):
    for ci_,(cmp_,cl) in enumerate(cmpk):
        for ai,adj in enumerate(['unadjusted','promoter-adjusted']):
            r=u[(u.mark==m)&(u.comparison==cmp_)&(u.covariates==adj)].iloc[0]; xx=mi*2.6+ci_*1.2+ai*0.38
            ax.bar(xx,r.rho,width=0.36,color=cols[adj],edgecolor='none'); ax.plot([xx,xx],[r.ci_low,r.ci_high],color='#27313D',lw=0.8)
ax.set_xticks([mi*2.6+ci_*1.2+0.19 for mi in range(3) for ci_ in range(2)]); ax.set_xticklabels(['M','C']*3)
for mi,m in enumerate(marks): ax.text(mi*2.6+0.79,0.115,m,ha='center',fontsize=7.3,fontweight='bold')
ax.axhline(0,color='#536779',lw=0.6); ax.set_ylim(-0.17,0.13); ax.set_ylabel('Gene-level agreement (ρ)')
ax.set_title('Library-pair response agreement\n(M, matched; C, crossed)',loc='left')
ax.legend(handles=[Patch(color=cols[k],label=k) for k in cols],loc='upper center',bbox_to_anchor=(0.5,-0.12),ncol=2,frameon=False,fontsize=7)
panel_letter(ax,'b',dx=-0.3)
ax=fig.add_subplot(gs[1,1])
p=PA[(PA.gene_universe=='coordinate-eligible complete-case')&(PA.comparison.str.startswith('index'))]
colls=['Hallmark','GO BP','Reactome']; mcol={'Kpy':'#0072B2','Kla':'#D8891C','Kac':'#2F95A3'}; mshape={'Kpy':'o','Kla':'s','Kac':'^'}
for m in marks:
    for k_,c_ in enumerate(colls):
        a=p[(p.mark==m)&(p.collection==c_)&(p.covariates=='unadjusted')].rho_across_pathways.item(); bb=p[(p.mark==m)&(p.collection==c_)&(p.covariates=='promoter-adjusted')].rho_across_pathways.item()
        xo=k_+{'Kpy':-0.2,'Kla':0,'Kac':0.2}[m]
        ax.annotate('',xy=(xo,bb),xytext=(xo,a),arrowprops=dict(arrowstyle='->',color=mcol[m],lw=1))
        ax.plot(xo,a,marker=mshape[m],mfc='white',mec=mcol[m],ms=4,ls=''); ax.plot(xo,bb,marker=mshape[m],color=mcol[m],ms=4,ls='')
ax.set_xticks(range(3)); ax.set_xticklabels(colls); ax.axhline(0,color='#536779',lw=0.6); ax.set_ylim(-0.05,0.55)
ax.set_ylabel('Pathway-level agreement (ρ)'); ax.set_title('Matched pathway agreement,\nunadjusted (open) → adjusted (filled)',loc='left')
ax.legend(handles=[Line2D([],[],marker=mshape[m],color=mcol[m],ls='',label=m) for m in marks],loc='upper center',bbox_to_anchor=(0.5,-0.12),frameon=False,fontsize=7,ncol=3)
panel_letter(ax,'c',dx=-0.3)
check(fig,'figures/Supplementary_Figure_normalization_reproducibility_v77.png')

