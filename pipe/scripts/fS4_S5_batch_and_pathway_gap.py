import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import style

"""Supplementary Figures S4 (library-index diagnostics) and S5 (pathway gaps).
Generated from the recorded figure steps; reads ../outputs, writes the figure into ../outputs/figures."""
import os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get("KPY_INPUTS", ROOT / "inputs")).resolve()
sys.path.insert(0, str(ROOT / "scripts")); from figstyle import *
os.makedirs(ROOT / "outputs" / "figures", exist_ok=True); os.chdir(ROOT / "outputs")
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from PIL import Image
R=str(INPUTS/'work')+'/'
marks=['Kpy','Kla','Kac']
pg=pd.read_csv('pathway_gap_shift_null.csv')
def check(fig,fn):
    fig.savefig(fn); found=render_check(fig,final_width_in=7.2,min_pt=7); f={k:v for k,v in found.items() if v}
    dpi=round(Image.open(fn).info.get("dpi",(0,))[0],1) or 400; print(fn,'width',round(Image.open(fn).size[0]/dpi,2),'in;',f or 'nothing found'); plt.close(fig)
apply_figure_style(sizes=(8,7,7))
models_=['unadjusted','baseline','sequence_ATAC','baseline_sequence_ATAC']; mlab=['none','baseline','seq.+\nATAC','all']
# Methods: Supplementary_Figure_pathway_gap.png
# 1. Condition-mean log2 ratio responses (pseudocount 0.1) on 19,823 complete-case genes, ranked per mark, residualised on ranked covariates (baseline chromatin; promoter sequence, external ATAC and gene structure; or all), as in V6.9.
# 2. Pathway effects: rank-biserial member-vs-complement statistics for MSigDB v2024.1.Hs Hallmark, GO BP and Reactome sets of 10-500 genes.
# 3. Top row: Spearman correlation of Kpy pathway effects with Kla (squares) or Kac (triangles) pathway effects.
# 4. Bottom row: gap = (Kpy-Kla) minus (Kpy-Kac); grey bar = 95th percentile of the gap when the Kpy residual profile is circularly shifted within chromosomes (1,000 shifts, Kla and Kac fixed), matching the one-sided test.
# 5. Filled diamond: Benjamini-Hochberg q < 0.05 across the 12 exploratory gaps; open diamond: q >= 0.05.
fig,axs=plt.subplots(2,3,figsize=(7.2,4.6),sharey='row',gridspec_kw=dict(wspace=0.08,hspace=0.45))
for a,col in enumerate(['Hallmark','GO','Reactome']):
    d=pg[pg.collection==col].set_index('model').loc[models_]; x=np.arange(4)
    ax=axs[0,a]
    ax.plot(x-0.1,d.Kpy_Kla,'s',color='#D8891C',ms=5.5,label='Kpy vs Kla'); ax.plot(x+0.1,d.Kpy_Kac,'^',color='#2F95A3',ms=5.5,label='Kpy vs Kac')
    ax.axhline(0,color='#536779',lw=0.8); ax.set_xticks(x); ax.set_xticklabels(mlab); ax.set_title(f'{col} ({int(d.n_terms.iloc[0]):,} terms)'); ax.set_xlim(-0.5,3.5); panel_letter(ax,'abc'[a])
    ax=axs[1,a]
    ax.hlines(d.null_gap_q95,x-0.28,x+0.28,color='#9A9A9A',lw=2.5,label='shift reference, 95%',zorder=1)
    sig=(d.q_gap_BH<0.05).values
    ax.plot(x[sig],d.gap[sig],'D',color='#27313D',ms=5,label='gap, q < 0.05',zorder=3)
    ax.plot(x[~sig],d.gap[~sig],'D',mfc='white',color='#27313D',ms=5,label='gap, q ≥ 0.05',zorder=3)
    ax.axhline(0,color='#536779',lw=0.8); ax.set_xticks(x); ax.set_xticklabels(mlab); ax.set_xlim(-0.5,3.5); panel_letter(ax,'def'[a])
    if a>0: axs[0,a].tick_params(labelleft=False); axs[1,a].tick_params(labelleft=False)
axs[0,0].set_ylabel('Correlation of\npathway effects'); axs[0,0].set_ylim(-0.45,0.78)
axs[1,0].set_ylabel('Gap: (Kpy–Kla) minus\n(Kpy–Kac)'); axs[1,0].set_ylim(0,1.05)
axs[0,2].legend(loc='upper right',fontsize=7,handletextpad=0.2,borderaxespad=0.2)
axs[1,1].legend(loc='upper right',fontsize=7,handletextpad=0.2,borderaxespad=0.2)
fig.text(0.5,0.0,'Covariates regressed out of gene-level responses',ha='center',fontsize=8)
check(fig,'figures/Supplementary_Figure_pathway_gap.png')
C={'Kpy':'#0072B2','Kla':'#D8891C','Kac':'#2F95A3'}; MK={'Kpy':'o','Kla':'s','Kac':'^'}
qc=pd.read_csv(R+'Kpy_V6_9_sequence_audit/library_depth_promoter_QC.csv').set_index('label')
bt=pd.read_csv('batch_diagnostics.csv'); br=pd.read_csv('batch_adjusted_RNA_models.csv')
def get(mk,qs): r=bt[(bt.mark==mk)&(bt.quantity==qs)].iloc[0]; return r.rho,r.lo,r.hi
# Methods: Supplementary_Figure_batch_diagnostics.png
# 1. Inputs: deposited promoter counts (GSE315216, 12 libraries) summed by gene, CPM per library; SRA spot totals per library.
# 2. a: deposited promoter-count rate = promoter count sum per million SRA spots (not a mapped-read yield or FRiP); plotted as log2(library 1 / library 2) per mark and condition.
# 3. b-c: Spearman correlations on 19,823 coordinate-eligible genes with complete sequence/ATAC covariates; index difference = mean of log2(CPM+1) differences, library 1 minus library 2, over oxamate and PBS.
# 4. c: index-matched (O1/P1 vs O2/P2) and crossed (O1/P2 vs O2/P1) response agreement, raw and after regressing ranks on promoter sequence, external ATAC and gene-structure covariates.
# 5. d: filled points, Kpy response partial rank correlation with RNA in the V6.9 fully adjusted model and after adding the three marks' index differences; open points, the Kpy index difference itself as the response in the fully adjusted model.
# 6. Error bars: pointwise 95% percentile intervals from 2,000 resamples of 5 Mb genomic blocks, conditional on the observed libraries; not biological-replicate intervals.
fig,axs=plt.subplots(2,2,figsize=(7.2,5.4),gridspec_kw=dict(hspace=0.62,wspace=0.55))
ax=axs[0,0]
for i,mk in enumerate(marks):
    for j,cond in enumerate(['Oxamate','PBS']):
        v=np.log2(qc.loc[f'{mk}_{cond}_rep1','counts_per_million_spots']/qc.loc[f'{mk}_{cond}_rep2','counts_per_million_spots'])
        ax.plot(i+(j-0.5)*0.25,v,MK[mk],color=C[mk],mfc=C[mk] if cond=='Oxamate' else 'white',ms=6,mew=1.3)
ax.axhline(0,color='#536779',lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels(marks); ax.set_xlim(-0.6,2.6)
ax.set_ylabel('log2(library 1 / library 2)'); ax.set_title('Promoter-count rate per SRA spot')
ax.plot([],[],'o',color='#536779',label='oxamate'); ax.plot([],[],'o',mfc='white',color='#536779',label='PBS'); ax.legend(loc='upper left',handletextpad=0.2,fontsize=7)
ax.margins(y=0.15); panel_letter(ax,'a')
ax=axs[0,1]
rows=[('index difference shared, (O1-O2) vs (P1-P2)','shared by oxamate\nand PBS'),('mean index difference vs CpG_OE_all','vs promoter\nCpG o/e'),('mean index difference vs ATAC_mean_all','vs external\nATAC signal')]
for k,(qq,lab) in enumerate(rows):
    for i,mk in enumerate(marks):
        r,lo,hi=get(mk,qq); ax.errorbar(r,k+(i-1)*0.22,xerr=[[r-lo],[hi-r]],fmt=MK[mk],color=C[mk],ms=4.5,capsize=2,lw=1,label=mk if k==0 else None)
ax.axvline(0,color='#536779',lw=0.8); ax.set_yticks(range(3)); ax.set_yticklabels([l for _,l in rows]); ax.invert_yaxis(); ax.set_ylim(2.5,-0.75)
ax.set_xlabel('Spearman correlation'); ax.set_title('Index difference correlates with promoter context'); ax.margins(x=0.08)
ax.legend(loc='upper center',ncol=3,fontsize=7,handletextpad=0.1,columnspacing=0.8,bbox_to_anchor=(0.5,1.0)); panel_letter(ax,'b')
ax=axs[1,0]
lab=['matched','matched,\nadjusted','crossed','crossed,\nadjusted']
qs=['indexed agreement, O1/P1 vs O2/P2','indexed agreement, O1/P1 vs O2/P2 | sequence+ATAC+gene covariates','crossed agreement, O1/P2 vs O2/P1','crossed agreement, O1/P2 vs O2/P1 | sequence+ATAC+gene covariates']
for k,qq in enumerate(qs):
    for i,mk in enumerate(marks):
        r,lo,hi=get(mk,qq); ax.errorbar(k+(i-1)*0.22,r,yerr=[[r-lo],[hi-r]],fmt=MK[mk],color=C[mk],ms=4.5,capsize=2,lw=1)
ax.axhline(0,color='#536779',lw=0.8); ax.set_xticks(range(4)); ax.set_xticklabels(lab); ax.set_ylabel('Spearman correlation\nbetween response contrasts')
ax.set_title('Crossed contrasts reflect index structure'); ax.margins(x=0.06); ax.set_ylim(-0.19,0.13); panel_letter(ax,'c')
ax=axs[1,1]
items=[('ox','Kpy','V6.9 fully adjusted','oxamate, primary model'),('ox','Kpy','+ batch differences (3 marks)','oxamate, + index diff.'),
       ('dg','Kpy','V6.9 fully adjusted','2-DG, primary model'),('dg','Kpy','+ batch differences (3 marks)','2-DG, + index diff.'),
       ('ox','Kpy_batch','batch difference itself vs RNA (fully adjusted)','oxamate, index diff. itself'),('dg','Kpy_batch','batch difference itself vs RNA (fully adjusted)','2-DG, index diff. itself')]
for k,(rna,mk,mod,l) in enumerate(items):
    r=br[(br.RNA==rna)&(br.mark==mk)&(br.model==mod)].iloc[0]
    ax.errorbar(r.rho,k,xerr=[[r.rho-r.ci_low],[r.ci_high-r.rho]],fmt='o',color=C['Kpy'],mfc='white' if mk=='Kpy_batch' else C['Kpy'],ms=5,capsize=2,lw=1)
ax.axvline(0,color='#536779',lw=0.8); ax.set_yticks(range(len(items))); ax.set_yticklabels([i[3] for i in items]); ax.invert_yaxis()
ax.set_xlabel('Kpy partial rank correlation with RNA'); ax.set_title('Index adjustment attenuates Kpy–RNA association'); ax.margins(x=0.1); panel_letter(ax,'d')
check(fig,'figures/Supplementary_Figure_batch_diagnostics.png')
