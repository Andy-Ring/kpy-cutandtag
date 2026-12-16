import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[2]))
import style

from pathlib import Path
import argparse
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);args=p.parse_args();out=args.out
a=pd.read_csv(out/'strata.csv');reg=pd.read_csv(out/'region.csv');sub=a[(a.norm=='CPM')&(a.pc==1)&(a.quartile!='all')]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42});fig,axes=plt.subplots(2,2,figsize=(8,6),sharex=True,sharey=True)
for i,geo in enumerate(['GSE315215','GSE295252']):
 for j,ind in enumerate([False,True]):
  ax=axes[j,i];z=sub[(sub.GEO==geo)&(sub.independent_baseline==ind)]
  for m,c,marker in [('Kpy','#0072B2','o'),('Kla','#D8891C','s'),('Kac','#2F95A3','^')]:ax.plot(range(1,5),z[m],color=c,marker=marker,label=m,lw=1.6)
  ax.axhline(0,color='.65',lw=.7);ax.set_xticks(range(1,5),['Q1','Q2','Q3','Q4']);ax.set_ylim(-.20,.14);ax.set_title('ABCD'[j*2+i],loc='left',fontsize=10)
  if i==0:ax.set_ylabel(('Mean response' if j==0 else 'O1/P1 response')+'\nPartial rank correlation')
  if j==1:ax.set_xlabel(('Oxamate RNA' if i==0 else '2-DG RNA')+' · baseline Kpy quartile')
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.5,1.01));fig.tight_layout(rect=(0,0,1,.94));fig.savefig(out/'Figure_6.png',dpi=300,bbox_inches='tight');plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(7.5,3.3),sharey=True);x=np.arange(3);order=['Hallmark','GO_BP','Reactome']
for ax,mark in zip(axes,['Kpy_Kla','Kpy_Kac']):
 for lab,off,c,name in [('all',-.18,'#0072B2','All genes'),('combined',.18,'#9baebf','Three cytobands excluded')]:
  z=reg[reg.removed==lab].set_index('collection').loc[order];ax.bar(x+off,z[mark],.36,color=c,label=name)
 ax.set_xticks(x,['Hallmark','GO','Reactome']);ax.set_title(mark.replace('_',' / '));ax.axhline(0,color='.5',lw=.7);ax.set_ylim(-.1,.75)
axes[0].set_ylabel('Spearman correlation');fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=2,frameon=False);fig.tight_layout(rect=(0,0,1,.88));fig.savefig(out/'Supplementary_6.png',dpi=300);plt.close(fig)
