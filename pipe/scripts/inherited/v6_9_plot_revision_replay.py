import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[2]))
import style

from pathlib import Path
import argparse,numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=a.root;o=a.out;o.mkdir(exist_ok=True,parents=True)
d=r/'Kpy_V6_9_diagnostics';s=r/'Kpy_V6_9_sequence_audit';m=r/'muse_repro_audit/reproducibility-package-v6.5/regenerated-tables';w=r/'Kpy_V6_8/phase_ix'; i=r/'Kpy_V6_9_integration';plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'figure.dpi':120}); colors=['#0072B2','#D8891C','#2F95A3']; marks=['Kpy','Kla','Kac']; coll=['Hallmark','GO','Reactome']
def save(f,n): f.savefig(o/f'Figure_{n}.png',dpi=300,bbox_inches='tight',facecolor='white');plt.close(f)
def panel(ax,letter):ax.set_title(letter,loc='left',fontweight='bold',fontsize=11)
def forest(ax,x,lo,hi,y,c):ax.errorbar(x,y,xerr=[np.array(x)-np.array(lo),np.array(hi)-np.array(x)],fmt='o',color=c,capsize=2,ms=4);ax.axvline(0,color='.5',lw=.8)
f,aa=plt.subplots(1,2,figsize=(8.4,3.4),layout='constrained');t=pd.read_csv(m/'Figure_1/replicate_correlations.csv');levels=['All symbols','Hallmark','GO_BP','Reactome'];x=np.arange(4)
for ax,match,lab in zip(aa,['same_number','swapped'],['A','B']):
 for j,k in enumerate(marks):
  v=t[(t.modification==k)&(t.matching==match)].set_index('level').loc[levels].rho;ax.bar(x+(j-1)*.24,v,.23,color=colors[j],label=k)
 ax.axhline(0,color='.5',lw=.8);ax.set(xticks=x,xticklabels=['Genes','Hallmark','GO BP','Reactome'],ylim=(-.75,.65),ylabel='Spearman correlation' if lab=='A' else '',title='Indexed assignment' if lab=='A' else 'Crossed assignment');ax.tick_params(axis='x',rotation=20);panel(ax,lab)
aa[0].legend(frameon=False,ncol=3,fontsize=8,loc='lower left');save(f,1)
f,aa=plt.subplots(1,2,figsize=(8.4,3.4),layout='constrained');z=pd.read_csv(r/'Kpy_V6_7/region.csv');z['collection']=z.collection.replace({'GO_BP':'GO'});x=np.arange(3)
for j,(key,l,c) in enumerate([('Kpy_Kla','Kpy–Kla',colors[0]),('Kpy_Kac','Kpy–Kac',colors[1])]):
 for off,rm,pat in [(-.07,'all',''),(.07,'combined','//')]:
  v=z[z.removed==rm].set_index('collection').loc[coll,key];aa[0].bar(x+(j-.5)*.40+off,v,.13,color=c,hatch=pat,edgecolor="white",label=l+(' full' if rm=='all' else ' excluded'))
aa[0].set(xticks=x,xticklabels=coll,ylabel='Pathway-effect Spearman correlation',title='',ylim=(-.4,.8));aa[0].legend(fontsize=7,frameon=False);panel(aa[0],'A');q=pd.read_csv(i/'pathway_covariate_sensitivity.csv');modes=['unadjusted','baseline','sequence_ATAC','baseline_sequence_ATAC'];labels=['Unadjusted','Baseline','Sequence, ATAC, structure','All covariates'];
for j,mode in enumerate(modes):aa[1].bar(x+(j-1.5)*.20,q[q.model==mode].set_index('collection').loc[coll,'Kpy_Kla'],.19,label=labels[j],color=['#0072B2','#D8891C','#2F95A3','#7A56A8'][j])
aa[1].set(xticks=x,xticklabels=coll,ylim=(-.4,.8),title='');aa[1].legend(fontsize=7,frameon=False,loc='lower left');panel(aa[1],'B');[ax.axhline(0,color='.5',lw=.8) for ax in aa];save(f,2)
f,aa=plt.subplots(1,2,figsize=(8.4,3.8),layout='constrained');q=pd.read_csv(s/'sequence_ATAC_models.csv');v=q[(q.contrast=='mean')&(q.RNA=='ox')];x=np.arange(3);mode=['attributes','all_promoter_sequence','all_promoter_sequence_ATAC'];label=['Gene attributes','+ Sequence','+ ATAC'];
for j,k in enumerate(marks):
 t=v[v.mark==k].set_index('model').loc[mode];aa[0].errorbar(x+(j-1)*.11,t.rho,yerr=[t.rho-t.ci_low,t.ci_high-t.rho],fmt='o-',color=colors[j],capsize=2,label=k)
aa[0].set(xticks=x,xticklabels=label,ylabel='Partial rank correlation',ylim=(-.20,.13),title='Mean oxamate contrast');aa[0].tick_params(axis='x',rotation=15);aa[0].legend(frameon=False,ncol=3,fontsize=8);panel(aa[0],'A');aa[0].axhline(0,color='.5',lw=.8)
t=q[(q.RNA=='ox')&(q.mark=='Kpy')&(q.baseline=='separate')];idx=['11','12','21','22'];
for j,(mode,lab) in enumerate([('attributes','Gene attributes'),('all_promoter_sequence_ATAC','+ Sequence and ATAC')]):
 v=t[t.model==mode].set_index('contrast').loc[idx];forest(aa[1],v.rho,v.ci_low,v.ci_high,np.arange(4)+(j-.5)*.19,colors[j]);aa[1].plot([],[],'o',color=colors[j],label=lab)
aa[1].set(yticks=np.arange(4),yticklabels=['O1/P1','O1/P2','O2/P1','O2/P2'],xlabel='Partial rank correlation',title='Separate-baseline Kpy models');aa[1].invert_yaxis();aa[1].set_ylim(4.25,-.5);aa[1].legend(frameon=False,fontsize=7,loc='lower left');panel(aa[1],'B');save(f,3)
f,ax=plt.subplots(figsize=(7.7,4.7),layout='constrained');t=pd.read_csv(i/'fully_adjusted_controls.csv');order=['2-DG','torin','tunicamycin','GSE271951_H2O2_WT_rescue','GSE271951_H2O2_vector','GSE271951_arsenite_WT_rescue','GSE271951_arsenite_vector','GSE249158_TG_single','GSE249158_GD_single'];t=t.set_index('dataset').loc[order];y=np.arange(len(t));forest(ax,t.external_rho,t.external_low,t.external_high,y-.18,colors[1]);forest(ax,t.ox_rho,t.ox_low,t.ox_high,y,colors[0]);forest(ax,t.ox_cond_rho,t.ox_cond_low,t.ox_cond_high,y+.18,colors[2]);
for lab,c in zip(['Comparator RNA','Oxamate RNA','Oxamate RNA | comparator'],[colors[1],colors[0],colors[2]]):ax.plot([],[],'o',color=c,label=lab)
ax.set(yticks=y,yticklabels=['2-DG','Torin 1','Tunicamycin','H₂O₂, rescue','H₂O₂, vector','Arsenite, rescue','Arsenite, vector','Thapsigargin*','Glucose deprivation*'],xlabel='Kpy partial rank correlation');ax.invert_yaxis();ax.legend(frameon=False,fontsize=8,loc='lower right');save(f,4)
f,aa=plt.subplots(1,2,figsize=(8.8,3.6),layout='constrained',sharey=True);q=pd.read_csv(d/'unified_bootstrap.csv').query('cutoff==0 and block_Mb==5');q2=pd.read_csv(i/'fully_adjusted_differences.csv')
for ax,df,lc,hc,lab in [(aa[0],q,'CI_low','CI_high','Basic model'),(aa[1],q2,'ci_low','ci_high','Sequence and ATAC adjusted')]:
 for j,g in enumerate(['ox','dg']):
  t=df[df.RNA==g];forest(ax,t.difference,t[lc],t[hc],np.arange(3)+(j-.5)*.24,colors[j]);ax.plot([],[],'o',color=colors[j],label='Oxamate RNA' if j==0 else '2-DG RNA')
 ax.set(title=lab,xlabel='Difference in partial rank correlations',xlim=(-.29,.05),yticks=np.arange(3),yticklabels=q[q.RNA=='ox'].contrast)
aa[0].invert_yaxis();aa[1].legend(frameon=False,fontsize=8,loc='lower left');save(f,5)
import shutil;shutil.copy2(r/'Kpy_V6_7/Figure_6.png',o/'Figure_6.png')
f=plt.figure(figsize=(10.6,7.0),layout='constrained');g=f.add_gridspec(2,3);aa=[f.add_subplot(g[0,j]) for j in range(3)]+[f.add_subplot(g[1,:2]),f.add_subplot(g[1,2])];wet=pd.read_csv(w/'figure4_fold_changes.csv');locus=pd.read_csv(w/'locus_mapping.csv');py=pd.read_csv(w/'pyruvate.csv');ax=aa[0];x=np.arange(3);ax.errorbar(x,py['mean'],yerr=py.SD,fmt='o-',color=colors[0],capsize=3);ax.scatter(np.repeat(x,3),py[['rep1','rep2','rep3']].to_numpy().flatten(),s=15,color='.3');ax.set(xticks=x,xticklabels=py.dose,ylabel='Relative intracellular pyruvate',ylim=(0,3.1),title='Oxamate, 24 h');panel(ax,'A');ax=aa[1];x=np.arange(7)
for j,c in enumerate(['Kpy','Kla','Kac','luciferase']):ax.scatter(x+(j-1.5)*.16,wet[c],label=c,color=([*colors,'#7A56A8'])[j],s=18)
ax.axhline(1,color='.6',lw=.8);ax.axvline(2.5,color='.6',ls=':');ax.set(xticks=x,xticklabels=wet.gene,ylabel='Fold change',ylim=(0,2.6),title='Modifications and reporter');ax.tick_params(axis='x',rotation=45,labelsize=7);ax.legend(frameon=False,fontsize=7,ncol=2,loc='upper left');panel(ax,'B');ax=aa[2];ax.scatter(x,wet.RNA,marker='o',color='.2');ax.set(yscale='log',ylim=(.001,4),xticks=x,xticklabels=wet.gene,ylabel='RNA fold change (log scale)',title='RNA qPCR');ax.tick_params(axis='x',rotation=45,labelsize=7);ax.axhline(1,color='.6',lw=.8);ax.axvline(2.5,color='.6',ls=':');panel(ax,'C');ax=aa[3];v=locus[locus.condition=='Oxamate'].sort_values('Kpy_resid_pct');ax.axvline(50,color='.6',ls='--');ax.axhline(50,color='.6',ls='--');ax.scatter(v.Kpy_resid_pct,v.RNA_resid_pct,color=colors[0]);
for j,rr in enumerate(v.itertuples()):ax.annotate(rr.gene,(rr.Kpy_resid_pct,rr.RNA_resid_pct),xytext=(0,-16-12*(j%2)),textcoords='offset points',ha='center',fontsize=8,arrowprops={'arrowstyle':'-','lw':.6,'color':'.5'})
ax.set(xlim=(0,105),ylim=(0,105),xlabel='Kpy residual percentile',ylabel='RNA residual percentile',title='Four selected oxamate loci');panel(ax,'D');ax=aa[4];v=locus.copy();v['label']=v.gene+' ('+v.condition+')';y=np.arange(len(v));ax.scatter(v.quartile,y,c=[colors[0] if c=='Oxamate' else colors[1] for c in v.condition]);ax.set(xticks=[1,2,3,4],xticklabels=['Q1','Q2','Q3','Q4'],yticks=y,yticklabels=v.label,xlim=(.6,4.4),xlabel='Baseline Kpy quartile');ax.invert_yaxis();panel(ax,'E');save(f,7)
# New supplementary figures; no prior internal panel labels.
f,aa=plt.subplots(1,3,figsize=(9,3),layout='constrained');q=pd.read_csv(i/'pathway_covariate_effects.csv');
for j,c in enumerate(coll):
 t=q[(q.collection==c)&(q.model=='unadjusted')];aa[j].scatter(t.Kpy,t.Kla,s=5 if j else 13,alpha=.4,color=colors[0]);aa[j].axhline(0,color='.7',lw=.7);aa[j].axvline(0,color='.7',lw=.7);aa[j].set(title=c,xlabel='Kpy rank-biserial effect',ylabel='Kla rank-biserial effect' if j==0 else '')
f.savefig(o/'Supplementary_Figure_S1.png',dpi=300,bbox_inches='tight');plt.close(f)
if (m/'Figure_4/signal_and_region_sensitivity.csv').exists():
    f,ax=plt.subplots(figsize=(7,4.4),layout='constrained');t=pd.read_csv(m/'Figure_4/signal_and_region_sensitivity.csv');ax.errorbar(t.odds_ratio,np.arange(len(t)),xerr=[t.odds_ratio-t.or_ci_low,t.or_ci_high-t.odds_ratio],fmt='o',color=colors[0],capsize=2);ax.axvline(1,color='.5',lw=.8);ax.set(yticks=np.arange(len(t)),yticklabels=t.setting,xlabel='Odds ratio (joint relative increase)');ax.invert_yaxis();f.savefig(o/'Supplementary_Figure_S2.png',dpi=300,bbox_inches='tight');plt.close(f)
else: print('Supplementary Figure S2 skipped: V6.5 table Figure_4/signal_and_region_sensitivity.csv not available')
f,ax=plt.subplots(figsize=(7,3.7),layout='constrained');t=pd.read_csv(d/'unified_external_background.csv').query('model=="primary" and matching=="baseline_RNA"');labels=[r.rule.replace('_',' ').capitalize()+' · '+('all four' if r.candidate_rule.startswith('all') else 'indexed') for r in t.itertuples()];y=np.arange(len(t));ax.errorbar(t.expected,y,xerr=[t.expected-t.null_low,t.null_high-t.expected],fmt='o',color=colors[0],capsize=3,label='Matched background');ax.scatter(t.observed,y,marker='x',color=colors[1],label='Observed');ax.set(yticks=y,yticklabels=labels,xlabel='Number of direction-concordant genes');ax.invert_yaxis();ax.legend(frameon=False);f.savefig(o/'Supplementary_Figure_S3.png',dpi=300,bbox_inches='tight');plt.close(f)
