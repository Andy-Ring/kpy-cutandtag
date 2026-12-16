from style import *
import pandas as pd,numpy as np
t=Path('plot/outputs')
c=pd.read_csv(t/'contrasts_by_sequencing_run.csv')
m=pd.read_csv(t/'run_adjusted_primary_models.csv').query("mark=='Kpy'")
w=pd.read_csv(t/'kpy_within_vs_cross_run.csv').iloc[0]
plt.rcParams.update({'font.size':8})
fig=plt.figure(figsize=(7.35,4.2),layout='constrained')
gs=fig.add_gridspec(2,2,width_ratios=[1,1.06],wspace=.09,hspace=.11)
a,b,d=fig.add_subplot(gs[:,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[1,1])
def panel(ax,label,labels,points,colors,xlabel,xlim):
 ax.axvline(0,color='#738696',lw=.8)
 for i,((x,l,h),col) in enumerate(zip(points,colors)):
  ax.errorbar(x,i,xerr=[[x-l],[h-x]],fmt='o',ms=4,capsize=2,lw=1.3,color=col)
 ax.set(yticks=range(len(labels)),yticklabels=labels,ylim=(len(labels)-.45,-.55),xlabel=xlabel,xlim=xlim)
 ax.set_title(label,loc='left',weight='bold',fontsize=10)
 ax.tick_params(length=2)
cols=['#0072B2','#D8891C','#2F95A3','#7A56A8']
panel(a,'A',[f"{r.mark}  {r.contrast}  ·  {'same' if r.within_run else 'cross'}" for r in c.itertuples()],c[['rho','ci_low','ci_high']].values,[cols[['Kpy','Kla','Kac'].index(i)] for i in c.mark],'Partial rank correlation with RNA',(-.11,.135))
for j in (3.5,7.5):a.axhline(j,lw=.6,color='#AAB5C1')
panel(b,'B',['Same run','Cross-run','Difference'],[[w[k+'_'+s] for s in ['point','lo','hi']] for k in ('within','cross','gap')],[cols[0],cols[0],cols[3]],'Mean Kpy correlation or difference',(-.08,.08))
panel(d,'C',['Primary','+ Index differences','+ Run differences'],m[['rho','ci_low','ci_high']].values,[cols[0]]*3,'Kpy–RNA partial rank correlation',(-.11,.01))
b.set_xticks([-.06,-.03,0,.03,.06]);d.set_xticks([-.10,-.075,-.05,-.025,0])
fig.savefig('plot/figures/Supplementary_Figure_S12.png')
