import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.text import Text
from pathlib import Path
import re
ink='#27313D'
mpl.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'#AAB5C1','axes.titlecolor':ink,'pdf.fonttype':42,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'axes.prop_cycle':mpl.cycler(color=['#0072B2','#D8891C','#2F95A3','#7A56A8'])})
native_save=Figure.savefig
def draw(self,fn,*args,**kw):
 if not str(fn).endswith('.png'):return native_save(self,fn,*args,**kw)
 for ax in self.axes:
  ax.set_axisbelow(True)
  for s in ax.spines.values():s.set_color('#AAB5C1');s.set_linewidth(.65)
  if ax.axison and len(ax.get_yticks()) and len(ax.get_xticks()):
   horizontal=any(len(t.get_text())>7 for t in ax.get_yticklabels()) or 'forest' in str(fn) or 'Figure_3.png' in str(fn) or 'comparators' in str(fn)
   ax.grid(False); ax.grid(True,axis='x' if horizontal else 'y',color='#DCE3E8',lw=.48)
  for title in [ax.title,ax._left_title,ax._right_title]:
   a=title.get_text()
   if not a:continue
   if a.startswith(("Recalibration reproduces","Estimates track","No null dataset","All 54 fully","Index adjustment attenuates","Index difference correlates","Control library and baseline")):title.set_text("")
   if a in ['Count rate by index','Index difference','Treatment contrasts','Crossed contrasts reflect index structure']: title.set_text('')
   title.set_color(ink)
   if len(a)==1:title.set_fontweight('bold')
  for t in ax.texts:
   if re.fullmatch('[a-fA-F]',t.get_text()):t.set_weight('bold');t.set_color(ink)
 for t in self.findobj(Text):
  if t.get_color() in ['black','k','#000000']:t.set_color(ink)
 kw.update(bbox_inches='tight',pad_inches=.09,facecolor='white',dpi=450)
 native_save(self,fn,*args,**kw)
 kw['dpi']=300
 native_save(self,Path(fn).with_suffix('.pdf'),**kw)
Figure.savefig=draw
