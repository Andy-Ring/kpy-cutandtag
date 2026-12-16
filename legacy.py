from pathlib import Path
import numpy as np,pandas as pd,json,sys,re
def raw(id,p):return next(Path('pipe/inputs/work/files').glob(p)) if 'MSig' in id else Path('geo/cyto.gz') if 'UCSC' in id else next(Path('geo').glob(id+'*csv.gz'))
CFG=dict(pathway_min=10,pathway_max=500,seed=20261019,pseudocount=.1,primary_threshold=.4,pathway_permutations=1000,block_permutations=1000000,region_min_contributors=5,signal_filters=[5,10,20])
o=Path('audit/legacy');f=o/'Figure_1';f.mkdir(exist_ok=True,parents=True)
MODS=['Kpy','Kla','Kac']
COLS=[f'{m}_{c}_rep{r}' for m in MODS for c in ['Oxamate','PBS'] for r in [1,2]]
source=pd.read_csv(raw('GSE315216','*.csv.gz'),keep_default_na=False)
if not set(COLS+['SYMBOL','seqnames','start','end']).issubset(source):raise ValueError('Unexpected promoter-table schema')
audit=[('source_rows',len(source)),('exact_duplicate_rows',int(source.duplicated().sum()))]
d=source.drop_duplicates().copy();d['SYMBOL']=d.SYMBOL.astype(str).str.strip()
audit.append(('blank_symbols_excluded',int(d.SYMBOL.eq('').sum())));d=d[d.SYMBOL.ne('')].copy()
d[COLS]=d[COLS].apply(pd.to_numeric,errors='raise')
if not np.isfinite(d[COLS]).all().all() or (d[COLS]<0).any().any():raise ValueError('Invalid promoter counts')
for c in ['start','end']:d[c]=pd.to_numeric(d[c],errors='raise')
if (d.end<d.start).any():raise ValueError('Reversed promoter intervals')
# Use ONE baseline-selected locus per symbol across all libraries in the alternative aggregation.
# Score within each mark to avoid ranking promoters by antibody-scale differences.
baseline=[f'{m}_PBS_rep{r}' for m in MODS for r in [1,2]]
d['_baseline_score']=(d[baseline].div(d[baseline].sum(),axis=1)*1e6).mean(axis=1)
representative=d.sort_values(['SYMBOL','_baseline_score','seqnames','start','end'],ascending=[True,False,True,True,True],kind='stable').drop_duplicates('SYMBOL')
counts=d.groupby('SYMBOL',sort=True)[COLS].sum();counts.index.name='gene'
fixed=representative.set_index('SYMBOL')[COLS].reindex(counts.index)
if (counts.sum()<=0).any():raise ValueError('Empty count library')
# Counting totals are the sum of deposited promoter rows, not total mapped reads.
cpm=counts.div(counts.sum(),axis=1)*1e6
coords=representative[['SYMBOL','seqnames','start','end']].rename(columns={'SYMBOL':'gene'}).copy()
chrom_n=d.groupby('SYMBOL').seqnames.nunique();locus_n=d.groupby('SYMBOL').size()
coords['chromosomes_per_symbol']=coords.gene.map(chrom_n);coords['promoter_records']=coords.gene.map(locus_n)
coords['coordinate_eligible']=(coords.chromosomes_per_symbol.eq(1)&coords.seqnames.str.fullmatch(r'chr(?:[0-9]+|X|Y)',na=False))
coords['position_rule']='highest mean baseline CPM across marks; same locus for all libraries'
counts.to_csv(f/'gene_counts.csv');coords.to_csv(f/'gene_coordinates.csv',index=False)
import numpy as np,pandas as pd
from scipy import sparse,stats

def bh(p):
 p=np.asarray(p,float);out=np.full(len(p),np.nan);good=np.isfinite(p);v=p[good]
 if np.any((v<0)|(v>1)):raise ValueError('Invalid P values')
 order=np.argsort(v);q=np.minimum.accumulate((v[order]*len(v)/np.arange(1,len(v)+1))[::-1])[::-1]
 x=np.empty(len(v));x[order]=np.minimum(q,1);out[good]=x;return out

class Pathways:
 def __init__(self,genes,definitions,minimum=10,maximum=500):
  self.genes=list(genes);ix={g:i for i,g in enumerate(genes)};rows=[];cols=[];records=[]
  for ontology,terms in definitions.items():
   for term,gs in sorted(terms.items()):
    idx=sorted(ix[g] for g in set(gs) if g in ix)
    if minimum<=len(idx)<=maximum and len(idx)<len(genes):
     k=len(records);rows.extend([k]*len(idx));cols.extend(idx);records.append((ontology,term,len(idx)))
  self.meta=pd.DataFrame(records,columns=['ontology','term','n_in'])
  self.matrix=sparse.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(records),len(genes)))
  self.n=self.meta.n_in.to_numpy();self.N=len(genes)
 def effects(self,x):
  ranks=stats.rankdata(x);u=self.matrix@ranks-self.n*(self.n+1)/2
  return 2*u/(self.n*(self.N-self.n))-1
 def test(self,x,metric):
  x=np.asarray(x,float)
  if len(x)!=self.N or not np.isfinite(x).all():raise ValueError('Nonfinite or inconsistent test universe')
  n=self.n;m=self.N-n;ranks=stats.rankdata(x);u=self.matrix@ranks-n*(n+1)/2
  _,ties=np.unique(x,return_counts=True);tie=np.sum(ties.astype(float)**3-ties)
  sd=np.sqrt(n*m/12*((self.N+1)-tie/(self.N*(self.N-1))))
  z=np.divide(np.maximum(np.abs(u-n*m/2)-0.5,0),sd,out=np.zeros(len(n)),where=sd>0)
  p=2*stats.norm.sf(z);df=self.meta.copy();df['metric']=metric;df['effect']=2*u/(n*m)-1;df['p']=p
  df['q']=df.groupby('ontology',sort=False).p.transform(bh);return df

def correlation(x,y):
 x=np.asarray(x);y=np.asarray(y);ok=np.isfinite(x)&np.isfinite(y)
 if ok.sum()<3 or np.ptp(x[ok])==0 or np.ptp(y[ok])==0:return np.nan
 return float(stats.spearmanr(x[ok],y[ok]).statistic)

def read_definitions():
    definitions={}
    for ont,pattern in [('Hallmark','h.all*.gmt'),('GO_BP','c5.go.bp*.gmt'),('Reactome','c2.cp.reactome*.gmt')]:
        terms={}
        for line in raw('MSigDB 2024.1.Hs',pattern).read_text().splitlines():
            fields=line.split('\t');terms[fields[0]]=set(fields[2:])
        definitions[ont]=terms
    return definitions

def screen(g,definitions,metrics=None):
    p=Pathways(g.index,definitions,CFG['pathway_min'],CFG['pathway_max'])
    metrics=metrics or [f'{m}_{s}' for m in ['Kpy','Kla','Kac'] for s in ['mean','rep1','rep2']]+['Kpy_minus_Kla']
    return p,pd.concat([p.test(g[k],k) for k in metrics],ignore_index=True)

def display_name(term):
    label=re.sub(r'^(HALLMARK_|REACTOME_|GOBP_|GO_)','',str(term)).replace('_',' ').capitalize()
    replacements={'E2f':'E2F','G2m':'G2M','Myc':'MYC','Mtorc1':'mTORC1','Tgf beta':'TGF-β','Uv':'UV','Mrna':'mRNA','Dna':'DNA','rna':'RNA','robo':'ROBO'}
    for key,value in replacements.items():label=re.sub(r'\b'+re.escape(key)+r'\b',value,label,flags=re.IGNORECASE)
    return label

def make_effects(count_table,pseudocount):
    z=count_table.div(count_table.sum(),axis=1)*1e6
    g=pd.DataFrame(index=z.index)
    for m in MODS:
        for rep in [1,2]:g[f'{m}_rep{rep}']=np.log2((z[f'{m}_Oxamate_rep{rep}']+pseudocount)/(z[f'{m}_PBS_rep{rep}']+pseudocount))
        a=z[[f'{m}_Oxamate_rep{r}' for r in [1,2]]].mean(axis=1);b=z[[f'{m}_PBS_rep{r}' for r in [1,2]]].mean(axis=1)
        g[f'{m}_mean']=np.log2((a+pseudocount)/(b+pseudocount))
        g[f'{m}_mean_log_ratios']=g[[f'{m}_rep{r}' for r in [1,2]]].mean(axis=1)
        g[f'{m}_swapped1']=np.log2((z[f'{m}_Oxamate_rep1']+pseudocount)/(z[f'{m}_PBS_rep2']+pseudocount))
        g[f'{m}_swapped2']=np.log2((z[f'{m}_Oxamate_rep2']+pseudocount)/(z[f'{m}_PBS_rep1']+pseudocount))
        mc=[f'{m}_{c}_rep{r}' for c in ['Oxamate','PBS'] for r in [1,2]]
        g[f'{m}_CPM']=z[mc].mean(axis=1);g[f'{m}_detected']=z[mc].gt(0).sum(axis=1)
        g[f'{m}_PBS_CPM']=b;g[f'{m}_PBS_detected']=z[[f'{m}_PBS_rep{r}' for r in [1,2]]].gt(0).sum(axis=1)
    g['Kpy_minus_Kla']=g.Kpy_mean-g.Kla_mean
    return g

g=make_effects(counts,CFG['pseudocount'])
definitions=read_definitions()
pathways,pathway_tests=screen(g,definitions)

correlations=[];fits=[]
for mod in MODS:
    for level,mask in [('All symbols',np.ones(len(g),bool)),('Detected in all four',g[f'{mod}_detected'].eq(4).to_numpy())]:
        sub=g.loc[mask];correlations.append((mod,level,len(sub),correlation(sub[f'{mod}_rep1'],sub[f'{mod}_rep2']),'same_number'))
    correlations.append((mod,'All symbols',len(g),correlation(g[f'{mod}_swapped1'],g[f'{mod}_swapped2']),'swapped'))
    for ont,ss in pathway_tests.groupby('ontology',sort=False):
        wide=ss.pivot(index='term',columns='metric',values='effect');x=wide[f'{mod}_rep1'];y=wide[f'{mod}_rep2']
        correlations.append((mod,ont,len(wide),correlation(x,y),'same_number'))
        fit=stats.linregress(x,y);fits.append((mod,ont,fit.slope,fit.intercept,x.min(),x.max()))
correlations=pd.DataFrame(correlations,columns=['modification','level','n','rho','matching'])
fits=pd.DataFrame(fits,columns=['modification','ontology','slope','intercept','x_min','x_max'])
# Only labels chosen by a fixed display rule; do not insert expected biological findings.
hall=pathway_tests.query("ontology=='Hallmark'").pivot(index='term',columns='metric',values=['effect','q'])
label_order=hall.sort_values(('q','Kpy_mean')).head(3).index
label_terms=pd.DataFrame({'term':label_order,'label':[display_name(t) for t in label_order]})

# Export BOTH analytical matches at every pathway before any plotting.
matching_tables=[]
for mod in MODS:
    for matching,first,second in [('same_number',f'{mod}_rep1',f'{mod}_rep2'),('swapped',f'{mod}_swapped1',f'{mod}_swapped2')]:
        matched=pathways.meta.copy();matched['comparison1_effect']=pathways.effects(g[first]);matched['comparison2_effect']=pathways.effects(g[second]);matched['matching']=matching;matched['modification']=mod;matching_tables.append(matched)
        if matching=='swapped':
            for ont,grp in matched.groupby('ontology',sort=False):
                correlations.loc[len(correlations)]=[mod,ont,len(grp),correlation(grp.comparison1_effect,grp.comparison2_effect),matching]
matching_effects=pd.concat(matching_tables,ignore_index=True)
g.to_csv(f/'gene_effects.csv')
for name,x in [('replicate_correlations',correlations),('pathway_tests',pathway_tests),('audit',pd.DataFrame(audit))]:x.to_csv(o/(name+'.csv'),index=False)
if 'null' in sys.argv:
 matching_gate=correlations.loc[correlations.modification.eq('Kpy')&correlations.level.isin(['Hallmark','GO_BP','Reactome'])].pivot(index='level',columns='matching',values='rho').reset_index()
 matching_gate['positive_under_both_matchings']=matching_gate.same_number.gt(0)&matching_gate.swapped.gt(0)
 matching_gate['interpretation']=np.where(matching_gate.positive_under_both_matchings,'Positive agreement under both analytical matchings; assess nulls and design limits separately.','Agreement depends on analytical matching. Do not claim matching-independent reproducibility from these data.')
 
 # All null schemes use the SAME coordinate-eligible universe and the same fixed pathway membership.
 ordered=coords.loc[coords.coordinate_eligible].sort_values(['seqnames','start','end','gene'])
 ng=g.reindex(ordered.gene).copy();ng.index.name='gene'
 npw=Pathways(ng.index,definitions,CFG['pathway_min'],CFG['pathway_max'])
 xrank=stats.rankdata(ng.Kpy_rep1);yrank=stats.rankdata(ng.Kpy_rep2)
 def effects_from_ranks(r):return 2*(npw.matrix@r-npw.n*(npw.n+1)/2)/(npw.n*(npw.N-npw.n))-1
 ont_masks={o:npw.meta.ontology.eq(o).to_numpy() for o in npw.meta.ontology.unique()}
 ox=effects_from_ranks(xrank);oy=effects_from_ranks(yrank)
 observed={o:correlation(ox[mask],oy[mask]) for o,mask in ont_masks.items()}
 chromgroups=[np.flatnonzero(ordered.seqnames.to_numpy()==chrom) for chrom in ordered.seqnames.unique()]
 # Baseline strata avoid conditioning strata on treatment response.
 strata=[]
 for det,grp in ng.groupby('Kpy_PBS_detected',sort=True):
     ix=ng.index.get_indexer(grp.index);binid=pd.qcut(np.log2(grp.Kpy_PBS_CPM+CFG['pseudocount']),10,labels=False,duplicates='drop').fillna(0).to_numpy()
     strata.extend(ix[binid==b] for b in np.unique(binid))
 
 nullrows=[];summary=[]
 for matching,first,second in [('same_number','Kpy_rep1','Kpy_rep2'),('swapped','Kpy_swapped1','Kpy_swapped2')]:
     xrank=stats.rankdata(ng[first]);yrank=stats.rankdata(ng[second])
     ox=effects_from_ranks(xrank);oy=effects_from_ranks(yrank)
     observed={o:correlation(ox[mask],oy[mask]) for o,mask in ont_masks.items()}
     for scheme in ['unrestricted','baseline_matched','chromosome_circular']:
         rng=np.random.default_rng(CFG['seed']);values=[]
         for draw in range(CFG['pathway_permutations']):
             permutation=np.arange(len(ng))
             if scheme=='unrestricted':permutation=rng.permutation(permutation)
             elif scheme=='baseline_matched':
                 for ix in strata:permutation[ix]=rng.permutation(ix)
             else:
                 for ix in chromgroups:permutation[ix]=np.roll(ix,int(rng.integers(len(ix))))
             a=effects_from_ranks(xrank[permutation]);b=effects_from_ranks(yrank[permutation])
             values.append([correlation(a[mask],b[mask]) for mask in ont_masks.values()])
         values=np.asarray(values)
         for j,ont in enumerate(ont_masks):
             v=values[:,j]
             if not np.isfinite(v).all():raise ValueError('Undefined null correlations')
             emp=(1+np.count_nonzero(v>=observed[ont]))/(len(v)+1)
             summary.append((matching,scheme,ont,npw.N,int(ont_masks[ont].sum()),observed[ont],np.median(v),*np.quantile(v,[.025,.975]),emp,len(v)))
             nullrows.extend((matching,scheme,ont,i+1,float(value)) for i,value in enumerate(v))
         print('Completed',matching,scheme,flush=True)
 null_summary=pd.DataFrame(summary,columns=['matching','scheme','ontology','universe','n_pathways','observed_rho','null_median','null_low','null_high','empirical_p','draws'])
 null_summary['q_across_all_matching_scheme_ontology_tests']=bh(null_summary.empirical_p)
 null_draws=pd.DataFrame(nullrows,columns=['matching','scheme','ontology','draw','rho']);null_summary.to_csv(o/'null_summary.csv',index=False)
else:
 term='REACTOME_KERATINIZATION'
 def query_masks(g,t,variant):
  out={}
  signs={'Kpy_up_Kla_down':(1,-1),'Kpy_down_Kla_up':(-1,1),'both_up':(1,1),'both_down':(-1,-1)}
  for name,(a,b) in signs.items():
   mask=(a*g.Kpy_mean>=t)&(b*g.Kla_mean>=t)
   if variant!='mean':
    for rep in [1,2]:
     cut=t if variant=='magnitude' else 0
     mask&=(a*g[f'Kpy_rep{rep}']>cut if cut==0 else a*g[f'Kpy_rep{rep}']>=cut)
     mask&=(b*g[f'Kla_rep{rep}']>cut if cut==0 else b*g[f'Kla_rep{rep}']>=cut)
   out[name]=np.asarray(mask,bool)
  return out
 
 def discrete(pathways,mask):
  N=pathways.N;n=pathways.n;K=int(mask.sum());k=np.asarray(pathways.matrix@mask.astype(float)).astype(int)
  b=n-k;c=K-k;d=N-n-K+k;den=b*c
  odds=np.divide(k*d,den,out=np.full(len(k),np.inf),where=den>0)
  odds[(den==0)&(k*d==0)]=np.nan
  df=pathways.meta.copy();df['universe']=N;df['query_n']=K;df['overlap']=k;df['odds_ratio']=odds
  df['p']=stats.hypergeom.sf(k-1,N,n,K);df['q']=df.groupby('ontology',sort=False).p.transform(bh)
  # Each overlapping gene is removed from the universe, pathway and query.
  kp=np.maximum(k-1,0);np_=n-1;Kp=K-1;Np=N-1
  pp=stats.hypergeom.sf(kp-1,Np,np_,Kp)
  denp=(np_-kp)*(Kp-kp);nump=kp*(Np-np_-Kp+kp)
  orp=np.divide(nump,denp,out=np.full(len(k),np.inf),where=denp>0)
  df['logo_p']=np.where(k>0,pp,np.nan);df['logo_odds_ratio']=np.where(k>0,orp,np.nan)
  df['logo_stable']=(k>=3)&(pp<.05)&(orp>1)
  df['robust']=(df.q<.05)&df.logo_stable
  return df
 if term not in definitions['Reactome']:raise ValueError('Frozen keratinization term unavailable')
 genes=definitions['Reactome'][term];cut=CFG['primary_threshold']
 both_up=(g.Kpy_mean>=cut)&(g.Kla_mean>=cut)
 all_genes=g.reset_index().merge(coords,on='gene',validate='one_to_one');all_genes['pathway_member']=all_genes.gene.isin(genes);all_genes['both_up']=(all_genes.Kpy_mean>=cut)&(all_genes.Kla_mean>=cut)
 cyto=pd.read_csv(raw('UCSC hg38 cytobands','*.gz'),sep='\t',header=None,names=['chrom','band_start','band_end','band','stain']).dropna(subset=['band'])
 all_genes['cytoband']='unmapped';all_genes['band_start']=np.nan;all_genes['band_end']=np.nan
 for chrom,grp in all_genes.groupby('seqnames'):
     bands=cyto.loc[cyto.chrom.eq(chrom)].sort_values('band_start')
     if bands.empty:continue
     idx=np.searchsorted(bands.band_start.to_numpy(),grp.start.to_numpy(),side='right')-1;safe=np.maximum(idx,0)
     valid=(idx>=0)&(grp.start.to_numpy()<bands.band_end.to_numpy()[safe]);ii=grp.index[valid];jj=idx[valid]
     all_genes.loc[ii,'cytoband']=chrom.replace('chr','')+bands.band.to_numpy()[jj]
     all_genes.loc[ii,'band_start']=bands.band_start.to_numpy()[jj];all_genes.loc[ii,'band_end']=bands.band_end.to_numpy()[jj]
 kerat=all_genes.loc[all_genes.pathway_member].copy();kerat['is_KRT_or_KRTAP_symbol']=kerat.gene.str.match(r'^KRT(?:AP)?\d',na=False)
 kerat['band_position_fraction']=(kerat.start-kerat.band_start)/(kerat.band_end-kerat.band_start)
 clusters=kerat.loc[kerat.both_up&kerat.cytoband.ne('unmapped')].groupby('cytoband').size().rename('contributors').reset_index().sort_values(['contributors','cytoband'],ascending=[False,True])
 # Site selection is descriptive; all terms and all member genes remain in exported tables.
 regions=clusters.loc[clusters.contributors.ge(CFG['region_min_contributors']),'cytoband'].tolist()
 
 filters={'All assayed':np.ones(len(g),bool),'Kpy detected in all four':g.Kpy_detected.eq(4).to_numpy(),'Kpy and Kla detected in all four':(g.Kpy_detected.eq(4)&g.Kla_detected.eq(4)).to_numpy()}
 for threshold in CFG['signal_filters']:
     if threshold>0:filters[f'Kpy CPM ≥ {threshold}']=g.Kpy_CPM.ge(threshold).to_numpy()
 for region in regions:
     excluded=set(all_genes.loc[all_genes.cytoband.eq(region),'gene']);filters['Remove '+region]=~g.index.isin(excluded)
 krts=set(kerat.loc[kerat.is_KRT_or_KRTAP_symbol,'gene']);filters['Exclude KRT/KRTAP symbols']=~g.index.isin(krts)
 filter_rows=[]
 for name,keep in filters.items():
     sub=g.loc[keep];p,ss=screen(sub,definitions,['Kpy_mean','Kla_mean','Kac_mean'])
     hit=ss.loc[ss.term.eq(term)&ss.metric.eq('Kpy_mean')]
     dd=discrete(p,query_masks(sub,cut,'mean')['both_up']);hitd=dd.loc[dd.term.eq(term)]
     if len(hit)!=1 or len(hitd)!=1:
         filter_rows.append((name,len(sub),0,np.nan,np.nan,np.nan,0,np.nan,np.nan,np.nan,np.nan,np.nan))
         continue
     a=hit.iloc[0];b=hitd.iloc[0];k=b.overlap;n=b.n_in;K=b.query_n;N=b.universe
     # Wald interval for descriptive odds ratios. Continuity correction only for interval estimation with zero cells.
     cells=np.array([k,n-k,K-k,N-n-K+k],float);corr=cells+.5 if np.any(cells==0) else cells
     logor=np.log(corr[0]*corr[3]/(corr[1]*corr[2]));se=np.sqrt(np.sum(1/corr));lo,hi=np.exp([logor-1.96*se,logor+1.96*se])
     filter_rows.append((name,len(sub),int(a.n_in),a.effect,a.p,a.q,int(k),b.odds_ratio,b.p,b.q,lo,hi))
 filters_table=pd.DataFrame(filter_rows,columns=['setting','universe','pathway_n','rank_effect','rank_p','rank_q','overlap','odds_ratio','enrichment_p','enrichment_q','or_ci_low','or_ci_high'])
 
 block_summary=[];block_hist=[]
 for label,keep in [('Coordinate eligible',all_genes.coordinate_eligible),('Coordinate eligible, Kpy CPM ≥ 20',all_genes.coordinate_eligible&all_genes.Kpy_CPM.ge(20))]:
     sub=all_genes.loc[keep].sort_values(['seqnames','start','end','gene']);obs=int((sub.both_up&sub.pathway_member).sum());N=len(sub);K=int(sub.both_up.sum());n=int(sub.pathway_member.sum())
     draws=np.zeros(CFG['block_permutations'],dtype=np.int32);rng=np.random.default_rng(CFG['seed'])
     for chrom,grp in sub.groupby('seqnames',sort=True):
         a=grp.both_up.to_numpy(float);b=grp.pathway_member.to_numpy(float)
         possible=np.rint(np.fft.ifft(np.fft.fft(a)*np.conj(np.fft.fft(b))).real).astype(np.int32)
         if possible[0]!=np.count_nonzero(a*b):raise ValueError('FFT overlap integrity failed')
         draws+=possible[rng.integers(0,len(grp),size=len(draws))]
     emp=(1+np.count_nonzero(draws>=obs))/(len(draws)+1)
     block_summary.append((label,N,K,n,obs,stats.hypergeom.sf(obs-1,N,n,K),float(np.median(draws)),*np.quantile(draws,[.025,.975]),emp,len(draws)))
     values,freq=np.unique(draws,return_counts=True);block_hist.extend((label,int(v),int(c)) for v,c in zip(values,freq))
 block_summary=pd.DataFrame(block_summary,columns=['subset','universe','query_n','pathway_n','observed_overlap','ordinary_p','null_median','null_low','null_high','empirical_p','draws']);block_summary['empirical_q']=bh(block_summary.empirical_p)
 filters_table.to_csv(o/'signal_and_region_sensitivity.csv',index=False)
 block_summary.to_csv(o/'block_summary.csv',index=False)
 print(block_summary)
