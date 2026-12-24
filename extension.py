from pathlib import Path
import pandas as pd,numpy as np, json,zipfile,re,hashlib
from itertools import combinations
from scipy.stats import false_discovery_control
P=Path(__file__).resolve().parent;data=P/'data';out=P/'results';
regions={'OSD-561':'cerebellum','OSD-562':'hippocampus','OSD-613':'cerebral_hemisphere'}
mito={a['display_name']:a['id'] for a in json.load(open(data/'ensembl_mito_id_check.json'))}
modules={'TMAO_mito':list(mito),'TMAO_RNA_processing':['Tia1','Srrm2','Leng8'],'Tia1_followup':['Tia1']}
meta=json.load(open(data/'osdr_rrrm2_filelist.json'))['studies'];manifest=[];records=[];scores=[];audit=[]
def perm(x,t):
 n=len(x);k=int(t.sum());obs=x[t].mean()-x[~t].mean();diff=[]
 for ix in combinations(range(n),k):
  mask=np.zeros(n,bool);mask[list(ix)]=True;diff.append(x[mask].mean()-x[~mask].mean())
 return obs,float(np.mean(np.abs(diff)>=abs(obs)-1e-12)),len(diff)
for osd,region in regions.items():
 f=next(data.glob(osd+'*differential_expression_GLbulkRNAseq.csv'));sf=next(data.glob(osd+'*SampleTable*'));cf=next(data.glob(osd+'*contrasts*'));zf=next(data.glob(osd+'*metadata*.zip'))
 for ff in (f,sf,cf,zf):
  rec=next(x for x in meta[osd]['study_files'] if ff.name.endswith(x['file_name']));assert ff.stat().st_size==rec['file_size'];manifest.append({'osd':osd,'file':ff.name,'bytes':ff.stat().st_size,'sha256':hashlib.sha256(ff.read_bytes()).hexdigest(),'download_url':'https://osdr.nasa.gov'+rec['remote_url']})
 sm=pd.read_csv(sf,index_col=0); assert sm.index.is_unique
 z=zipfile.ZipFile(zf);n=next(n for n in z.namelist() if n.split('/')[-1].startswith('s_'));isa=pd.read_csv(z.open(n),sep='\t').set_index('Sample Name');assert isa.index.is_unique
 sm=sm.join(isa[['Source Name','Factor Value[Age]','Factor Value[Spaceflight]']+(['Factor Value[Euthanasia Location]'] if 'Factor Value[Euthanasia Location]' in isa else [])],how='left');assert sm['Source Name'].notna().all();
 for s,a in sm.iterrows():
  m=re.search(r'_(FLT|GC)_(ISS-T|LAR)_(OLD|YNG)_',s);assert m,s
  group,cohort,age=m.groups();source=a['Source Name'];assert ('_FL_' if group=='FLT' else '_HGC_') in source;assert ('_ISS_' if cohort=='ISS-T' else '_LAR_') in source;assert a['Factor Value[Age]']==(29 if age=='OLD' else 12);assert a['Factor Value[Spaceflight]']==('Space Flight' if group=='FLT' else 'Ground Control')
  sm.loc[s,'cohort']=cohort;sm.loc[s,'age']=age;sm.loc[s,'group']=group
  expected='On ISS' if cohort=='ISS-T' and group=='FLT' else 'On Earth'; found=a.get('Factor Value[Euthanasia Location]',None);flag=bool(pd.notna(found) and found!=expected);sm.loc[s,'location_conflict']=flag
  audit.append({'osd':osd,'sample':s,'source':source,'cohort':cohort,'age':age,'group':group,'isa_euthanasia_location':found,'expected_by_study_design':expected,'location_conflict':flag,'processed_condition':a.condition})
 raw=pd.read_csv(f,usecols=lambda c:c in ['ENSEMBL','SYMBOL'] or c in sm.index,low_memory=False);assert raw.ENSEMBL.is_unique
 for cohort in ['ISS-T','LAR']:
  for age in ['YNG','OLD']:
   a=sm[(sm.cohort==cohort)&(sm.age==age)]
   for mode in ['intended_cohort','exclude_location_conflicts']:
    if mode=='exclude_location_conflicts':
     if not a.location_conflict.any():continue
     b=a[~a.location_conflict.astype(bool)]
    else:b=a
    t=(b.group=='FLT').to_numpy();nsF=int(t.sum());nsG=int((~t).sum())
    if nsF<2 or nsG<2:
     if len(a):scores.append({'osd':osd,'region':region,'cohort':cohort,'age':age,'mode':mode,'module':'NOT_TESTABLE','n_flight':nsF,'n_ground':nsG})
     continue
    for module,genes in modules.items():
     vals=[]; fcs=[]; miss=[]
     for gene in genes:
      d=raw[raw.ENSEMBL==mito[gene]] if gene in mito else raw[raw.SYMBOL.fillna('').str.casefold()==gene.casefold()]
      if len(d)!=1:miss.append(gene);continue
      v=d.iloc[0][b.index].to_numpy(float);assert np.isfinite(v).all() and (v>=0).all();v=np.log2(v+1);fc=v[t].mean()-v[~t].mean();fcs.append(fc)
      sig,p,N=perm(v,t);assert abs(sig-fc)<1e-10
      records.append({'osd':osd,'region':region,'cohort':cohort,'age':age,'mode':mode,'module':module,'gene':gene,'n_flight':nsF,'n_ground':nsG,'mean_log2_count_diff':fc,'p_nominal_exact_two_sided':p,'labelings':N})
      if v.std()>0:vals.append(-(v-v.mean())/v.std())
     obs=p=N=np.nan
     if len(vals)>=.75*len(genes) and len(vals)>0:obs,p,N=perm(np.mean(vals,axis=0),t)
     scores.append({'osd':osd,'region':region,'cohort':cohort,'age':age,'mode':mode,'module':module,'n_flight':nsF,'n_ground':nsG,'n_genes':len(fcs),'n_down':sum(x<0 for x in fcs),'median_log2_count_diff':np.median(fcs) if fcs else np.nan,'signed_score_diff':obs,'p_exact_two_sided':p,'labelings':N,'missing':';'.join(miss)})
r=pd.DataFrame(scores);r['bh_q_primary']=np.nan;ix=(r['mode']=='intended_cohort')&r.module.isin(['TMAO_mito','TMAO_RNA_processing'])&r.p_exact_two_sided.notna();r.loc[ix,'bh_q_primary']=false_discovery_control(r.loc[ix,'p_exact_two_sided'].values)
r.to_csv(out/'rrrm2_module_results.csv',index=False);pd.DataFrame(records).to_csv(out/'rrrm2_gene_results.csv',index=False);pd.DataFrame(audit).to_csv(out/'rrrm2_cohort_audit.csv',index=False);pd.DataFrame(manifest).to_csv(out/'rrrm2_manifest.csv',index=False)
print(r.to_string(index=False,float_format=lambda a:f'{a:.4g}'));print('Metadata conflicts:',sum(a['location_conflict'] for a in audit))
