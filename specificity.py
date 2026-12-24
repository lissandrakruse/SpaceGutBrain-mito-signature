from pathlib import Path
from itertools import combinations
import json,pandas as pd,numpy as np
from scipy.stats import false_discovery_control
P=Path(__file__).resolve().parent;data=P/'data';out=P/'results'
a=json.load(open(data/'ensembl_mito_id_check.json'));b=json.load(open(data/'ensembl_mito_complement.json'));assert len(a)==8 and len(b)==5 and all(r['seq_region_name']=='MT' and r['species']=='mus_musculus' for r in a+b)
aids=[r['id'] for r in a];bids=[r['id'] for r in b];assert len(set(aids+bids))==13
rrrm=pd.read_csv(out/'rrrm2_cohort_audit.csv');records=[]
for osd in ['OSD-563','OSD-564','OSD-612','OSD-561','OSD-562','OSD-613']:
 sf=next(data.glob(osd+'*SampleTable*')); sm=pd.read_csv(sf,index_col=0); f=next(data.glob(osd+'*differential_expression_GLbulkRNAseq.csv'));raw=pd.read_csv(f,usecols=lambda c:c in ['ENSEMBL'] or c in sm.index,low_memory=False).set_index('ENSEMBL');assert raw.index.is_unique
 if osd in ['OSD-561','OSD-562','OSD-613']:
  groups=[(c,age,sub.set_index('sample').group.eq('FLT')) for (c,age),sub in rrrm[rrrm.osd==osd].groupby(['cohort','age'])]
 else:groups=[('RR10','14-15w',sm.condition.eq('Space.Flight'))]
 for c,age,t in groups:
  if min(t.sum(),(~t).sum())<2:continue
  A=np.log2(raw.loc[aids,t.index].to_numpy(float)+1);B=np.log2(raw.loc[bids,t.index].to_numpy(float)+1);assert np.isfinite(A).all() and np.isfinite(B).all(); T=t.to_numpy(bool);d=A.mean(axis=0)-B.mean(axis=0);obs=d[T].mean()-d[~T].mean();perms=[]
  for ix in combinations(range(len(d)),int(T.sum())):
   mask=np.zeros(len(d),bool);mask[list(ix)]=True;perms.append(d[mask].mean()-d[~mask].mean())
  afc=A[:,T].mean(axis=1)-A[:,~T].mean(axis=1);bfc=B[:,T].mean(axis=1)-B[:,~T].mean(axis=1)
  records.append({'osd':osd,'cohort':c,'age':age,'nA_down':int((afc<0).sum()),'nB_down':int((bfc<0).sum()),'median_A_log2_diff':np.median(afc),'median_B_log2_diff':np.median(bfc),'specificity_difference_A_minus_B':obs,'p_exact_two_sided_unadjusted':np.mean(np.abs(perms)>=abs(obs)-1e-12)})
r=pd.DataFrame(records);r['bh_q_exploratory']=false_discovery_control(r.p_exact_two_sided_unadjusted.values);r.to_csv(out/'mitochondrial_specificity.csv',index=False);print(r.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
