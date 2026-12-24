from pathlib import Path
from itertools import combinations
import pandas as pd, numpy as np, hashlib, json, platform
from scipy.stats import false_discovery_control
P=Path(__file__).resolve().parent; data=P/'data'; out=P/'results'; out.mkdir(exist_ok=True)
modules={
'TMAO_mito':(-1,'mt-Nd1 mt-Nd2 mt-Nd3 mt-Co2 mt-Co3 mt-Cytb mt-Atp6 mt-Atp8'),
'TMAO_GABAA':(-1,'Gabra1 Gabra2 Gabrg2 Gabrb3'),
'TMAO_RNA_processing':(-1,'Tia1 Srrm2 Leng8'),
'GDCA_stress':(-1,'Ccn1 Maff Plaur Ddit4 Atf3 Btg2 Apold1'),
'GDCA_androgen':(-1,'Adamts1 Akap12 Sgk1'),
'TMAO_anchor':(1,'Slc2a1')}
regions={'OSD-563':'cerebellum','OSD-564':'hippocampus','OSD-612':'cerebral_hemisphere'}
cols=['Log2fc_','Stat_','P.value_','Adj.p.value_']; fwd='(Space Flight)v(Ground Control)'; rev='(Ground Control)v(Space Flight)'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def perm(x,treat):
    n=len(x);k=int(treat.sum()); assert 0<k<n
    obs=x[treat].mean()-x[~treat].mean(); dif=[]
    for ix in combinations(range(n),k):
        mask=np.zeros(n,bool);mask[list(ix)]=True
        dif.append(x[mask].mean()-x[~mask].mean())
    # Exact tail, includes original allocation and ties; conventional two-sided absolute statistic.
    return obs,float(np.mean(np.abs(dif)>=abs(obs)-1e-12)),len(dif)
id_check=json.load(open(data/'ensembl_mito_id_check.json'))
assert len(id_check)==8 and all(r['seq_region_name']=='MT' and r['species']=='mus_musculus' for r in id_check)
mito_ids={r['display_name']:r['id'] for r in id_check}
assert set(mito_ids)==set(modules['TMAO_mito'][1].split())
rows=[]; scores=[]; sr=[]; manifest=[]
file_metadata=json.load(open(data/'osdr_filelist.json'))['studies']
for osd,region in regions.items():
    sf=next(data.glob(f'{osd}*SampleTable*')); cf=next(data.glob(f'{osd}*contrasts*'))
    sm=pd.read_csv(sf,index_col=0); cr=pd.read_csv(cf,index_col=0)
    assert cr[fwd].tolist()==['Space.Flight','Ground.Control']; assert sm.index.is_unique
    assert set(sm.condition)=={'Space.Flight','Ground.Control'}
    s=sm.index.tolist(); t=(sm.condition=='Space.Flight').values; nF=t.sum(); nG=(~t).sum()
    assert (nF,nG)==((4,5) if osd=='OSD-612' else (5,5))
    for variant,pattern in [('all','*differential_expression_GLbulkRNAseq.csv'),('rRNArm','*differential_expression_rRNArm_GLbulkRNAseq.csv')]:
        f=next(data.glob(osd+pattern)); df=pd.read_csv(f,low_memory=False)
        assert df.ENSEMBL.is_unique
        assert np.allclose(df[cols[0]+fwd],-df[cols[0]+rev],equal_nan=True,atol=1e-7)
        assert np.allclose(df[cols[3]+fwd],df[cols[3]+rev],equal_nan=True,atol=1e-7)
        # Processed file contains normalized counts. Confirm the published group means agree.
        assert np.allclose(df[s].loc[:,list(sm.index[t])].mean(axis=1),df['Group.Mean_(Space Flight)'],rtol=1e-5,atol=1e-5,equal_nan=True)
        assert np.allclose(df[s].loc[:,list(sm.index[~t])].mean(axis=1),df['Group.Mean_(Ground Control)'],rtol=1e-5,atol=1e-5,equal_nan=True)
        meta=next(x for x in file_metadata[osd]['study_files'] if f.name.endswith(x['file_name']))
        assert f.stat().st_size==meta['file_size']
        manifest.append({'osd':osd,'variant':variant,'file':f.name,'bytes':f.stat().st_size,'sha256':sha(f),'download_url':'https://osdr.nasa.gov'+meta['remote_url']})
        sy=df.SYMBOL.fillna('').str.casefold()
        for name,(sign,raw) in modules.items():
            keys=raw.split(); expr=[]; fc=[]; sig=0; eligible=[]
            for g in keys:
                d=df.loc[df.ENSEMBL==mito_ids[g]] if g in mito_ids else df.loc[sy==g.casefold()]; result={'osd':osd,'region':region,'variant':variant,'module':name,'gene':g,'expected_sign':sign,'mapping_n':len(d),'ensembl':None,'symbol':None,'log2fc':np.nan,'wald':np.nan,'p':np.nan,'fdr':np.nan,'match_direction':None,'score_eligible':False}
                if len(d)==1:
                    a=d.iloc[0]; result.update(ensembl=a.ENSEMBL,symbol=a.SYMBOL,log2fc=a[cols[0]+fwd],wald=a[cols[1]+fwd],p=a[cols[2]+fwd],fdr=a[cols[3]+fwd]); v=a[cols[0]+fwd]
                    if np.isfinite(v):
                        fc.append(sign*v); result['match_direction']=bool(sign*v>0);sig+=int(sign*v>0 and a[cols[3]+fwd]<.05)
                    e=a[s].to_numpy(float)
                    if np.isfinite(e).all() and (e>=0).all():
                        e=np.log2(e+1); sd=e.std(ddof=0)
                        if sd>0 and np.isfinite(v):
                            expr.append(sign*(e-e.mean())/sd);eligible.append(g);result['score_eligible']=True
                rows.append(result)
            obs=p=N=np.nan
            if name!='TMAO_anchor' and len(expr)>=2 and len(expr)/len(keys)>=.75:
                x=np.mean(expr,axis=0); obs,p,N=perm(x,t)
                for sample,grp,v in zip(s,sm.condition,x):sr.append({'osd':osd,'region':region,'variant':variant,'module':name,'sample':sample,'group':grp,'score':v})
            scores.append({'osd':osd,'region':region,'variant':variant,'module':name,'n_flight':int(nF),'n_ground':int(nG),'n_expected':len(keys),'n_fc':len(fc),'n_in_score':len(expr),'n_match_direction':sum(v>0 for v in fc),'n_match_fdr05':sig,'median_signed_log2fc':np.median(fc) if fc else np.nan,'score_flight_minus_ground':obs,'permutation_p_two_sided':p,'n_labelings':N,'genes_in_score':';'.join(eligible)})
    for ff in [sf,cf]:
        meta=next(x for x in file_metadata[osd]['study_files'] if ff.name.endswith(x['file_name'])); assert ff.stat().st_size==meta['file_size']
        manifest.append({'osd':osd,'variant':'metadata','file':ff.name,'bytes':ff.stat().st_size,'sha256':sha(ff),'download_url':'https://osdr.nasa.gov'+meta['remote_url']})
res=pd.DataFrame(scores);res['bh_q']=np.nan
for variant in ['all','rRNArm']:
    ix=(res.variant==variant)&res.permutation_p_two_sided.notna()
    res.loc[ix,'bh_q']=false_discovery_control(res.loc[ix,'permutation_p_two_sided'].to_numpy())
res.to_csv(out/'module_results.csv',index=False);pd.DataFrame(rows).to_csv(out/'gene_results.csv',index=False);pd.DataFrame(sr).to_csv(out/'animal_scores.csv',index=False);pd.DataFrame(manifest).to_csv(out/'manifest.csv',index=False)
print('versions:',platform.python_version(),pd.__version__,np.__version__)
print(res[['osd','variant','module','n_expected','n_fc','n_in_score','n_match_direction','n_match_fdr05','median_signed_log2fc','score_flight_minus_ground','permutation_p_two_sided','bh_q']].to_string(index=False,float_format=lambda x:f'{x:.4g}'))
