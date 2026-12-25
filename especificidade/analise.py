"""Independent test of TMAO specificity in spaceflight mouse brain.
Runs the plan in plano.md. Inputs are the public NASA OSDR tables verified against the
frozen manifests of the SpaceGutBrain-mito-signature repository."""
from pathlib import Path
from itertools import combinations
import json, zipfile, re, hashlib, platform
import numpy as np, pandas as pd
from scipy.stats import false_discovery_control

D = Path(__import__('os').environ.get('OSDR_DIR', 'osdr-data'))
PREV = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent / 'resultados'; OUT.mkdir(exist_ok=True)
RNG = np.random.default_rng(20261225)

# --- gene sets, fixed in plano.md -------------------------------------------------
a = json.load(open(PREV/'data/ensembl_mito_id_check.json'))
b = json.load(open(PREV/'data/ensembl_mito_complement.json'))
assert len(a) == 8 and len(b) == 5
assert all(r['seq_region_name'] == 'MT' and r['species'] == 'mus_musculus' for r in a+b)
MT13 = {r['display_name']: r['id'] for r in a+b}
MT8 = {r['display_name']: r['id'] for r in a}
assert len(MT13) == 13
NUC_OXPHOS = ['Cox4i1','Cox6a1','Cox6b1','Cox7a2l','Ndufa7','Ndufa8','Ndufb2','Ndufb6','Ndufb8','Ndufc2']
GLYCOLYSIS = ['Hk1','Pkm','Slc2a1']
RNA_PROC   = ['Tia1','Srrm2','Pnisr','Rbm39','Leng8']
STRESS     = ['Fos','Jun','Junb','Egr1','Hspa5','Hspa8','Dnajb1','Atf4','Ddit3','Trib3']
SIMBOLOS = {'NUC_OXPHOS':NUC_OXPHOS,'GLYCOLYSIS':GLYCOLYSIS,'RNA_PROC':RNA_PROC,'STRESS_GENERAL':STRESS}

RR10 = {'OSD-563':('cerebellum','GLDS-568'),'OSD-564':('hippocampus','GLDS-569'),'OSD-612':('cerebral_hemisphere','GLDS-588')}
RRRM2 = {'OSD-561':('cerebellum','GLDS-556'),'OSD-562':('hippocampus','GLDS-557'),'OSD-613':('cerebral_hemisphere','GLDS-589')}

def perm(x, t):
    """Exact two-sided permutation over all balanced labelings. x: per-animal score."""
    n = len(x); k = int(t.sum()); obs = x[t].mean() - x[~t].mean(); dif = []
    for ix in combinations(range(n), k):
        m = np.zeros(n, bool); m[list(ix)] = True
        dif.append(x[m].mean() - x[~m].mean())
    dif = np.asarray(dif)
    return float(obs), float(np.mean(np.abs(dif) >= abs(obs) - 1e-12)), len(dif)

def carrega(osd, glds, amostras):
    f = D / f'{osd}_{glds}_rna_seq_differential_expression_GLbulkRNAseq.csv'
    df = pd.read_csv(f, usecols=lambda c: c in ('ENSEMBL','SYMBOL') or c in amostras, low_memory=False)
    assert df.ENSEMBL.is_unique
    return df

def matriz(df, amostras, tirar_mt=False):
    """log2(normalized count + 1) per gene per animal. tirar_mt re-scales each animal so the
    non-mitochondrial total matches, removing the compositional effect of the mt drop."""
    X = df[amostras].to_numpy(float)
    assert np.isfinite(X).all() and (X >= 0).all()
    if tirar_mt:
        mt = df.ENSEMBL.isin(MT13.values()).to_numpy()
        tot = X[~mt].sum(axis=0)
        X = X * (tot.mean() / tot)
    return np.log2(X + 1)

def z(v):
    s = v.std(ddof=0)
    return None if s == 0 else (v - v.mean()) / s

def escores(df, L, amostras, alvo_ids, alvo_simb):
    """Return per-animal mean z for one gene set, and which genes were usable."""
    linhas, usados = [], []
    for nome, ident in alvo_ids.items():
        d = np.flatnonzero((df.ENSEMBL == ident).to_numpy())
        if len(d) != 1: continue
        zz = z(L[d[0]])
        if zz is not None: linhas.append(zz); usados.append(nome)
    sy = df.SYMBOL.fillna('').str.casefold().to_numpy()
    for nome in alvo_simb:
        d = np.flatnonzero(sy == nome.casefold())
        if len(d) != 1: continue
        zz = z(L[d[0]])
        if zz is not None: linhas.append(zz); usados.append(nome)
    return (np.mean(linhas, axis=0) if linhas else None), usados

def nulo_casado(df, L, t, n_genes, n_draws=2000, ref_media=None):
    """Empirical null: random gene sets matched on mean-expression decile."""
    media = L.mean(axis=1)
    bons = np.flatnonzero((L.std(axis=1) > 0) & np.isfinite(media))
    dec = pd.qcut(media[bons], 10, labels=False, duplicates='drop')
    alvo_dec = pd.cut(ref_media, bins=np.quantile(media[bons], np.linspace(0,1,11)),
                      labels=False, include_lowest=True)
    alvo_dec = pd.Series(alvo_dec).dropna().astype(int).tolist()
    Z = np.vstack([z(L[i]) for i in bons])
    por_dec = {d: np.flatnonzero(dec == d) for d in set(dec)}
    out = np.empty(n_draws)
    for s in range(n_draws):
        idx = []
        for d in alvo_dec:
            pool = por_dec.get(d if d in por_dec else max(por_dec), None)
            idx.append(RNG.choice(pool))
        sc = Z[idx].mean(axis=0)
        out[s] = sc[t].mean() - sc[~t].mean()
    return out

def medias(df, L, alvo_ids, alvo_simb):
    m = []
    for ident in alvo_ids.values():
        d = np.flatnonzero((df.ENSEMBL == ident).to_numpy())
        if len(d) == 1: m.append(L[d[0]].mean())
    sy = df.SYMBOL.fillna('').str.casefold().to_numpy()
    for nome in alvo_simb:
        d = np.flatnonzero(sy == nome.casefold())
        if len(d) == 1: m.append(L[d[0]].mean())
    return m

def estratos_rrrm2(osd, glds):
    sf = D / f'{osd}_{glds}_rna_seq_SampleTable_GLbulkRNAseq.csv'
    sm = pd.read_csv(sf, index_col=0)
    zf = D / f'{osd}_{osd}_metadata_{osd}-ISA.zip'
    zz = zipfile.ZipFile(zf)
    n = next(x for x in zz.namelist() if x.split('/')[-1].startswith('s_'))
    isa = pd.read_csv(zz.open(n), sep='\t').set_index('Sample Name')
    sm = sm.join(isa[['Source Name']], how='left')
    grupos = {}
    for s in sm.index:
        m = re.search(r'_(FLT|GC)_(ISS-T|LAR)_(OLD|YNG)_', s)
        assert m, s
        g, coorte, idade = m.groups()
        grupos.setdefault((coorte, idade), []).append((s, g == 'FLT'))
    return grupos

registros = []
def roda(osd, regiao, glds, rotulo, amostras, voo, variante='all', tirar_mt=False):
    df = carrega(osd, glds, amostras)
    L = matriz(df, amostras, tirar_mt)
    t = np.asarray(voo, bool)
    if t.sum() < 2 or (~t).sum() < 2: return
    guardados = {}
    for nome, ids, simb in [('MT_ENCODED_13', MT13, []), ('MT_NAMED_8', MT8, []),
                            ('NUC_OXPHOS', {}, NUC_OXPHOS), ('GLYCOLYSIS', {}, GLYCOLYSIS),
                            ('RNA_PROC', {}, RNA_PROC), ('STRESS_GENERAL', {}, STRESS)]:
        sc, usados = escores(df, L, amostras, ids, simb)
        if sc is None: continue
        guardados[nome] = sc
        obs, p, N = perm(sc, t)
        ref = medias(df, L, ids, simb)
        nulo = nulo_casado(df, L, t, len(usados), 2000, ref)
        pe = float(np.mean(np.abs(nulo) >= abs(obs) - 1e-12))
        registros.append(dict(osd=osd, regiao=regiao, estrato=rotulo, variante=variante,
            renorm='sem_mt' if tirar_mt else 'padrao', escore=nome, n_voo=int(t.sum()),
            n_solo=int((~t).sum()), n_genes=len(usados), genes=';'.join(usados),
            dif_voo_menos_solo=obs, p_permutacao=p, n_rotulos=N, p_casado_expressao=pe))
    if 'NUC_OXPHOS' in guardados and 'MT_ENCODED_13' in guardados:
        disc = guardados['NUC_OXPHOS'] - guardados['MT_ENCODED_13']
        obs, p, N = perm(disc, t)
        registros.append(dict(osd=osd, regiao=regiao, estrato=rotulo, variante=variante,
            renorm='sem_mt' if tirar_mt else 'padrao', escore='DISCORDANCIA_nucOXPHOS_menos_MT13',
            n_voo=int(t.sum()), n_solo=int((~t).sum()), n_genes=0, genes='',
            dif_voo_menos_solo=obs, p_permutacao=p, n_rotulos=N, p_casado_expressao=np.nan))
        np.save(OUT / f'disc_{osd}_{rotulo}_{variante}_{"semmt" if tirar_mt else "padrao"}.npy',
                np.vstack([disc, t]))

for osd, (regiao, glds) in RR10.items():
    sm = pd.read_csv(D / f'{osd}_{glds}_rna_seq_SampleTable_GLbulkRNAseq.csv', index_col=0)
    amostras = sm.index.tolist(); voo = (sm.condition == 'Space.Flight').tolist()
    for tirar in (False, True):
        roda(osd, regiao, glds, 'RR10_14-15w_F', amostras, voo, 'all', tirar)
    f2 = D / f'{osd}_{glds}_rna_seq_differential_expression_rRNArm_GLbulkRNAseq.csv'
    if f2.exists():
        df = pd.read_csv(f2, usecols=lambda c: c in ('ENSEMBL','SYMBOL') or c in amostras, low_memory=False)
        L = matriz(df, amostras); t = np.asarray(voo, bool)
        for nome, ids, simb in [('MT_ENCODED_13', MT13, []), ('NUC_OXPHOS', {}, NUC_OXPHOS)]:
            sc, usados = escores(df, L, amostras, ids, simb)
            if sc is None: continue
            obs, p, N = perm(sc, t)
            registros.append(dict(osd=osd, regiao=regiao, estrato='RR10_14-15w_F', variante='rRNArm',
                renorm='padrao', escore=nome, n_voo=int(t.sum()), n_solo=int((~t).sum()),
                n_genes=len(usados), genes=';'.join(usados), dif_voo_menos_solo=obs,
                p_permutacao=p, n_rotulos=N, p_casado_expressao=np.nan))

for osd, (regiao, glds) in RRRM2.items():
    for (coorte, idade), pares in estratos_rrrm2(osd, glds).items():
        amostras = [s for s, _ in pares]; voo = [v for _, v in pares]
        for tirar in (False, True):
            roda(osd, regiao, glds, f'RRRM2_{coorte}_{idade}', amostras, voo, 'all', tirar)

R = pd.DataFrame(registros)
R['bh_q'] = np.nan
fam = (R.variante == 'all') & (R.renorm == 'padrao') & R.p_permutacao.notna()
R.loc[fam, 'bh_q'] = false_discovery_control(R.loc[fam, 'p_permutacao'].to_numpy())
R.to_csv(OUT / 'escores.csv', index=False)
print('versoes:', platform.python_version(), pd.__version__, np.__version__)
print(R[fam][['osd','regiao','estrato','escore','n_voo','n_solo','dif_voo_menos_solo',
              'p_permutacao','p_casado_expressao','bh_q']].to_string(index=False, float_format=lambda x: f'{x:.4g}'))
