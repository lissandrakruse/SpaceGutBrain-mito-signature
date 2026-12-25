"""Leave-one-animal-out, pre-specified in plano.md for every score reaching nominal
significance. Run after analise.py."""
from pathlib import Path
import os, numpy as np, pandas as pd
from itertools import combinations
OUT = Path(__file__).resolve().parent / 'resultados'
R = pd.read_csv(OUT / 'escores.csv')

def perm(x, t):
    n = len(x); k = int(t.sum()); obs = x[t].mean() - x[~t].mean(); dif = []
    for ix in combinations(range(n), k):
        m = np.zeros(n, bool); m[list(ix)] = True
        dif.append(x[m].mean() - x[~m].mean())
    dif = np.asarray(dif)
    return float(obs), float(np.mean(np.abs(dif) >= abs(obs) - 1e-12))

alvo = R[(R.p_permutacao < 0.05) & R.escore.str.startswith('DISCORD')]
linhas = []
for _, r in alvo.iterrows():
    f = OUT / f"disc_{r.osd}_{r.estrato}_{r.variante}_{'semmt' if r.renorm=='sem_mt' else 'padrao'}.npy"
    if not f.exists():
        print('sem array guardado para', r.osd, r.estrato, r.renorm); continue
    d = np.load(f); x, t = d[0], d[1].astype(bool)
    for i in range(len(x)):
        keep = np.ones(len(x), bool); keep[i] = False
        xi, ti = x[keep], t[keep]
        if ti.sum() < 2 or (~ti).sum() < 2:
            linhas.append(dict(osd=r.osd, estrato=r.estrato, renorm=r.renorm, retirado=i,
                               grupo='voo' if t[i] else 'solo', dif=np.nan, p=np.nan,
                               nota='grupo ficaria com menos de 2 animais')); continue
        obs, p = perm(xi, ti)
        linhas.append(dict(osd=r.osd, estrato=r.estrato, renorm=r.renorm, retirado=i,
                           grupo='voo' if t[i] else 'solo', dif=obs, p=p, nota=''))
L = pd.DataFrame(linhas)
L.to_csv(OUT / 'leave_one_out.csv', index=False)
print(L.to_string(index=False, float_format=lambda x: f'{x:.4g}'))
for (osd, est, rn), g in L.groupby(['osd','estrato','renorm']):
    v = g.dif.dropna()
    print(f'\n{osd} {est} {rn}: sinal mantido em {int((v<0).sum() if v.mean()<0 else (v>0).sum())}/{len(v)}; '
          f'dif de {v.min():.3g} a {v.max():.3g}; p de {g.p.min():.3g} a {g.p.max():.3g}')
