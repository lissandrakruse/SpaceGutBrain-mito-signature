import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R = pd.read_csv('resultados/escores.csv')
R['p_minimo_possivel'] = np.where(R.n_voo == R.n_solo, 2/R.n_rotulos, 1/R.n_rotulos)
R['no_piso'] = np.isclose(R.p_permutacao, R.p_minimo_possivel)
R.to_csv('resultados/escores.csv', index=False)

base = R[(R.variante=='all') & (R.renorm=='padrao')].copy()
base['rotulo'] = base.osd + ' ' + base.regiao.str[:4] + ' ' + base.estrato.str.replace('RRRM2_','').str.replace('RR10_','')

# Figura 1: mitocondrial x OXPHOS nuclear, por estrato
p = base.pivot_table(index='rotulo', columns='escore', values='dif_voo_menos_solo')
p = p.dropna(subset=['MT_ENCODED_13','NUC_OXPHOS'])
fig, ax = plt.subplots(figsize=(6.4,6.0))
lim = 2.1
ax.axhspan(0, lim, xmin=0, xmax=0.5, color='#e8f0e8', zorder=0)
ax.plot([-lim,lim],[-lim,lim], color='#999', lw=1, ls='--', zorder=1, label='concordant (move together)')
ax.axhline(0, color='#444', lw=.8, zorder=1); ax.axvline(0, color='#444', lw=.8, zorder=1)
ax.scatter(p.MT_ENCODED_13, p.NUC_OXPHOS, s=58, color='#1b5e3f', zorder=3)
orden = p.sort_values('NUC_OXPHOS').index.tolist()
for i, k in enumerate(orden):
    r = p.loc[k]
    dx, dy = (6, 3) if i % 2 == 0 else (-6, -9)
    ha = 'left' if i % 2 == 0 else 'right'
    ax.annotate(k, (r.MT_ENCODED_13, r.NUC_OXPHOS), fontsize=6.3, xytext=(dx, dy),
                textcoords='offset points', ha=ha)
ax.text(-lim*0.95, lim*0.9, 'quadrant predicted\nby a TMAO signature\n(mt down, nuclear up)', fontsize=7.5, color='#2d6a4f', va='top')
ax.set_xlabel('mitochondrially encoded, 13 genes — flight minus ground (z)')
ax.set_ylabel('nuclear OXPHOS, 10 genes — flight minus ground (z)')
ax.set_title('No stratum shows the discordant pattern a TMAO signature predicts', fontsize=10)
ax.set_xlim(-lim,lim); ax.set_ylim(-lim,lim); ax.set_aspect('equal'); ax.legend(fontsize=7.5, loc='lower right')
fig.tight_layout(); fig.savefig('resultados/fig1_discordancia.png', dpi=170); plt.close(fig)

# Figura 2: escore de discordancia, normalizacao padrao x sem genes mitocondriais
d = R[R.escore.str.startswith('DISCORD')].copy()
d['rotulo'] = d.osd + ' ' + d.estrato.str.replace('RRRM2_','').str.replace('RR10_','')
w = d.pivot_table(index='rotulo', columns='renorm', values='dif_voo_menos_solo').sort_values('padrao')
y = np.arange(len(w)); fig, ax = plt.subplots(figsize=(7.2,4.6))
ax.barh(y-0.2, w.padrao, .4, label='standard normalization', color='#1b5e3f')
ax.barh(y+0.2, w.sem_mt, .4, label='mitochondrial genes removed from the total', color='#b7c9bd')
ax.axvline(0, color='#333', lw=.9)
ax.set_yticks(y); ax.set_yticklabels(w.index, fontsize=7.5)
ax.set_xlabel('discordance: nuclear OXPHOS minus mitochondrial (flight minus ground, z)')
ax.set_title('Discordance is not produced by the normalization, and is mostly negative', fontsize=10)
ax.legend(fontsize=7.5); fig.tight_layout(); fig.savefig('resultados/fig2_composicional.png', dpi=170); plt.close(fig)
print('figuras ok')
print(R[R.no_piso][['osd','estrato','escore','p_permutacao','n_rotulos']].to_string(index=False))
