# Independent test of TMAO specificity

A second, independent analysis of the same public NASA data, written to answer one question the
first analysis in this repository did not ask: are the mitochondrial changes seen in spaceflight
mouse brain **specific to the TMAO signature**, or do they look like a general response?

The short answer is no, they are not TMAO-specific. Read `RELATORIO.md` for the full technical
report in English, with every result labelled Finding, Limitation or Hypothesis.

| file | what it is |
|---|---|
| `plano.md` | the plan, fixed before any new gene-level result was inspected |
| `RELATORIO.md` | the technical report |
| `analise.py` | scores, exact permutations, expression-matched nulls, compositional test |
| `figuras.py` | figures and permutation floors |
| `loo.py` | leave-one-animal-out for every nominally significant result |
| `resultados/leave_one_out.csv` | per-animal leave-one-out values |
| `resultados/escores.csv` | every score, p-value, adjusted value, permutation floor and gene coverage |
| `resultados/fig1_discordancia.png` | all 13 strata against the quadrant a TMAO signature predicts |
| `resultados/fig2_composicional.png` | discordance with and without the mitochondrial genes in the normalization total |

## Inputs

The analysis reads the public NASA OSDR tables listed in this repository's
`results/manifest.csv` and `results/rrrm2_manifest.csv`. All 24 files were verified by SHA-256
against those manifests before use. Set the input directory at the top of `analise.py`.

```
python3 -I analise.py
python3 -I figuras.py
```

AI-assisted analysis and drafting, for Lissandra Kruse Fuganti's review. Not endorsed by the
OSDR Analysis Working Group or by the Gut-Brain Axis subgroup. No metabolite was measured in
these animals and no causal claim is made.
