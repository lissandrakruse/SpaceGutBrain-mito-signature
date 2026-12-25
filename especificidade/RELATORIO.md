# Are the mitochondrial changes in spaceflight mouse brain specific to the TMAO signature?

**An independent, pre-specified test. 25 December 2026.**
Draft for Lissandra Kruse Fuganti's review, and for review by ChatGPT before anything is shared
with Yen Kai or the Gut-Brain Axis subgroup. AI-assisted analysis and drafting. Not a
subgroup-endorsed analysis. No new experiment was performed.

## Short answer

**No.** Across all 13 testable tissue, age and cohort strata of RR-10 and RRRM-2, not one shows
the pattern a TMAO signature predicts. In 12 of the 13, mitochondrially encoded transcripts and
nuclear-encoded OXPHOS transcripts move in the **same** direction. The published TMAO response
moves them in **opposite** directions. Nothing survives multiple-testing correction in either
direction.

## Why this is not a repeat of the earlier analysis

The earlier repository tested whether eight named mitochondrially encoded genes fall after
spaceflight. It found that they do in younger hippocampus in two missions, that the comparison
against the remaining five mitochondrial genes did not reproduce, and that no module survived
correction.

It did not test the feature that actually separates a metabolite signature from generic
mitochondrial trouble. In Chakraborty et al. the mitochondrially encoded transcripts fall
**while** nuclear-encoded OXPHOS subunits and glycolysis genes rise. That is a discordant
pattern. Most forms of mitochondrial stress, hypoxia-like states and cell loss move
mitochondrial and nuclear OXPHOS transcripts together. This analysis tests discordance directly,
adds the nuclear OXPHOS, glycolysis and full five-gene RNA-processing sets that were never
tested, adds a generic stress set as a specificity control, adds an expression-matched null, and
adds a compositional test that the earlier work did not run.

The plan, including every gene set and every test, is in `plano.md` and was written before any
new gene-level result was inspected.

## What was done

Public NASA OSDR processed bulk RNA-seq tables for RR-10 (OSD-563 cerebellum, OSD-564
hippocampus, OSD-612 cerebral hemisphere; female mice) and RRRM-2 (OSD-561, OSD-562, OSD-613;
young 12-week and old 29-week, ISS-terminated and live-animal-return cohorts). All 24 input
files were checked against the frozen SHA-256 manifests of the earlier repository: 24 of 24
identical.

Per animal, each gene's log2(normalized count + 1) was z-scored across the animals of its
contrast. A module score is the mean z of its genes. The discordance score is
mean z(nuclear OXPHOS) minus mean z(13 mitochondrially encoded genes). Flight minus ground was
compared by exact two-sided permutation over all balanced labelings, with Benjamini-Hochberg
correction across the pre-specified family, plus an expression-matched competitive null of 2000
random gene sets drawn from the same abundance deciles.

## Findings

**Finding 1. The discordant pattern is absent everywhere.** Of 13 strata, 0 have
mitochondrially encoded genes down together with nuclear OXPHOS up. 12 of 13 move the two sets
in the same direction. Figure 1 shows every stratum against the quadrant a TMAO signature
would occupy; it is empty.

**Finding 2. The direction of the mitochondrial change is not consistent, and is not generally
downward.** In RR-10 alone it is +0.76 in cerebellum, −0.89 in hippocampus and +0.93 in cerebral
hemisphere (flight minus ground, z). Across RRRM-2 strata it changes sign with age and with
cohort. A general statement that spaceflight lowers mitochondrial transcripts in the mouse brain
is not supported by these tables; what is seen is tissue and group dependent.

**Finding 3. Nothing survives correction.** The smallest adjusted value in the pre-specified
family is q = 0.41. The smallest unadjusted permutation p is 0.0079, for the discordance score
in OSD-612 cerebral hemisphere, and that value is **the smallest the test can return** with 4
flight and 5 ground animals (1 of 126 labelings). Six further nominally significant results
also sit exactly on their permutation floor, which is marked in `resultados/escores.csv`
(`no_piso`). With these group sizes the test is close to binary and a floor value is weak
evidence, not strong evidence.

**Finding 4. The one nominally significant discordance runs against TMAO, not with it.** OSD-612
gives −1.07: nuclear OXPHOS lower relative to mitochondrial, the opposite of the published
metabolite response.

**Finding 5. The result is not an artefact of normalization.** Mitochondrially encoded
transcripts are among the most abundant in brain libraries, so a real fall in them raises every
other gene by construction under library-size normalization. Recomputing every score after
removing the 13 mitochondrial genes from each animal's normalization total leaves the picture
unchanged: OSD-612 goes from −1.07 to −1.72, and no stratum crosses into the TMAO quadrant
(Figure 2). The compositional confound is therefore not what is driving these numbers, and it is
also not hiding a TMAO pattern.

**Finding 6. The generic stress set does not separate flight from ground either.** The
immediate-early, glucocorticoid, heat-shock and integrated-stress-response set never reaches a
nominal threshold away from its floor. These data do not support a simple acute stress reading
any more than they support a TMAO reading.

**Finding 7. Glycolysis and the full RNA-processing set do not reproduce.** Glycolysis changes
sign across strata. The five-gene RNA-processing set, larger than the three genes used earlier,
is negative in some strata and positive in others, with no stratum surviving correction.

**Finding 8. The one nominal discordance is robust to dropping any single animal.** Leave-one-
animal-out was pre-specified and run for OSD-612. Removing any one of the nine animals keeps the
sign in 9 of 9 cases, with the difference between -1.25 and -0.90 and p between 0.018 and 0.036.
With the mitochondrial genes removed from the normalization total the sign also holds 9 of 9,
though p reaches 0.071 on some drops. Per-animal values are in `resultados/leave_one_out.csv`.
This robustness is about one anti-TMAO result in one tissue; it does not rescue any TMAO-like
pattern, because there is none to rescue.

**Finding 9. The expression-matched null and the permutation test disagree, and the permutation
test is the one that governs the conclusions.** Several modules move further than 2000
abundance-matched random gene sets (`p_casado_expressao` near 0) while their animal-level
permutation p is large. Two reasons to distrust the small matched values. First, the competitive
null asks whether these genes move more than comparable genes, which is a different question
from whether the flight label explains the movement. Second, and more seriously, the real gene
sets are internally correlated — the mitochondrial transcripts extremely so — while the random
matched sets are not, so the null distribution is too narrow and its p-values are
anti-conservative. They are reported for completeness and are not used to support any claim.

## Hypotheses, clearly marked as such

**Hypothesis 1.** What these tissues show is better described as a coordinated, tissue-dependent
shift in oxidative transcript abundance than as a metabolite-specific signature. Mitochondrial
and nuclear OXPHOS rising and falling together is what a shift in oxidative capacity, or in the
cellular composition of the sampled tissue, would look like.

**Hypothesis 2.** Discordance remains the right discriminator to use in a properly powered
study, but it is a **discriminating hypothesis, not an exclusive test**. Nuclear OXPHOS subunits
are known to be upregulated compensatorily under several stresses, so a future positive
discordance result would still have to be separated from compensation. This caveat was raised by
the project lead and is adopted here as a reporting rule.

**Hypothesis 3.** The hippocampus is the only RR-10 tissue where the mitochondrial direction
matches the published metabolite direction. If the earlier hippocampal observation is real, it
is a hippocampus-specific effect, not a brain-wide one, and it should be tested as such.

## Limitations

- **No metabolite was measured in any of these animals.** TMAO and GDCA concentrations are
  unknown here. Nothing in this analysis can state that either metabolite was present, raised,
  or acting. No causal or mediator claim is made or implied.
- The published experiment is 2 hours after an injected metabolite in young adult **male** mice.
  RR-10 is **female**, weeks of spaceflight. Sex, timing, route and exposure all differ. A
  negative result here does not refute the published metabolite finding; it says the spaceflight
  tissues do not carry that signature's shape.
- Group sizes are 2 to 5 per arm. Permutation floors dominate, as Finding 3 describes. These
  strata cannot detect modest effects.
- Tissues within a mission come from overlapping animals. The 13 strata are not 13 independent
  trials, and BH treats them as if they were, which is conservative in some respects and not in
  others.
- Permutation assumes exchangeability, which cage, batch and handling structure can violate.
- The RRRM-2 cohorts were reconstructed from ISA source and sample names because seven
  euthanasia-location labels conflict with the intended design, as the earlier audit recorded.
  Those records were not edited and still need curator confirmation.
- Gene sets were taken from the names given in the paper's text. The paper names only three of
  eight glycolysis genes, so that set is partial.
- Processed NASA pipeline outputs were used, not a reanalysis from raw reads.

## What would settle the question

Paired metabolomics on compatible specimens from the same animals, so that TMAO and GDCA can be
related to tissue programmes at the animal level; a design balanced for sex and age; enough
animals per arm that the permutation floor is far below 0.05; and discordance pre-registered as
the primary endpoint, tested against both a null of no effect and a null of general stress
compensation. Until a metabolite is measured in the flight animals, the mediator hypothesis
stays untested.

## Reproduce

```
OSDR_DIR=/path/to/osdr python3 -I analise.py   # scores, permutations, matched nulls, compositional test
OSDR_DIR=/path/to/osdr python3 -I figuras.py   # figures and permutation floors
python3 -I loo.py                              # leave-one-animal-out for nominal results
```
Inputs are the public NASA files listed in the earlier repository's `results/manifest.csv` and
`results/rrrm2_manifest.csv`, verified by SHA-256. Python 3.13.18, pandas 3.0.5, numpy 2.5.3,
scipy 1.18.1. Random seed 20261225 for the matched nulls. All scores, p-values, adjusted values,
permutation floors and gene coverage are in `resultados/escores.csv`.

## Sources

- Chakraborty et al., *Ageing-related gut microbial metabolites alter RNA splicing and chromatin
  accessibility in the mouse brain*, Nature Microbiology, 14 December 2026.
  https://doi.org/10.1038/s41564-026-02532-y — preprint: https://doi.org/10.1101/2025.10.03.680371
- NASA OSDR RR-10: OSD-563, OSD-564, OSD-612. RRRM-2: OSD-561, OSD-562, OSD-613.
- Background on the relative abundance of mitochondrial versus nuclear OXPHOS transcripts, which
  motivates the compositional test: https://doi.org/10.1101/gr.194102
- Earlier analysis this one extends: https://github.com/lissandrakruse/SpaceGutBrain-mito-signature
