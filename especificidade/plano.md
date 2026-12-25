# Pre-specified plan — independent test of TMAO specificity in spaceflight mouse brain
Written 25 December 2026, BEFORE inspecting any new gene-level result from the NASA tables.
Author: AI-assisted analysis for Lissandra Kruse Fuganti. Not an AWG-endorsed analysis.

## Why this is not a repeat of the previous repository
The earlier work (SpaceGutBrain-mito-signature, 24 Dec 2026) tested only whether the eight
named mitochondrially encoded genes fall after spaceflight, plus a three-gene RNA-processing
module and a GDCA stress module. It concluded that all eight fall in younger hippocampus in
two missions, that the comparison with the other five mitochondrial genes did not reproduce,
and that no module survived multiple-testing correction.

It did NOT test the part of the published TMAO response that actually distinguishes a
metabolite signature from generic mitochondrial failure: in Chakraborty et al. the
mitochondrially encoded transcripts fall WHILE nuclear-encoded OXPHOS subunits and glycolysis
genes RISE. That is a DISCORDANT pattern. Ordinary mitochondrial stress, hypoxia-like states
and cell loss generally move mitochondrial and nuclear OXPHOS transcripts in the SAME
direction (concordant). This analysis tests discordance directly.

## Hypotheses, fixed in advance
H1 (TMAO-like). Flight animals show POSITIVE discordance: nuclear OXPHOS up relative to
    mitochondrially encoded genes.
H2 (general stress). Flight animals show mitochondrial and nuclear OXPHOS moving together
    (discordance near zero), with concurrent movement of a generic stress programme.
H0. No difference between flight and ground in any of these scores.

A positive H1 result is NOT proof of TMAO exposure. Nuclear OXPHOS subunits are known to rise
compensatorily under several stresses, so discordance is a DISCRIMINATING HYPOTHESIS, not an
exclusive signature. This caveat was raised by the project lead and is adopted here as a
reporting rule: every discordance result is labelled Hypothesis, never Finding.

## The compositional confound, tested explicitly
Mitochondrially encoded transcripts are among the most abundant in brain RNA-seq libraries.
If they genuinely fall, every other gene's normalized value rises BY CONSTRUCTION, because
library-size normalization is relative. An apparent "nuclear OXPHOS up" could therefore be an
arithmetic consequence of the mitochondrial drop rather than biology. Pre-specified test:
recompute per-animal values after removing all 13 mitochondrially encoded genes from the
normalization total, and re-run every score. A discordance that disappears under mt-excluded
renormalization is reported as an artefact, not as support for H1.

## Gene sets, fixed from the published paper and from Ensembl, before looking at results
- MT_ENCODED_13: all mouse mitochondrially encoded protein-coding genes (verified Ensembl MT
  stable IDs, reused from the previous repository's frozen lookups).
- MT_NAMED_8: the eight named in the paper (subset of the above).
- NUC_OXPHOS: Cox4i1, Cox6a1, Cox6b1, Cox7a2l, Ndufa7, Ndufa8, Ndufb2, Ndufb6, Ndufb8, Ndufc2.
- GLYCOLYSIS: Hk1, Pkm, Slc2a1 (the three named in the text; the other five are not named).
- RNA_PROC: Tia1, Srrm2, Pnisr, Rbm39, Leng8 (the preprint names five; the earlier analysis
  used only three).
- STRESS_GENERAL (negative control for specificity, NOT from the TMAO paper): the immediate
  early / glucocorticoid-responsive set already used as the GDCA module plus heat-shock and
  integrated-stress-response genes: Fos, Jun, Junb, Egr1, Hspa5, Hspa8, Dnajb1, Atf4, Ddit3,
  Trib3. If this set moves as strongly as the TMAO sets, the TMAO reading loses force.
- Expression-matched random sets: 2000 draws per module, matched on mean-expression decile,
  to give an empirical null that respects the abundance of the real genes.

## Scores and tests
Per animal, per gene: log2(normalized count + 1), z-scored across all animals in that
contrast. Module score = mean z of its genes. Discordance = mean z(NUC_OXPHOS) - mean z(MT_ENCODED_13).
Comparison flight minus ground, exact two-sided permutation over all balanced labelings.
Family for BH correction: the pre-specified scores across the testable tissue/age/cohort
strata. Expression-matched empirical p reported alongside the permutation p.

## Strata, reported separately, never pooled
RR-10 (OSD-563 cerebellum, OSD-564 hippocampus, OSD-612 cerebral hemisphere), female only.
RRRM-2 (OSD-561, OSD-562, OSD-613), young (12 w) and old (29 w), ISS-T and LAR separately,
cohorts reconstructed as in the previous audit, which found seven euthanasia-location
conflicts. Tissues within a mission come from overlapping animals and are not independent.

## Sensitivity analyses, fixed in advance
1. rRNA-filtered tables where available.
2. Leave-one-animal-out for every score that reaches nominal significance.
3. mt-excluded renormalization (the compositional test above).
4. The eight named genes versus the other five, repeated from the previous work only as a
   continuity check, not as a new claim.

## What this cannot do, stated before the analysis
No metabolite was measured in these animals. TMAO and GDCA concentrations are unknown here.
No causal claim, no mediator claim, no diagnostic meaning. Sex differs between the published
acute male experiment and the RR-10 female animals. Exposure is 2 hours of an injected
metabolite versus weeks of spaceflight. Permutation assumes exchangeability, which cage and
batch structure can violate. Negative results are reported in full.
