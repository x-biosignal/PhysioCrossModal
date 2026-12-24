# Integrating Modalities: Multi-Modal Fusion with PhysioCrossModal

## The integration problem

Movement is measured in many modalities — joint **kinematics**,
**kinetics** (forces), **EMG**, **IMU** — and the scientifically
interesting question is usually not any one of them but *what they
share*. `PhysioCrossModal` provides a family of **multi-modal fusion**
methods that take several time-aligned modality blocks and answer
complementary questions:

- what is **shared across** all modalities vs **specific to** each? —
  [`jive()`](https://x-biosignal.github.io/PhysioCrossModal/reference/jive.md),
  [`multipleFactorAnalysis()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multipleFactorAnalysis.md)
- which **directions co-vary** between two modalities? —
  [`cca()`](https://x-biosignal.github.io/PhysioCrossModal/reference/cca.md),
  [`plsBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plsBlocks.md)
- is there a **common latent drive**? —
  [`coupledNMF()`](https://x-biosignal.github.io/PhysioCrossModal/reference/coupledNMF.md)
- how related are the modalities **as a whole**? —
  [`rvCoefficient()`](https://x-biosignal.github.io/PhysioCrossModal/reference/rvCoefficient.md),
  [`distanceCorrelation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/distanceCorrelation.md),
  [`representationalSimilarity()`](https://x-biosignal.github.io/PhysioCrossModal/reference/representationalSimilarity.md)
- one composite **index** / design matrix / latent model —
  [`multimodalGaitIndex()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multimodalGaitIndex.md),
  [`fuseBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/fuseBlocks.md),
  [`crossBlockFactor()`](https://x-biosignal.github.io/PhysioCrossModal/reference/crossBlockFactor.md)

Every method takes a list of matrices that **share the observation
dimension** (rows = the same subjects, or gait-cycle points, or time
samples), with each modality contributing its own columns (features).

``` r

library(PhysioCrossModal)

# two aligned modality blocks: rows = the same 200 observations (e.g. subjects),
# columns = each modality's features
kinematics <- matrix(rnorm(200 * 12), 200, 12)   # e.g. joint-angle features
kinetics   <- matrix(rnorm(200 *  8), 200,  8)   # e.g. ground-reaction-force features
```

## Shared vs modality-specific: JIVE

**JIVE** (Joint and Individual Variation Explained) splits each block
into a low-rank **joint** structure common to *all* modalities, low-rank
**individual** structure specific to each, and residual. The joint
scores are the *integrated representation*; the variance table tells you
how much of each modality is shared.

``` r

fit <- jive(list(kinematics = kinematics, kinetics = kinetics),
            rank_joint = 2, rank_individual = 2)

fit$variance          # joint / individual / residual fraction per modality
fit$joint_scores      # the shared component scores (integrated representation)

# relate the shared component to an outcome (e.g. walking speed):
# cor(fit$joint_scores[, 1], speed)
```

**Multiple Factor Analysis** is a block-balanced global PCA — each block
is scaled so a large or high-variance modality cannot dominate the
shared factors.

``` r

mfa <- multipleFactorAnalysis(list(kinematics, kinetics), ncomp = 3)
mfa$explained         # variance per global factor
mfa$contributions     # each block's contribution to each factor
```

## Covarying directions: CCA and PLS

**Canonical correlation** finds the linear combinations of two
modalities whose scores are maximally *correlated* (auto-regularised
when features exceed observations); **two-block PLS** maximises
*covariance* instead, and is robust in high dimensions.

``` r

cc <- cca(kinematics, kinetics)
cc$cor                # canonical correlations (decreasing)
cc$xscores; cc$yscores

pl <- plsBlocks(kinematics, kinetics, ncomp = 2)
pl$correlation        # score correlation per component
```

## A common latent drive: coupled NMF

When two **non-negative** modalities share a latent drive (e.g. EMG
envelopes and a kinematic-speed envelope driven by the same temporal
command),
[`coupledNMF()`](https://x-biosignal.github.io/PhysioCrossModal/reference/coupledNMF.md)
estimates one shared factor `W` with modality-specific loadings.

``` r

emg    <- abs(matrix(rnorm(200 * 6), 200, 6))   # non-negative
imu    <- abs(matrix(rnorm(200 * 4), 200, 4))
cn <- coupledNMF(emg, imu, rank = 2)
cn$shared             # W: the common drive
cn$vaf_x; cn$vaf_y    # fit per modality
```

## Whole-block association

[`rvCoefficient()`](https://x-biosignal.github.io/PhysioCrossModal/reference/rvCoefficient.md)
is a multivariate correlation between two blocks;
[`distanceCorrelation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/distanceCorrelation.md)
also captures **non-linear** dependence (zero iff independent);
[`representationalSimilarity()`](https://x-biosignal.github.io/PhysioCrossModal/reference/representationalSimilarity.md)
compares each modality’s *geometry of observations* (RSA). All offer
permutation p-values.

``` r

rvCoefficient(kinematics, kinetics, permutations = 1000)$rv
distanceCorrelation(kinematics, kinetics, permutations = 1000)$dcor
representationalSimilarity(list(kin = kinematics, kinet = kinetics))$similarity
```

A low RV with a high canonical correlation means the coupling is real
but *low-dimensional* — read several lenses together.

## One index, one matrix, one latent model

A **composite multi-modal gait index** (Gait-Deviation-Index style, but
spanning modalities) scores how far a subject’s multi-modal feature
vector lies from a normative reference, with a per-modality breakdown:

``` r

reference <- matrix(rnorm(300 * 20), 300, 20)     # controls
subjects  <- matrix(rnorm(10 * 20), 10, 20)
blocks    <- list(kinematics = 1:8, kinetics = 9:14, emg = 15:20)
idx <- multimodalGaitIndex(subjects, reference, blocks = blocks)
idx$index          # ~100 = typical; lower = more deviant
idx$by_modality    # which modality drives each subject's deviation
```

[`fuseBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/fuseBlocks.md)
produces a single block-balanced design matrix for downstream multi-view
machine learning, and
[`crossBlockFactor()`](https://x-biosignal.github.io/PhysioCrossModal/reference/crossBlockFactor.md)
fits a common-factor model that flags which latent factors are **shared
across modalities** vs modality-specific.

``` r

fused <- fuseBlocks(list(kinematics, kinetics), method = "mfa")$matrix
cf <- crossBlockFactor(list(kinematics, kinetics), nfactors = 2)
cf$shared          # TRUE for factors that load on >= 2 modalities
```

## Choosing a method

| question | method |
|----|----|
| what is shared vs modality-specific? | [`jive()`](https://x-biosignal.github.io/PhysioCrossModal/reference/jive.md) |
| block-balanced shared factors | [`multipleFactorAnalysis()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multipleFactorAnalysis.md) |
| which directions co-vary? (correlation / covariance) | [`cca()`](https://x-biosignal.github.io/PhysioCrossModal/reference/cca.md) / [`plsBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plsBlocks.md) |
| a common non-negative drive | [`coupledNMF()`](https://x-biosignal.github.io/PhysioCrossModal/reference/coupledNMF.md) |
| whole-block association (linear / non-linear / geometry) | [`rvCoefficient()`](https://x-biosignal.github.io/PhysioCrossModal/reference/rvCoefficient.md) / [`distanceCorrelation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/distanceCorrelation.md) / [`representationalSimilarity()`](https://x-biosignal.github.io/PhysioCrossModal/reference/representationalSimilarity.md) |
| one composite deviation score | [`multimodalGaitIndex()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multimodalGaitIndex.md) |
| feature-level fusion for ML | [`fuseBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/fuseBlocks.md) |
| shared vs specific latent factors | [`crossBlockFactor()`](https://x-biosignal.github.io/PhysioCrossModal/reference/crossBlockFactor.md) |

## Correctness

These methods are **cross-validated against independent, established
implementations** —
[`cca()`](https://x-biosignal.github.io/PhysioCrossModal/reference/cca.md)
vs base `cancor`,
[`distanceCorrelation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/distanceCorrelation.md)
vs `energy::dcor`,
[`rvCoefficient()`](https://x-biosignal.github.io/PhysioCrossModal/reference/rvCoefficient.md)
vs `FactoMineR::coeffRV`,
[`multipleFactorAnalysis()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multipleFactorAnalysis.md)
vs `FactoMineR::MFA`,
[`representationalSimilarity()`](https://x-biosignal.github.io/PhysioCrossModal/reference/representationalSimilarity.md)
vs `vegan::mantel`,
[`crossBlockFactor()`](https://x-biosignal.github.io/PhysioCrossModal/reference/crossBlockFactor.md)
vs [`stats::factanal`](https://rdrr.io/r/stats/factanal.html), and
[`jive()`](https://x-biosignal.github.io/PhysioCrossModal/reference/jive.md)
against its exact algebraic identity — agreeing to machine precision, in
addition to the packaged unit tests.

## See also

- [`vignette("coupling-analysis", package = "PhysioCrossModal")`](https://x-biosignal.github.io/PhysioCrossModal/articles/coupling-analysis.md)
  — pairwise cross-modal coupling (coherence, phase, PAC, Granger).
- The `MultiPhysioExperiment` container for storing and aligning
  modalities.
