# PhysioCrossModal: Cross-Modal Coupling Analysis for Physiological Signals

Coupling, connectivity, synchrony and multi-block fusion between
physiological signals of different modalities (EEG, EMG, ECG, EDA,
MoCap, fNIRS, ...). It adds the `MultiPhysioExperiment` container for
holding several `PhysioExperiment` objects recorded at different
sampling rates with temporal alignment, and an analysis surface for
spectral, phase, directed and time-domain coupling plus surrogate-based
inference.

## Container and alignment

Build and inspect with
[`MultiPhysioExperiment()`](https://rdrr.io/pkg/PhysioExperiment/man/MultiPhysioExperiment.html),
[`experiments()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
[`modalities()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
[`nModalities()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
[`samplingRates()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
[`alignment()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
[`mergePhysio()`](https://x-biosignal.github.io/PhysioCrossModal/reference/mergePhysio.md).
Put modalities on a common clock with
[`alignSignals()`](https://x-biosignal.github.io/PhysioCrossModal/reference/alignSignals.md),
[`alignToRate()`](https://x-biosignal.github.io/PhysioCrossModal/reference/alignToRate.md),
[`elasticAlign()`](https://x-biosignal.github.io/PhysioCrossModal/reference/elasticAlign.md),
[`warpApply()`](https://x-biosignal.github.io/PhysioCrossModal/reference/warpApply.md).

## Spectral coupling

[`coherence()`](https://x-biosignal.github.io/PhysioCrossModal/reference/coherence.md),
[`coherenceMatrix()`](https://x-biosignal.github.io/PhysioCrossModal/reference/coherenceMatrix.md),
[`crossSpectrum()`](https://x-biosignal.github.io/PhysioCrossModal/reference/crossSpectrum.md),
[`multitaperCoherence()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multitaperCoherence.md),
[`waveletCoherence()`](https://x-biosignal.github.io/PhysioCrossModal/reference/waveletCoherence.md),
[`laggedCoherence()`](https://x-biosignal.github.io/PhysioCrossModal/reference/laggedCoherence.md),
[`crossWaveletTransform()`](https://x-biosignal.github.io/PhysioCrossModal/reference/crossWaveletTransform.md).

## Phase synchrony

[`phaseLockingValue()`](https://x-biosignal.github.io/PhysioCrossModal/reference/phaseLockingValue.md),
[`phaseLagIndex()`](https://x-biosignal.github.io/PhysioCrossModal/reference/phaseLagIndex.md),
[`weightedPLI()`](https://x-biosignal.github.io/PhysioCrossModal/reference/weightedPLI.md),
[`ciPLV()`](https://x-biosignal.github.io/PhysioCrossModal/reference/ciPLV.md),
[`waveletPLV()`](https://x-biosignal.github.io/PhysioCrossModal/reference/waveletPLV.md),
[`pairwisePhaseConsistency()`](https://x-biosignal.github.io/PhysioCrossModal/reference/pairwisePhaseConsistency.md),
[`phaseSlopeIndex()`](https://x-biosignal.github.io/PhysioCrossModal/reference/phaseSlopeIndex.md).

## Phase-amplitude coupling

[`phaseAmplitudeCoupling()`](https://x-biosignal.github.io/PhysioCrossModal/reference/phaseAmplitudeCoupling.md),
[`comodulogram()`](https://x-biosignal.github.io/PhysioCrossModal/reference/comodulogram.md),
[`modulationIndex()`](https://x-biosignal.github.io/PhysioCrossModal/reference/modulationIndex.md).

## Directed and time-domain coupling

[`grangerCausality()`](https://x-biosignal.github.io/PhysioCrossModal/reference/grangerCausality.md),
[`partialDirectedCoherence()`](https://x-biosignal.github.io/PhysioCrossModal/reference/partialDirectedCoherence.md),
[`directedTransferFunction()`](https://x-biosignal.github.io/PhysioCrossModal/reference/directedTransferFunction.md),
[`transferEntropy()`](https://x-biosignal.github.io/PhysioCrossModal/reference/transferEntropy.md),
[`orthogonalizedAEC()`](https://x-biosignal.github.io/PhysioCrossModal/reference/orthogonalizedAEC.md);
[`crossCorrelation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/crossCorrelation.md),
[`slidingCrossCorrelation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/slidingCrossCorrelation.md),
[`mutualInformation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/mutualInformation.md).

## Unified coupling API

[`couplingAnalysis()`](https://x-biosignal.github.io/PhysioCrossModal/reference/couplingAnalysis.md)
dispatches to any single method by name;
[`couplingMatrix()`](https://x-biosignal.github.io/PhysioCrossModal/reference/couplingMatrix.md)
computes a pairwise matrix for any supported method.

## Multi-block fusion

[`jive()`](https://x-biosignal.github.io/PhysioCrossModal/reference/jive.md),
[`multipleFactorAnalysis()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multipleFactorAnalysis.md),
[`cca()`](https://x-biosignal.github.io/PhysioCrossModal/reference/cca.md),
[`plsBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plsBlocks.md),
[`coupledNMF()`](https://x-biosignal.github.io/PhysioCrossModal/reference/coupledNMF.md),
[`fuseBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/fuseBlocks.md),
[`crossBlockFactor()`](https://x-biosignal.github.io/PhysioCrossModal/reference/crossBlockFactor.md),
[`rvCoefficient()`](https://x-biosignal.github.io/PhysioCrossModal/reference/rvCoefficient.md),
[`distanceCorrelation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/distanceCorrelation.md),
[`representationalSimilarity()`](https://x-biosignal.github.io/PhysioCrossModal/reference/representationalSimilarity.md),
[`multimodalGaitIndex()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multimodalGaitIndex.md).

## Statistical inference and visualization

[`surrogateTest()`](https://x-biosignal.github.io/PhysioCrossModal/reference/surrogateTest.md),
[`surrogateMatrixTest()`](https://x-biosignal.github.io/PhysioCrossModal/reference/surrogateMatrixTest.md),
[`bootstrapCI()`](https://x-biosignal.github.io/PhysioCrossModal/reference/bootstrapCI.md),
[`lodoGeneralization()`](https://x-biosignal.github.io/PhysioCrossModal/reference/lodoGeneralization.md);
[`plotCoherenceSpectrum()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plotCoherenceSpectrum.md),
[`plotCouplingMatrix()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plotCouplingMatrix.md),
[`plotCouplingTimecourse()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plotCouplingTimecourse.md),
[`plotWaveletCoherence()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plotWaveletCoherence.md),
[`plotComodulogram()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plotComodulogram.md).

## Simulated data for trying the methods

[`make_coupled_signals()`](https://x-biosignal.github.io/PhysioCrossModal/reference/make_coupled_signals.md),
[`make_directed_signals()`](https://x-biosignal.github.io/PhysioCrossModal/reference/make_directed_signals.md),
[`make_eeg_emg()`](https://x-biosignal.github.io/PhysioCrossModal/reference/make_eeg_emg.md).

## Where to go next

The data model and single-modality analysis live in PhysioExperiment and
PhysioAnalysis. Coupling measures are associations, not proof of a
biological mechanism: read each function's help for its interpretation
caveats (e.g. PAC and Granger causality). See
[`vignette("introduction", package = "PhysioCrossModal")`](https://x-biosignal.github.io/PhysioCrossModal/articles/introduction.md)
and
[`vignette("coupling-analysis", package = "PhysioCrossModal")`](https://x-biosignal.github.io/PhysioCrossModal/articles/coupling-analysis.md).

## See also

Useful links:

- <https://github.com/x-biosignal/PhysioCrossModal>

- <https://x-biosignal.r-universe.dev/PhysioCrossModal>

- <https://x-biosignal.github.io/PhysioCrossModal>

- Report bugs at
  <https://github.com/x-biosignal/PhysioCrossModal/issues>

## Author

**Maintainer**: Yusuke Matsui <mail.to.matsui@gmail.com>
