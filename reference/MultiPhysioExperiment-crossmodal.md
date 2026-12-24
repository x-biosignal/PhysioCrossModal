# The multimodal container

PhysioCrossModal used to define its own `MultiPhysioExperiment` class,
holding `experiments` / `alignment` / `sampleMap` / `couplingResults`.
That class no longer exists here: the ecosystem has a single multimodal
container, defined in PhysioExperiment, and this package is an analysis
package that takes it as input.

## Details

The constructor and every accessor keep their names and return types, so
existing code runs unchanged:
[`MultiPhysioExperiment()`](https://rdrr.io/pkg/PhysioExperiment/man/MultiPhysioExperiment.html),
[`experiments()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
[`modalities()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
[`samplingRates()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
[`nModalities()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
[`alignment()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html),
`alignment<-`, [`length()`](https://rdrr.io/r/base/length.html),
[`names()`](https://rdrr.io/r/base/names.html), `[`, `[[`.
[`alignment()`](https://rdrr.io/pkg/PhysioExperiment/man/multiphysio-legacy-accessors.html)
is now a view computed from the container's shared clock rather than a
separately stored table, so the alignment and the signals cannot drift
apart.

Containers saved under the old class are converted by
[`migrateContainer`](https://rdrr.io/pkg/PhysioExperiment/man/migrateContainer.html)
or read with
[`readPhysioRDS`](https://rdrr.io/pkg/PhysioExperiment/man/readPhysioRDS.html).

## See also

[`MultiPhysioExperiment`](https://rdrr.io/pkg/PhysioExperiment/man/MultiPhysioExperiment.html),
[`couplingAnalysis`](https://x-biosignal.github.io/PhysioCrossModal/reference/couplingAnalysis.md),
[`couplingResults`](https://x-biosignal.github.io/PhysioCrossModal/reference/couplingResults.md)
