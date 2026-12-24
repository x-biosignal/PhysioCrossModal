# Methods on the multimodal container

[`length()`](https://rdrr.io/r/base/length.html),
[`names()`](https://rdrr.io/r/base/names.html), `[` and `[[` for the
multimodal container are defined once, in PhysioExperiment, and are
imported from there. They are not redefined here: two definitions of the
same method on the same class is exactly the divergence this package's
own container was unified away to prevent.

## Details

One behaviour changed in the move, deliberately. The `[` defined here
selected a time window by computing `floor(t * rate) + 1` from each
modality's sampling rate alone. That ignored each stream's start offset
on the shared clock, so a window taken from modalities that did not
start together returned mismatched spans; it also rebuilt the alignment
table from defaults, resetting every offset to zero, and discarded the
sample map. Selection is now made on each sample's actual time, the
clock is preserved, and each stream's offset is updated to its first
retained sample. For windows whose bounds land on sample times -
including all simultaneously started data with grid-aligned bounds - the
selection is unchanged.

The cache accessors
[`couplingResults()`](https://x-biosignal.github.io/PhysioCrossModal/reference/couplingResults.md)
and `couplingResults<-` are defined in `coupling-wrapper.R`, where the
cache itself lives.

## See also

[`timeWindow`](https://rdrr.io/pkg/PhysioExperiment/man/timeWindow.html),
[`MultiPhysioExperiment`](https://rdrr.io/pkg/PhysioExperiment/man/MultiPhysioExperiment.html)
