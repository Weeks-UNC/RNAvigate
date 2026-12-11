# Changelog

## 1.2.2 (December 11, 2026)

### Fixes

- **DeltaSHAPE significance calls change:** the Z-factor now multiplies the summed
  standard errors of both samples by 1.96, not only the second sample's. Rerun any
  analysis that used `DeltaSHAPE`.
- fixes wrong colors for classes stored as floats, such as protections and
  enhancements drawn the same color after alignment
- fixes `SecondaryStructure.scale()` failing with integer drawing coordinates
- fixes `set_figure_size()` on arc plots replacing y-limits set by the user
- fixes `plot_options()` leaving out data keywords that are a default in the second
  or later sample, and printing a placeholder under `plot_linreg`
- fixes `plot_options()` not offering `plot_qc` for SHAPE-MaP profiles with log data

## 1.2.1 (December 1, 2026)

Version 1.2.0 failed its release checks and was never published to PyPI, so 1.2.1
includes everything in 1.2.0 below.

### Fixes

- fixes `rnavigate.examples.quinaxoline` failing when loaded first
- fixes `get_sequence()` raising when no sample is given
- fixes `plot_arcs_compare(region=...)` drawing the whole alignment axis instead of
  the region
- fixes `SecondaryStructure.pair_nts` returning an object array on older pandas
- sorts interactions with a stable sort, so interactions with equal values draw in
  input order on every numpy and pandas version
- raises the minimum biopython version to 1.80

### Development

- CI installs from `uv.lock` on pinned runners, and a monthly workflow tests the oldest
  and newest allowed dependency versions

## 1.2.0 (November 30, 2026)

### Tracks: `tracks=` and `plot_tracks()`

A **track** is a band drawn along a plot's nucleotide axis. Plots that draw tracks now
share one model, the **track stack**, with a fixed physical size: a track height unit
is 1/16 in in every plot, so tracks keep their size at any figure size, region length,
or print width. A **profile track** draws a profile as one colored cell per nucleotide,
which stays readable on RNAs where profile bars are too thin to see. See the
[tracks guide](https://rnavigate.readthedocs.io/en/latest/guides/tracks.html).

New arguments and plots:

- adds `tracks=` to `plot_arcs()`, `plot_profile()`, `plot_skyline()`, and
  `plot_circle()`: a list of track dictionaries, drawn top to bottom in list order
  (on a circle, from the outside in), above the tracks from `annotations=`,
  `domains=`, and `seqbar=`. Each dictionary draws exactly one track
  - types: `profile`, `domains`, `annotations` (a list overlays in one track),
    `sequence`, and `gap` (`{"gap": n}` adds `n` units of space)
  - optional keys: `height` (track height units; defaults are sequence 2, annotations
    2, domains 3, profile 3), `label`, `shared` (resolve once from the first sample and
    draw on every axes), and `font` (`family`, `size`, `weight`, `style`, `variant`,
    `stretch`; sequence and domain tracks)
  - a malformed track dictionary raises `ValueError` before any data is loaded
  - `seqbar=`, `domains=`, and `annotations=` keep working as shorthand for default
    tracks below the track dictionaries
- adds `rnav.plot_tracks(samples, tracks)`: track stacks only, with no arcs or bars.
  Every sample's tracks share one axes, grouped by track (`group_by="track"`, the
  default) or by sample (`group_by="sample"`), each group under a bracket with a
  group label, and the nucleotide axis below the whole stack. The figure is
  0.03 in wide per nucleotide and exactly as tall as its tracks
- adds profile tracks: `tracks=[{"profile": X}]`, where `X` is anything `profile=`
  accepts, in the profile's own colors and with its colorbar, blank where its values
  are missing or filtered out. A profile track of the profile drawn as bars adds no
  second colorbar
- adds projected sequence tracks: `tracks=[{"sequence": X}]`, where `X` is a data
  keyword, a sequence string, or a data object, draws `X` aligned to the plotting
  sequence: the source's nucleotide in its own color at each aligned position (so
  mismatches show), blank where unaligned. Labelled with the keyword, else
  "sequence". `{"sequence": True}` draws the plotting sequence
- adds `group_by` to `plot_skyline()`: every sample's tracks are drawn once below the
  overlaid lines, grouped as on `plot_tracks()`. The `annotations=`, `domains=`, and
  `seqbar=` tracks come from the first sample, below the track dictionaries; an
  invalid `group_by` raises `ValueError`
- adds `track_labels` to `plots.AP`, `plots.Profile`, `plots.Skyline`, `plots.Circle`,
  and `plots.Tracks`: `plot_kwargs={"track_labels": False}` hides every track label
  (and bracket)

Circle plots:

- `plot_circle()` draws `annotations=` as annotation tracks outside the nucleotide
  ring: one 1/8-in track per annotation, the first nearest the ring, labelled in the
  5'/3' opening. Every annotation type works; span, primer, and group annotations used
  to raise. At the default size the ring keeps its radius and the figure grows by the
  stack; with `width_ax_in`/`height_ax_in` the ring shrinks to fit. Tracks keep their
  size in inches when the figure is resized
- `plot_circle(tracks=)` can draw every track type around the ring, including sequence
  and domain tracks, which circle plots had no way to draw. Letters follow the circle
  clockwise, never flipped; domain names are flipped on the bottom half. A gap track
  is unrelated to `gap=`, the 5'/3' opening in degrees
- every circle plot draws outward major and minor tick marks at the `nt_ticks`
  positions on the outer spine
- (BEHAVIOR CHANGE) `plot_circle()` maps every sample's data to the plotting sequence
  resolved from the first sample, as `plot_arcs()` does, so a `sequence=` keyword is
  no longer resolved separately for each sample

### Track building blocks

- adds `rnavigate.plots.track_stack.TrackStack`, the one model for the tracks drawn
  along a plot's nucleotide axis: default heights and labels, shorthand order, gap
  tracks, and drawing in 1/16-in units
  - `TrackStack.grouped()` orders every sample's tracks into track groups and plans
    their brackets (`TrackStack.brackets`)
  - `draw_linear(anchor="baseline" | "below_axes")` draws the stack up from y = 0 or
    down from the axes' bottom edge, with brackets and group labels left of the track
    labels
  - `draw_circular()` draws the stack outward from a circle plot's ring
- adds `rnavigate.plots.track_transform()` and `circle_track_transform()` to build
  live transforms for track bands (in data units or inches), which follow later
  changes to the axes limits and figure size
- adds `rnavigate.plots.plot_profile_track()`, `plot_sequence_track_circle()`,
  `plot_domain_track_circle()`, `plot_profile_track_circle()`, and
  `plot_annotation_track_circle()`
- adds `rnavigate.plots.plot_annotation_bars()`, bar-mode annotation drawing split out
  of `plot_annotation_track()`
- adds `rnavigate.plots.Tracks`, the plot behind `plot_tracks()`: always one axes
  (`rows`/`cols` raise)
- adds `Skyline.plot_tracks()`, called once after the per-sample `plot_data()` calls,
  which draws every sample's tracks, and `tracks=` to `AP.plot_data()` and
  `Profile.plot_data()`
- adds `track_stack_in` to `Profile.set_axis()`: the nucleotide axis sits that far
  below the axes

### Changes to how default figures look

- (AESTHETIC CHANGE) the sequence track is 1/8 in tall with its letters centered
  vertically (letters used to sit on the track's bottom edge), on every plot that
  draws one
- (AESTHETIC CHANGE) arc-plot tracks are a fixed physical size (1/16 in per unit:
  sequence 1/8 in, domains 3/16 in, each annotation 1/8 in) and keep it when the
  figure is resized or printed narrow; they used to scale with the arcs. Top-panel
  arcs and bars are lifted above the tracks
- (AESTHETIC CHANGE) domain names are a fixed 9 pt at every track height (they were
  1.5 times the track height in data units, which was 9 pt at the default heights)
- (AESTHETIC CHANGE) arc-plot track labels are drawn as a tick mark and right-aligned
  text at the axes' left edge rather than as y-tick labels, and the left margin (and
  the gap between columns) grows to fit the widest label instead of a fixed 0.5 in
- (AESTHETIC CHANGE) profile-plot tracks (`plot_profile()`) are labelled by default
  ("sequence", "domains", annotation names) and are a fixed physical size below the
  axes, in track stack order: annotations top to bottom in list order (the first
  annotation used to sit lowest), then domains, then the sequence. The bottom margin
  and the gap between rows grow by the stack's height, so the stack is not clipped,
  and the left margin grows to fit the widest label
- (AESTHETIC CHANGE) skyline-plot tracks (`plot_skyline()`) are labelled by default,
  as on profile plots, and are a fixed physical size below the axes, in track stack
  order (the first annotation used to sit lowest). The bottom margin grows by the
  stack's height and the left margin by the widest label; the stack used to be sized
  as a fraction of the axes height
- (AESTHETIC CHANGE) the `plot_shapemapper()` sequence row is a 1/8-in band along the
  bottom edge of the profile axes, with centered letters (letters sat on the axes'
  bottom edge)
- (AESTHETIC CHANGE) the `plot_alignment()` and `plot_arcs_compare()` sequence rows
  have centered letters (the second sequence used to hang from the top edge of its
  row), and the `plot_arcs_compare()` middle area grows from about 0.18 in to 0.375 in:
  two 1/8-in sequence rows, 1/8 in apart, with the second sequence's nucleotide
  numbers at the top of the area
- `plot_sequence_track()` draws nothing at "." positions (unaligned positions of an
  aligned sequence); they were drawn as a grey "." letter or bar

### API changes

- (API CHANGE) the track primitives in `rnavigate.plots` draw one track type into a
  band of a given transform: `transform`, `offset`, and `height` replace `yvalue`,
  `ytrans`, `top`, and `bottom`. There are no wrappers for the old signatures
  - `plot_sequence_track(ax, sequence, transform, offset, height, region="all",
    font=None)`; `verticalalignment` is gone: letters are always centered vertically
    in the band
  - `plot_domain_track(ax, spans, transform, offset, height, region="all",
    font=None)`; domain names default to 9 pt
  - `plot_annotation_track(ax, annotation, transform, offset, height, region="all")`;
    `mode` is gone and `mode="bar"` moves to `plot_annotation_bars()`
  - `plot_sequence_alignment(ax, alignment, labels, transform, offset, height)`
- (API CHANGE) removes `rnavigate.plots.plot_annotation_circle()`, the highlight at
  the ring, with no option to keep it
- (API CHANGE) `Circle.set_figure_size()` makes square axes: `width_ax_in` or
  `height_ax_in` sets both (the smaller, if both are given), as does the smaller of
  `width_ax_rel` and `height_ax_rel`
- (API CHANGE) `Skyline.plot_data()` draws one sample's lines only: `annotations`,
  `domains`, `seqbar`, and `annotations_mode` move to `Skyline.plot_tracks()`, and
  `Skyline.track_height` is removed
- (API CHANGE) removes `AP.plot_data(track_height=)`; `plot_arcs_compare()` now
  reserves its middle area with an internal gap track through `AP.plot_data(tracks=)`
- (API CHANGE) removes `track_height`, `yticks`, and `ylabels` from `AP.set_axis()`;
  arc plots no longer use y ticks for tracks
- an invalid `annotation_mode` / `annotations_mode` with annotations now raises
  `ValueError` instead of `AssertionError`

### Fixes

- fixes `profile=` and `interactions=` dicts with a `"sequence"` key being changed by
  plotting: the dict kept the first sample's resolved sequence, so later samples (and
  later calls) positioned `exclude_nts`/`isolate_nts` against the first sample's data
- fixes bar-mode annotation spans (`annotation_mode="bar"`, `annotations_mode="bar"`)
  covering an extra 0.5 nt on each side: a span from 1 to 12 now covers 0.5 to 12.5
- fixes `sequence=` (and other sequence arguments) raising `OSError: File name too
  long` for a sequence string longer than 255 nucleotides

## 1.1.5 (October 8, 2026)

- adds `max_arc_height` argument to `plot_arcs()` and `plot_arcs_compare()` to limit
  arc height for long-range arcs in long RNAs
  - `None` (default) keeps the current semicircles
  - a number draws arcs as flat-top pill shapes whose height approaches
    `max_arc_height`
- adds `rnavigate.plots.get_arc_shape()` and `get_arc_height()` arc geometry
  helpers

## 1.1.4 (July 31, 2026)

- (BREAKING CHANGE) removes `Sample.filter_interactions()`. see `rnav.resolve_data()`
- adds `rnav.resolve_data()` to resolve data keywords, bare `Data` object, or a
  filter/colorscheme dict into a fully-resolved `Data` object
  - used internally by `PlottingArgumentParser` for all `plot_*()` functions
  - now processes `profile` dicts similar to `interactions` dicts
- adds `Profile.filter()`, matching `Interactions.filter()` behavior
  - adds `sequence` argument to `Profile/Interactions.filter()` to interpret position
    filtering in another sequence's coordinate frame, translated via alignment
  - adds range support to position filtering in `Profile/Interactions.filter()`
  - (BEHAVIOR CHANGE) `LinReg`, `ROC`, and `NucleotideDistribution` plots now read
    profile values through `get_plotting_dataframe()`, so positions previously masked
    out by `Profile.filter()` are excluded from these plots as well
- fixes `Data.error_column` printing a spurious "missing expected error column" warning
  when no error column is configured

## 1.1.3 (July 2026)

- (BREAKING CHANGE) removes `"dmsmap"` as a data keyword.
  - It was not clear that it was a shorthand for `shapemap` with `normalize="DMS"`.
  - Users should instead use `shapemap` with the `normalize` argument.
- adds ability to plot a second profile with `plot_arcs()` using `profile2` argument
- adds support for msDMS-MaP files:
  - `shapemap_N7G` data keyword and `SHAPEMaP.from_N7G()` classmethod for `profile.txtga`
  - `ringmap_N7G` data keyword and `RINGMaP.from_N7G()` classmethod for `concat_rings.txt`
- adds replicate averaging to all `Profile` subclasses (issue #39):
  - If a `Profile` subclass receives a list as `input_data`, it dispatches to the `.from_replicates()` constructor
  - The active metric column is averaged across replicates; SEM is stored as `<metric_column>_sem` and registered as the `error_column`
- adds `normalize_kwargs` parameter to Profile class to allow normalization for any subclass
- fixes `StructureCoordinates.flip()` raising `ValueError: output array is read-only`
- fixes `OSError: File name too long` when a raw sequence string is passed as `input_data` to a data object constructor
- fixes confusing `AttributeError` when `SecondaryStructure` `input_data` is not a valid file path (issue #37)
- fixes uninformative errors for missing or misnamed input files — the specific error message now surfaces at the top of the traceback (issue #25)
- fixes annotation colorbar not appearing in `plot_ss`
- fixes VARNA secondary structures rendering upside down by default
- fixes errors caused by non-ACGU nucleotides (e.g. inosine `I`) in `Motif` annotation pattern matching and profile normalization (issue #40)

## 1.1.2 (June 2026)

- improves documentation and examples
  - adds developer installation guide
  - tests notebooks in CI and on ReadTheDocs to ensure they stay functional
- improves pre-commit
  - adds nbstripout to remove large output cells from notebooks
  - adds automatic linting and formatting with Ruff
  - adds "uv lock" to pre-commit and CI
  - adds testing with pytest
- improves CI workflow
  - adds uv lock check
  - adds Sphinx documentation build testing
- improves CD workflow
  - adds Dockerfile and publish to Docker Hub on release
- improves packaging and distribution
  - adds Bioconda recipe
  - adds environment.yml for conda installation until Bioconda package is available
- Improves devcontainer setup and documentation
  - adds ipykernel installation to postCreateCommand for Jupyter notebook support
  - adds pre-commit install to postCreateCommand for pre-commit hooks
  - adds port forwarding for documentation building and preview with sphinx-autobuild
- removes numpy-style docstring formatting issues
- improves pyproject.toml package structure
  - makes example data available
  - adds ipykernel to docs extras for building notebooks
  - removes unneeded dependencies from main and dev extra

## 1.1.0 and 1.1.1 (May 2026)

- Updated packaging details and dependencies for PyPI release
- Created pytest suite with unit and smoke tests data classes and plotting functions
- Set up CI with GitHub Actions on push/PR to main
  - run tests with pytest, lint with ruff, and test across Python 3.9, 3.10, 3.11
- Set up CD with GitHub Actions to publish to PyPI on release
- Migrated from Black/isort/pylint to Ruff for code formatting and linting
- Fixed minor bugs and added small features to data and plots along the way

## 1.0.0-alpha (November 2023)

This version is a large departure from v0.2.0, while trying to maintain a
familiar interface.

If you're coming from version 0.2.0, there are many syntax changes. In order to
preserve the functionality of your old notebooks, do not pull these changes to
your existing RNAvigate folder. Instead, follow the {doc}`/get_started/installation` guide.

NOTES:

- Argument names are fewer, clearer, and more standardized:

  | new names | old names |
  | --- | --- |
  | structure or structure2 | ss, ct, comp |
  | sequence | fit_to, dataframe, filepath, seq_source, fasta |
  | interactions or interactions2 | ij, ij2 |
  | colors | nt_color, color, colormap, etc. |
  | input_data | dataframe, filepath |
  | metric_defaults | column, err_column, color_column, cmap, norm, min_max |

- SequenceChecker analysis adds tools to quickly compare sequences.
- Multiple sequence alignment is partially implemented.
- All arguments are explicitly named for high level functions (no more kwargs)
- Removed these standard data keywords:

  - log: log files can now be passed during ShapeMaP profile creation
  - dmsmap: shapemap keyword accepts normalization="DMS", "eDMS", "boxplot"
  - allcorrs: this was just a duplicate for ringmap
  - groups: now called "group" and annotates 1 group at a time

- data keywords are more flexible:

  - can be arbitrary strings
  - optional arguments can be passed to data class constructor

- Loading a genome fasta and transcriptome annotation (GTF) allows:

  - extracting Transcript sequences given a transcript ID
  - annotating exon junctions and coding sequences
  - extracting transcript profile or annotation from bed and NarrowPeak files

- calculations on profiles:

  - Normalizations: (uses code from RNATools ReactivityProfile)

    - "DMS", "eDMS", "boxplot", "percentile"
    - options for setting bounds and flexible grouping by nucleotide

  - Rolling windows:

    - mean, median, average, custom function
    - setting window size

- SecondaryStructure class (new name) combines all file formats

  - Added parsing for FORNA and R2DT structure diagrams in json format

    - `"extension":"forna"` and `"extension":"r2dt"` differentiate these files

- Profile plots can now have horizontal annotation tracks
- Sequence alignment changes:

  - data objects have get_aligned_data which returns a copy with new positions
  - option to use secondary structure alignments (uses RNAlign2D algorithm)
  - more understandable sequence alignment figures.
  - flipping an alignment (seq1->seq2 becomes seq2->seq1)

- Interactions and Profile have a unified and more flexible coloring interface

  - This also controls colorbar appearance

- all plots changes:

  - Scaling text size on a plot using sns.context (doesn't always look nice)
  - undercase nucleotides in sequences are preserved
  - figure size in inches is more reasonable for exporting images and svgs
  - figure size scaling is standardized and correctly calculated for all plots
  - nt_ticks parameter defines major and minor tick marks

    - always includes the first nucleotide
    - skips over indels in the sequence

- secondary structure diagrams changes:

  - position labels look much nicer
  - axis margins are standardized to 2 data units for all size RNAs

- linear regression plots changes:

  - removed KDE plots
  - simplified and improved readability
  - scale options (linear or log) and regression options (Pearson or Spearman)

- Added plot_ntdist, which plots reactivity distributions by nucleotide.
- The following analyses have been refactored:

  - DeltaSHAPE, fragmapper, lowSS
  - (not stable) AUROC, LogDiff

## 0.2.0 (September 2023)

NOTES:

- Got rid of `sample.plot_function()` because it is redundant: use `rnav.plot_function([sample])` instead
- Position labelling on secondary structure is prettier
- New features for linear regression plots:

  - pearson or spear correlations
  - any column of data
  - log or linear regression

- Fragmapper analysis

## 0.1.0 (April 2023)

NOTES:

- Beginning of version history
- removed py3dmol version from environment file (uses most recent)

New plots:

- ROC plots
- DeltaSHAPE
- Windowed AUROC
- Alignment
- Profiles

New data classes:

- AllPossible: creates Interactions data given a sequence. One interaction for
  every possible nucleotide pairing.

Features:

- Many small bug fixes and aesthetic changes
- PDB data objects:

  - Added support for .cif files
  - improved parsing and cross-indexing, offset argument removed

- Improved data fitting flexibility

  - Added fit_to() method for secondary structures, profiles, and annotations
    objects
  - Added seq_source for arc and circle plots
  - alignment maps for a data object can be predefined

- Added features to retrieve/set orientation of 3D molecule plots
- Secondary structure data and plotting:

  - Added xy-coordinate normalization:

    - median base-pair distance = 1, center of structure = (0, 0)

  - Changed SS interface to allow multiple different structures in 1 figure

- data objects can be passed to Sample() arguments

  - this allows rnav.Sample objects to share a data object
  - cuts down on computation time and memory usage
  - using inherit argument, all data objects from a sample are inherited

- Add set_figure_size to Plot class

  - sets figure size so that axis unit to inches ratio is consistent
