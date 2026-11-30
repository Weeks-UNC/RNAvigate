# TODO: RNAvigate

> Development backlog for turning RNAvigate into a well-structured, tested, and
> published conda/pip package. Items are roughly ordered within each section by
> priority. Check off items here AND update `ARCHITECTURE.md` when structural
> changes are made.

---

## Bugs

- [ ] QC plots and log file parsing broken with ShapeMapper v2.2.0 (issue #33)
  <!-- The read_log() method in SHAPEMaP (data/profile.py) parses the v2
       histogram format. The ShapeMapper 2.2 log format appears to have changed,
       causing PlotQC to fail. Needs a real v2.2 log file to inspect and update the
       parser. Works correctly with earlier ShapeMapper versions. -->
- [ ] `rnavigate.examples.quinaxoline` fails when loaded first
  <!-- examples/__init__.py checks `name in ["linezolid", "quinoxoline", "methyl"]`
       (misspelled) before building the shared LSU sample, so `quinaxoline` inherits
       from `None` unless `linezolid` or `methyl` was loaded earlier. Fix the spelling
       in that list. -->
- [ ] `plot_arcs_compare(region=...)` draws the whole alignment and clips the arcs
  <!-- Seen on 1f0e81c and later with rnasep_1/rnasep_2, region=[1, 120]: the x-axis
       still runs to 265 and long arcs are cut off at the top and bottom. Likely
       cause: plot_sequence_alignment (plots/functions/functions.py) sets nucleotide
       ticks over the full alignment, and set_xticks widens the x-limits to include
       them, while AP sizes the y-limits for the region only. -->

- [ ] `data_loading.get_sequence(sequence)` raises without a sample
  <!-- Its docstring says `sample` is optional, but it calls `sample.get_data(...)`
       before anything else and catches only ValueError, so sample=None raises
       AttributeError even for a literal sequence string or a Sequence object.
       Found while implementing projected sequence tracks. -->

---

## Infrastructure & Packaging

- [ ] Test and improve pytest code coverage.
- [ ] Automate release pipeline
  - version bumping (bump2version or hatch version)
- [ ] Write `CODE_OF_CONDUCT.md`
- [ ] Make `pytest`/`sphinx` pre-commit hooks portable outside the devcontainer
  <!-- .pre-commit-config.yaml hardcodes entry: /opt/venv/bin/pytest and
       /opt/venv/bin/sphinx-build, which only exist inside the Dev Container. -->
- [ ] Check current dependencies for vulnerabilities

---

## Refactoring
<!-- improve long-term maintainability. -->

- [ ] Fix circular imports between `plots/__init__.py` and subclasses
- [ ] Fix circular import between `data/data.py` ↔ `data/alignments.py`
- [ ] Split `plotting_functions.py` (1,624 lines) into per-plot modules
  <!-- Each plot_*() function is largely independent. Moving them into
       plots/functions/ or a plots/api/ submodule would make the file
       navigable and allow lazy imports. -->
- [ ] Standardize the `analysis/` module pattern
  <!-- Currently mixes: Sample subclasses (DeltaSHAPE, LogCompare, LowSS,
       Fragmapper, FragmapperReplicates), Profile subclasses (FragMaP,
       DeltaSHAPEProfile, LogProfile), and standalones (WindowedAUROC,
       SequenceChecker). The inconsistency makes the module hard to navigate.
       Recommendation: all analysis entry points should be Sample subclasses;
       data products (FragMaP, etc.) should live in data/. -->
- [ ] Refactor `WindowedAUROC` as a `Sample` subclass
  <!-- There is a TODO comment in analysis/auroc.py noting this. It would make
       AUROC results directly plottable like DeltaSHAPE and LowSS. -->
- [ ] Replace flat `data_keyword_defaults` dict with a registration system
  <!-- Currently adding a new data type requires editing data_loading.py.
       A decorator or register() function would allow data types to self-register
       and would support user-defined or plugin data types. -->
- [ ] Refactor analyses (ongoing)
  - [ ] AUROC
  - [ ] log-diff
- [ ] Add deprecation warnings to `LinReg.region` and `ROC.plot_data(nts=...)` pointing users
      at `Profile.filter()`, ahead of eventually consolidating those two ad hoc, plot-local
      filters onto the new generic mechanism.

---

## New Features

### Data & I/O

- [x] Tracks (1-D heatmaps) that show continuous data along the x-axis.
- [ ] MSA (Multiple Sequence Alignment) tracks
- [ ] Annotations: support input/output file formats (issue #36)
  <!-- Priority format: GenBank (exported from SnapGene), parseable with
       biopython Bio.GenBank. Map primer_bind features → primer annotations,
       misc_feature → spans. Columns needed: start, end, color, label, track,
       track height, type. Make annotations more flexible generally. -->
- [ ] mRNA annotation using width, showing splice sites
- [ ] Region support with sequence alignments
- [ ] Profiles for interaction data
  - pairing probability → per-nucleotide probability or Shannon entropy
  - RING-MaP → RING density per nucleotide
  - store as attribute; retrieve at point of use
  - e.g. `interactions.profile` returns profile
- [ ] Custom error bars in profile plots (issue #38)
  <!-- Already supported in skyline plots. Profile plots need the same capability.
       Users want per-nucleotide error bars on bar/profile chart types. -->
- [ ] Codon usage bias for ORF annotations
- [ ] Add printable human-readable identifier for all data objects
  - proposed format: `sample + name + datatype + filepath`
- [ ] Implement SecondaryStructure.get_structure_elements()

### Analysis

- [ ] Calling significant sites with log-corrected profile min-diff comparison
- [ ] Structure compatibility analysis

### Visualization

- [ ] Consistent alpha values for colormaps and colorbars
  <!-- The alpha set on the ScalarMappable in colors.py is not reliably propagated
       to the colorbar artist. Needs investigation in plots/plots.py plot_colorbars(). -->
- [ ] Sequence Analyzer for individual `plot_*` functions
  <!-- Originally listed in triage: a per-plot diagnostic showing which data
       keywords and sequences are present/compatible before plotting. -->
- [ ] `plot_linreg` with per-nucleotide filtering (issue #42)
  <!-- Users want linear regression between two samples filtered to specific
       nucleotide types (e.g. all A nucleotides). Currently requires manually
       setting other nucleotides to NaN. The ROC plot's nucleotide-split logic
       may be a useful reference for implementing the filter. -->
- [ ] Allow a custom color palette to be passed through skyline plots (and any
      other plot that draws multiple labeled lines per axis, e.g. ROC curves,
      QC plots), instead of relying on matplotlib's default color cycle.
  <!-- plot_profile_skyline() (plots/functions/functions.py) calls ax.plot()
       once per column with no color= argument, so colors come from
       rcParams["axes.prop_cycle"]. Same pattern in ROC.plot_data() (plots/roc.py)
       and PlotQC (plots/qc.py). -->

### Interface & Usability

- [ ] Feature to turn off automatic sequence alignments (keep sub-sequences as-is)
- [ ] Validate alignments passed to `get_aligned_data()` with informative errors
- [ ] Simplify `get_aligned_data()` and `AlignmentChain()` interfaces
  <!-- The current API requires understanding the internals of the alignment chain.
       A higher-level convenience method on Sequence or Sample would help. -->

---

## Breaking Changes (next major version)

> Changes deliberately deferred to a major version bump because they break existing
> user code. Each needs a changelog entry and docs/notebook updates when it lands.

- [ ] Remove `seqbar=`, `domains=`, and `annotations=` from `plot_arcs`,
  `plot_profile`, and `plot_skyline` in favor of `tracks=`
  <!-- They are supported shorthand for default tracks, drawn below the track
       dictionaries. Before removal: decide whether a minor release emits
       DeprecationWarning first; give annotation_mode="bar" a new home (track
       dictionaries are always tracks); decide whether removing annotations= here but
       keeping it on plot_ss and plot_linreg (where it highlights nucleotides) is
       acceptable, and whether plot_circle's annotations= (also track shorthand) goes
       with them. -->

## Documentation

- [ ] Numpy-style docstrings across all public classes and functions
  <!-- Coverage is good in data/ but sparse in plots/ and analysis/. -->
- [ ] Reconcile remaining Sphinx build warnings/errors (~200)
  <!-- Remaining buckets: (1) ~160 docstring formatting errors; (2) ~40 "duplicate
       object description" warnings from autodoc from classes/functions that are
       exported twice; (3) some headings within a page are not unique. -->
- [ ] Live example notebook with small bundled dataset for new-user onboarding (issue #40)
  <!-- New users struggle to distinguish placeholder names from real API calls.
       A minimal executable notebook with real data would lower the entry barrier. -->
- [x] Guide: resizing plots (domains, seqbar, etc.) (issue #40)
  <!-- Covered by the tracks guide (docs/source/guides/tracks.ipynb): tracks are a fixed
       1/16 in per height unit, and `font` resizes track text. -->
- [ ] Guide: exporting and saving plots; mention drag-to-PowerPoint shortcut (issue #40)
- [ ] Guide: extracting sequence/dotbracket for a sub-region (issue #40)
  <!-- Already works: sample.get_data("ss").sequence[100:150] and
       .get_dotbracket()[100:150]. Just needs a docs section so users find it. -->
- [ ] Guides for custom use cases:
  - [ ] Loading custom annotations
  - [ ] Sequence alignments (manual and automatic), including multi-sample MSA plots (issue #40)
    <!-- Plotting multiple arc plots on a shared "base_sequence" generated from MSA. -->
  - [ ] Plot manipulation with matplotlib
  - [ ] Data manipulation with pandas
- [ ] Improve the glossary (`docs/source/resources/glossary.rst`)
  <!-- Older entries are thin and inconsistent with the newer track terms: mixed
       capitalization, one-line definitions, argument names listed as terms
       (interactions2, structure2), and no *Avoid:* guidance. Missing common terms,
       e.g. alignment, region, panel, metric, colormap. -->
- [ ] Keep `ARCHITECTURE.md` current
  <!-- Update this file whenever: a module's responsibilities change, a class is
       added/moved/removed, a new dependency is introduced, or a design pattern
       changes. Treat it as the design contract between contributors. -->
- [ ] Fragmapper and Transcriptome notebooks need fixing.
