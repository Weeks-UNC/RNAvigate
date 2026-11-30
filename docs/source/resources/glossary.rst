Glossary
========

.. glossary::

   Sample
      a python object created with `rnavigate.Sample`

   Data keyword
      a string that points to data within a sample

   Data object
      an rnavigate object representation of data

   contact distance
      the shortest path distance between 2 nucleotides in the secondary structure graph

   sequence
      This refers to an RNA sequence. As an argument, the value can be a sequence
      string (e.g.: ``"AUGCGUCGGUGUCUACUGA"``), a path to a fasta file containing only
      1 sequence (e.g.: ``"./data/my_sequence.fasta"``) any rnavigate data object, or a
      pandas.DataFrame which contains a "Sequence" column with the nucleotide identity
      sorted by position

   interactions
   interactions2
      An rnavigate.data.Interactions object

   structure
   structure2
      An rnavigate.data.SecondaryStructure object

   profile
      An rnavigate.data.Profile object

   index
   indices
   idx
      python array indices (0-indexed)

   position
   positions
   pos
      nucleotide positions (1-indexed, inclusive)

   track
      A band that follows a plot's nucleotide axis and displays one data source.
      *Avoid:* bar (for the band itself), lane.

   linear track
   circular track
      A track that runs along a straight nucleotide axis (e.g. arc and profile plots),
      or one that runs around a circular nucleotide axis as a ring (e.g. circle plots).
      A track takes the shape of its plot's nucleotide axis, so the qualifier is only
      needed for clarity.

   track stack
      The ordered set of tracks drawn along a plot's nucleotide axis.
      *Avoid:* track area, track panel ("panel" means the top or bottom region of an
      arc plot).

   track height unit
      The unit of a track's height: a fixed 1/16 inch in every plot, whatever the
      figure size. *Avoid:* track unit, track height.

   profile track
      A track that shows per-nucleotide profile values as colored cells, one cell per
      nucleotide. *Avoid:* strip, heatmap track, 1-D heatmap, reactivity track.

   sequence track
   domain track
   annotation track
      Tracks that show the nucleotide sequence, named domains (spans), or annotations
      (sites, spans, groups, primers). *Avoid:* "seqbar" as a term (it remains an
      argument name).

   track dictionary
      A dictionary that describes one track: its track type (profile, sequence,
      domains, annotations, or gap) with the data to show, and optionally its height,
      label, and font. A plot's list of tracks is a list of track dictionaries.
      *Avoid:* track entry, track spec, track kind.

   gap track
      A track that shows no data; it only adds height to a track stack, to separate
      other tracks. Unrelated to a circle plot's gap, the opening between the 5' and
      3' ends. *Avoid:* spacer, padding, blank track.

   shared track
   per-sample track
      A track whose data comes from one sample and is drawn once for every sample in a
      plot, or one drawn separately from each sample's own data.
      *Avoid:* common track, global track.

   track group
      Consecutive tracks in a track stack under one bracketed label: one track
      dictionary across samples, or one sample's tracks.
      *Avoid:* track block, track set.
