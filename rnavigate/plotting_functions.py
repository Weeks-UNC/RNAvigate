"""Contains all rnavigate convenience plotting functions"""

from rnavigate import data, plots
from rnavigate.data_loading import get_sequence
from rnavigate.plots.track_stack import TRACK_HEIGHT_UNIT_IN
from rnavigate.helper_functions import (
    PlottingArgumentParser,
    _parse_plot_kwargs,
    fit_data,
)

__all__ = [
    "plot_options",
    "plot_qc",
    "plot_shapemapper",
    "plot_skyline",
    "plot_profile",
    "plot_tracks",
    "plot_alignment",
    "plot_arcs",
    "plot_arcs_compare",
    "plot_ss",
    "plot_mol",
    "plot_heatmap",
    "plot_circle",
    "plot_linreg",
    "plot_roc",
    "plot_disthist",
    "plot_ntdist",
]


def plot_options(samples):
    """Prints a list of plotting functions compatible with a sample or list of samples.

    Some plotting functions require specific data classes to be loaded into the
    sample. For plotting multiple samples, data keywords that are not shared, or are
    shared, but are not of the same data class, are considered invalid.

    Parameters
    ----------
    samples : rnavigate.Sample or list of rnavigate.Sample
        samples to check for compatible plotting functions
    """
    if not isinstance(samples, list):
        samples = [samples]
    if len(samples) == 0:
        raise ValueError("No samples provided.")
    # get all data keywords for each sample
    # remove " (default)" from data keyword strings
    # find data keywords that are shared by all samples
    data_keywords = samples[0].print_data_keywords(return_dict=True)
    for key in data_keywords:
        for i, keyword in enumerate(data_keywords[key]):
            keyword = keyword.split(" ")[0]
            data_keywords[key][i] = keyword
    for sample in samples[1:]:
        these_data_keywords = sample.print_data_keywords(return_dict=True)
        for key in data_keywords:
            data_keywords[key] = list(
                set(data_keywords[key]) & set(these_data_keywords[key])
            )
    # SHAPEMaP profiles and those with log data (read length and muts/mol)
    shapemap = []
    shapemap_with_log = []
    for keyword in data_keywords["profiles"]:
        if all(isinstance(s.get_data(keyword), data.SHAPEMaP) for s in samples):
            shapemap.append(keyword)
        if all(s.get_data(keyword).read_lengths is None for s in samples):
            shapemap_with_log.append(keyword)
    # SecondaryStructures which contain drawing coordinates
    ss_with_coords = []
    for keyword in data_keywords["structures"]:
        if all("X_coordinate" in s.get_data(keyword).data.columns for s in samples):
            ss_with_coords.append(keyword)
    # any sequence data
    sequences = []
    for key in data_keywords:
        for keyword in data_keywords[key]:
            if all(isinstance(s.get_data(keyword), data.Sequence) for s in samples):
                sequences.append(keyword)

    print(
        """
All data keywords are optional inputs for each RNAvigate sample. However,
each plotting function has specific data requirements. This list contains
all plotting functions for which requirements are met by these samples,
and the specific data keywords that satisfy each requirement.

Further below, a list of compatible optional data keywords is provided.
These are likely to be useful for plotting, but are not required.


Compatible plotting functions and keywords for these samples:"""
    )

    if len(shapemap_with_log) > 0 and len(samples) == 1:
        print(
            f"""
    plot_qc
        compatible profiles (SHAPE-MaP with log data): {shapemap_with_log}"""
        )
    else:
        print(
            """
    plot_qc
    NOT COMPATIBLE
        accepts only 1 sample which must conatin a SHAPE-MaP profile
        with associated log data."""
        )
    if len(shapemap) > 0 and len(samples) == 1:
        print(
            f"""
    plot_shapemapper
        compatible profiles (SHAPE-MaP): {shapemap}"""
        )
    else:
        print(
            """
    plot_shapemapper
    NOT COMPATIBLE
        accepts only 1 sample which must conatin a SHAPE-MaP profile."""
        )
    if len(data_keywords["profiles"]) > 0:
        print(
            f"""
    plot_skyline
    plot_profile
    plot_ntdist
        compatible profiles: {data_keywords["profiles"]}"""
        )
        if len(samples) > 1:
            print(
                """
    plot_linreg
        compatible profiles: {data_keywords["profiles"]}"""
            )
        else:
            print(
                """
    plot_linreg
    NOT COMPATIBLE
        accepts only 2 or more samples which must contain profiles."""
            )
    else:
        print(
            """
    plot_skyline
    plot_profile
    plot_ntdist
    plot_linreg
    NOT COMPATIBLE
        requires sample(s) which contain profiles."""
        )
    if len(sequences) > 0:
        print(
            f"""
    plot_arcs
    plot_circle
        sequences: {sequences}"""
        )
        if len(samples) == 2:
            print(
                f"""
    plot_alignment
    plot_arcs_compare
        sequences: {sequences}"""
            )
        else:
            print(
                """
    plot_alignment
    plot_arcs_compare
    NOT COMPATIBLE
        accepts only 2 samples which must contain sequences."""
            )
    else:
        print(
            """
    plot_arcs
    plot_circle
    plot_alignment
    plot_arcs_compare
    NOT COMPATIBLE
        requires sample(s) which contain sequences."""
        )
    if len(ss_with_coords) > 0:
        print(
            f"""
    plot_ss
        structures: {ss_with_coords}"""
        )
    else:
        print(
            """
    plot_ss
    NOT COMPATIBLE
        requires sample(s) which contain structures with coordinates."""
        )
    if len(data_keywords["pdbs"]) > 0:
        print(
            f"""
    plot_mol
        tertiary structures: {data_keywords["pdbs"]}"""
        )
    else:
        print(
            """
    plot_mol
    NOT COMPATIBLE
        requires sample(s) which contain tertiary structures."""
        )
    if len(data_keywords["interactions"]) > 0:
        print(
            f"""
    plot_heatmap
        interactions: {data_keywords["interactions"]}"""
        )
    else:
        print(
            """
    plot_heatmap
    NOT COMPATIBLE
        requires sample(s) which contain interactions."""
        )
    if len(data_keywords["profiles"]) > 0 and len(data_keywords["structures"]) > 0:
        print(
            f"""
    plot_roc
        profiles: {data_keywords["profiles"]}
        structures: {data_keywords["structures"]}"""
        )
    else:
        print(
            """
    plot_roc
    NOT COMPATIBLE
        requires sample(s) which contain profiles and structures."""
        )
    # requires interactions and secondary or tertiary structure data
    if len(data_keywords["interactions"]) > 0 and (
        len(data_keywords["structures"]) > 0 or len(data_keywords["pdbs"]) > 0
    ):
        print(
            f"""
    plot_disthist
        interactions: {data_keywords["interactions"]}
        structures: {data_keywords["structures"]}
        tertiary structures: {data_keywords["pdbs"]}"""
        )
    else:
        print(
            """
    plot_disthist
    NOT COMPATIBLE
        requires sample(s) which contain interactions and structures."""
        )

    print("\n\nCompatible optional data for plotting functions\n")
    for key in data_keywords:
        print(f"    {key}: {data_keywords[key]}")


def plot_qc(
    # required
    samples,
    profile,
    # optional display
    labels=None,
):
    """Creates a multipanel quality control plot displaying mutations per
    molecule, read length distribution, and mutation rate distributions for
    modified and unmodified samples.

    Parameters
    ----------
    samples : list of rnavigate.Sample
        samples to retrieve data from
    profile : data keyword string or data object
        ShapeMaP or similar data for plotting reactivity distributions
        Must contain data from ShapeMapper log file
    labels : list of str, defaults to sample.sample for each sample in `samples`
        labels to be used on legends, must be same length as samples list

    Returns
    -------
    rnavigate.plots.QC
        the quality control plot object
    """
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        profile=profile,
    )
    plot = plots.QC(num_samples=len(samples))
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(**data_dict)
    plot.set_figure_size()
    return plot


def plot_shapemapper(
    # required
    sample,
    profile,
    # optional display
    label=None,
    panels=None,
):
    """Makes a standard ShapeMapper2 profile plot with 3 panels: Normalized
    Reactivities, mutation rates, and read depths.

    Parameters
    ----------
    sample : rnavigate Sample
        The sample from which data profile and label will be retreived
    profile : data keyword string or data object
        ShapeMaP or similar data for plotting profiles
    label : str, defaults to sample.sample
        A label to use as the title of the figure
    panels : list of str, defaults to ["profile", "rates", "depth"]
        Which panels to include: options are "profile", "rates", and "depth"

    Returns
    -------
    rnavigate.plots.SM
        the ShapeMapper2 plot object
    """
    if panels is None:
        panels = ["profile", "rates", "depth"]
    if label is None:
        label = sample.sample
    profile = sample.get_data(profile)
    plot = plots.SM(profile.length, panels=panels)
    plot.plot_data(profile=profile, label=label)
    plot.set_figure_size()
    return plot


def plot_skyline(
    # required
    samples,
    profile,
    # optional data inputs
    sequence=None,
    annotations=None,
    domains=None,
    tracks=None,
    # optional data display
    labels=None,
    group_by="track",
    nt_ticks=(20, 5),
    columns=None,
    errors=None,
    annotations_mode="track",
    seqbar=True,
    region="all",
    # optional plot display
    colorbars=True,
    plot_kwargs=None,
):
    """Plots multiple per-nucleotide datasets on a single axis.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    profile : data keyword string or data object
        Profile from which values will be plotted
    sequence : data keyword str, data obj, or sequence str, defaults to `profile`
        All data are mapped to this sequence before plotting
        If a data keyword, data from the first sample will be used
    annotations : list of data keyword strings or data objects, defaults to []
        Annotations used to highlight regions or sites of interest
    domains : data keyword string or data object, defaults to None
        domains to label along x-axis
    tracks : list of track dictionaries, defaults to None
        Tracks drawn directly below the lines, top to bottom in list order, above
        the tracks from `annotations`, `domains`, and `seqbar`, as in
        `plot_tracks`: each dictionary draws one track per sample (one track if
        "shared"), grouped by `group_by`. The nucleotide axis is drawn below the
        whole stack. Each dictionary has exactly one type key:
            {"profile": profile}
                one colored cell per nucleotide, in the profile's own colors,
                blank where the profile has no value; adds the profile's
                colorbar. `profile` is anything `profile` accepts, including a
                profile dictionary with filter options nested inside
            {"domains": domains}
                all domains in one track, as `domains`
            {"annotations": annotation or list of annotations}
                a list is overlaid in one track, later on top
            {"sequence": True}
                the plotting sequence
            {"sequence": sequence}
                a related sequence projected onto the plotting sequence through
                their alignment; unaligned positions are blank
            {"gap": n}
                n track height units of empty space; takes no other keys
        Optional keys (not on gaps):
            "height" : positive number, in track height units (1/16 in).
                Defaults: sequence 2, annotations 2, domains 3, profile 3
            "label" : str. Defaults: the profile's colorbar title (else its
                metric), "domains", the annotation names joined by ", ", or
                "sequence". False, None, or "" hides the label; with
                ``group_by="track"`` that blanks the group label and keeps the
                bracket and sample labels. ``plot_kwargs={"track_labels": False}``
                hides every label and bracket
            "shared" : bool, defaults to False. If True, the track is resolved
                once from the first sample and drawn once; otherwise each sample
                gets a track of its own data
            "font" : dict of matplotlib font properties ("family", "size",
                "weight", "style", "variant", "stretch") for the domain names or
                sequence letters; sequence and domain tracks only
        The `annotations`, `domains`, and `seqbar` tracks are drawn once, from
        the first sample.
    labels : list of str, defaults to sample.sample for each sample
        list containing Labels to be used in plot legends and as the sample
        labels of the tracks
    group_by : "track" or "sample", defaults to "track"
        "track" puts each track dictionary's samples together, under a bracket
        with the track's label and labelled by sample.
        "sample" puts each sample's tracks together, under a bracket with the
        sample's label and labelled by track. Shared tracks listed before the
        first per-sample track go above every sample, the rest below.
        A group of one track has no bracket and is labelled
        "<group label>: <inner label>"; a shared track keeps its plain label.
    nt_ticks : tuple of two integers, defaults to (20, 5)
        first integer is the gap between major tick marks
        second integer is the gap between minor tick marks
    columns : string or list of strings, defaults to profile.metric
        columns names of values from profile to plot
    errors : string or list of strings, defaults to None (no error bars)
        column names of error values for plotting error bars
    annotations_mode : "track" or "bars", defaults to "track"
        "track" will highlight annotations along the x-axis
        "bars" will use a vertical transparent bar over the plot
    seqbar : bool, defaults to ``True``
        whether to display the sequence along the x-axis
    region : list of 2 integers, defaults to [1, length of sequence]
        start and end positions to plot. 1-indexed, inclusive.
    colorbars : bool, defaults to True
        Whether to plot color scales for per-nucleotide data
    plot_kwargs : dictionary, defaults to {}
        Keyword-arguments passed to rnavigate.plots.Skyline (e.g. "track_labels")
        and matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.Skyline
        the skyline plot object

    Raises
    ------
    ValueError
        If `group_by` is not "track" or "sample".
    """
    profile_sequence = profile["profile"] if isinstance(profile, dict) else profile
    sequence = get_sequence(sequence, samples[0], profile_sequence)
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        alignment=sequence.null_alignment,
        profile=profile,
        annotations=annotations,
        domains=domains,
        tracks=tracks,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.Skyline")
    plot = plots.Skyline(
        num_samples=len(samples),
        nt_length=sequence.length,
        region=region,
        **plot_kwargs,
    )
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(
            profile=data_dict["profile"],
            label=data_dict["label"],
            columns=columns,
            errors=errors,
            nt_ticks=nt_ticks,
        )
    # the shorthand tracks are drawn once, from the first sample
    first = parsed_args.data_dicts[0]
    plot.plot_tracks(
        sample_tracks=[data_dict["tracks"] for data_dict in parsed_args.data_dicts],
        labels=parsed_args.labels,
        sequence=first["profile"].sequence,
        domains=first["domains"],
        annotations=first["annotations"],
        seqbar=seqbar,
        group_by=group_by,
        annotations_mode=annotations_mode,
    )
    plot.set_figure_size()
    if colorbars:
        plot.plot_colorbars()
    return plot


def plot_profile(
    # required
    samples,
    profile,
    # optional data inputs
    sequence=None,
    annotations=None,
    domains=None,
    tracks=None,
    # optional data display
    labels=None,
    nt_ticks=(20, 5),
    column=None,
    plot_error=True,
    annotations_mode="track",
    seqbar=True,
    region="all",
    # optional plot display
    colorbars=True,
    plot_kwargs=None,
):
    """Aligns reactivity profiles by sequence and plots them on seperate axes.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    profile : data keyword string or data object
        Profile from which values will be plotted
    sequence : data keyword str, data obj, or sequence str, defaults to `profile`
        All data are mapped to this sequence before plotting
        If a data keyword, data from the first sample will be used
    annotations : list of data keyword strings or data objects, defaults to []
        Annotations used to highlight regions or sites of interest
    domains : data keyword string or data object, defaults to None
        domains to label along x-axis
    tracks : list of track dictionaries, defaults to None
        Tracks drawn directly below the bars, top to bottom in list order, above
        the tracks from `annotations`, `domains`, and `seqbar`. The nucleotide axis
        is drawn below the whole stack. Each dictionary draws exactly one track and
        has exactly one type key:
            {"profile": profile}
                one colored cell per nucleotide, in the profile's own colors,
                blank where the profile has no value; adds the profile's
                colorbar (once, if it is the profile drawn as bars). `profile` is
                anything `profile` accepts, including a profile dictionary with
                filter options nested inside, e.g.
                {"profile": {"profile": "shapemap", "exclude_nts": [1, 2]}}
            {"domains": domains}
                all domains in one track, as `domains`
            {"annotations": annotation or list of annotations}
                a list is overlaid in one track, later on top. Compare
                ``annotations=[a, b]``, which draws two tracks, with
                ``tracks=[{"annotations": [a, b]}]``, which draws one
            {"sequence": True}
                the plotting sequence
            {"sequence": sequence}
                a related sequence projected onto the plotting sequence through
                their alignment: each aligned position shows the source's
                nucleotide in its own color, so mismatches are visible, and
                unaligned positions are blank. `sequence` is anything `sequence`
                accepts: a data keyword, a sequence string, or a data object
            {"gap": n}
                n track height units of empty space; takes no other keys
        Optional keys (not on gaps):
            "height" : positive number, in track height units (1/16 in).
                Defaults: sequence 2, annotations 2, domains 3, profile 3
            "label" : str. Defaults: the profile's colorbar title (else its
                metric), "domains", the annotation names joined by ", ", or
                "sequence" (the data keyword for a projected sequence given
                as one). False, None, or "" hides the label and its tick.
                ``plot_kwargs={"track_labels": False}`` hides every label
            "shared" : bool, defaults to False. If True, the track is resolved
                once from the first sample and drawn the same on every axes;
                otherwise each sample's axes shows that sample's data
            "font" : dict of matplotlib font properties ("family", "size",
                "weight", "style", "variant", "stretch") for the domain names or
                sequence letters; sequence and domain tracks only. Has no effect
                when sequences are drawn as bars
        The shorthand tracks are always drawn too: ``{"sequence": True}`` with the
        default ``seqbar=True`` draws two sequence tracks.
    labels : list of strings, defaults to sample.sample for each sample
        list containing Labels to be used in plot legends
    nt_ticks : tuple of two integers, defaults to (20, 5)
        first integer is the gap between major tick marks
        second integer is the gap between minor tick marks
    column : string, defaults to profile.metric
        column name of values from profile to plot as bars
        Does not apply to profile tracks.
    plot_error : bool, defaults to True
        Whether to plot error bars, values are determined by profile.metric
        Does not apply to profile tracks.
    annotations_mode : "track" or "bar", defaults to "track"
        "track" will highlight annotations along the x-axis
        "bar" will use a vertical transparent bar over the plot
    seqbar : bool, defaults to ``True``
        whether to display the sequence along the x-axis
    region : list of 2 integers, defaults to [1, length of sequence]
        start and end positions to plot. 1-indexed, inclusive.
    colorbars : bool, defaults to True
        Whether to plot color scales for per-nucleotide data
    plot_kwargs : dictionary, defaults to {}
        Keyword-arguments passed to rnavigate.plots.Profile (e.g. "track_labels")
        and matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.Profile
        the Profile plot object
    """
    profile_sequence = profile["profile"] if isinstance(profile, dict) else profile
    sequence = get_sequence(sequence, samples[0], profile_sequence)
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        alignment=sequence.null_alignment,
        annotations=annotations,
        domains=domains,
        tracks=tracks,
        profile=profile,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.Profile")
    plot = plots.Profile(
        num_samples=len(samples),
        nt_length=sequence.length,
        region=region,
        **plot_kwargs,
    )
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(
            **data_dict,
            column=column,
            plot_error=plot_error,
            seqbar=seqbar,
            annotations_mode=annotations_mode,
            nt_ticks=nt_ticks,
        )
    plot.set_figure_size()
    if colorbars:
        plot.plot_colorbars()
    return plot


def plot_tracks(
    # required
    samples,
    tracks,
    # optional data inputs
    sequence=None,
    annotations=None,
    domains=None,
    # optional data display
    labels=None,
    group_by="track",
    seqbar=True,
    nt_ticks=(20, 5),
    region="all",
    # optional plot display
    colorbars=True,
    plot_kwargs=None,
):
    """Plots every sample's tracks on one axes, with no arcs or bars.

    Each track dictionary is drawn for every sample (once, if it is shared), along
    one nucleotide axis drawn below the whole stack. Tracks are grouped by track or
    by sample, each group under a bracket with a group label.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    tracks : list of track dictionaries
        Tracks drawn top to bottom in list order, above the tracks from
        `annotations`, `domains`, and `seqbar`. Required: an empty list raises.
        Each dictionary draws one track per sample (one track if "shared") and has
        exactly one type key:
            {"profile": profile}
                one colored cell per nucleotide, in the profile's own colors,
                blank where the profile has no value; adds the profile's colorbar.
                `profile` is a data keyword, a data object, or a profile
                dictionary with filter options nested inside, e.g.
                {"profile": {"profile": "shapemap", "exclude_nts": [1, 2]}}
            {"domains": domains}
                all domains in one track, as `domains`
            {"annotations": annotation or list of annotations}
                a list is overlaid in one track, later on top
            {"sequence": True}
                the plotting sequence
            {"sequence": sequence}
                a related sequence projected onto the plotting sequence through
                their alignment: each aligned position shows the source's
                nucleotide in its own color, and unaligned positions are blank.
                `sequence` is a data keyword, a sequence string, or a data object
            {"gap": n}
                n track height units of empty space; takes no other keys. Drawn
                once with ``group_by="track"``, once per sample with
                ``group_by="sample"``
        Optional keys (not on gaps):
            "height" : positive number, in track height units (1/16 in).
                Defaults: sequence 2, annotations 2, domains 3, profile 3
            "label" : str. Defaults: the profile's colorbar title (else its
                metric), "domains", the annotation names joined by ", ", or
                "sequence" (the data keyword for a projected sequence given as
                one). False, None, or "" hides the label; with
                ``group_by="track"`` that blanks the group label and keeps the
                bracket and sample labels. ``plot_kwargs={"track_labels": False}``
                hides every label and bracket
            "shared" : bool, defaults to False. If True, the track is resolved
                once from the first sample and drawn once; otherwise each sample
                gets a track of its own data
            "font" : dict of matplotlib font properties ("family", "size",
                "weight", "style", "variant", "stretch") for the domain names or
                sequence letters; sequence and domain tracks only
    sequence : data keyword str, data obj, or sequence str, optional
        All data are mapped to this sequence before plotting. If a data keyword,
        data from the first sample is used. Defaults to the first profile track's
        profile from the first sample.
    annotations : list of data keyword strings or data objects, defaults to []
        Annotations drawn as one track each, from the first sample, below every
        track dictionary
    domains : data keyword string or data object, defaults to None
        Domains drawn as one track, from the first sample, below the annotations
    labels : list of strings, defaults to sample.sample for each sample
        Sample labels
    group_by : "track" or "sample", defaults to "track"
        "track" puts each track dictionary's samples together, under a bracket
        with the track's label and labelled by sample.
        "sample" puts each sample's tracks together, under a bracket with the
        sample's label and labelled by track. Shared tracks listed before the
        first per-sample track go above every sample, the rest below.
        A group of one track has no bracket and is labelled
        "<group label>: <inner label>"; a shared track keeps its plain label.
    seqbar : bool, defaults to ``True``
        whether to draw the plotting sequence as the bottom track
    nt_ticks : tuple of two integers, defaults to (20, 5)
        first integer is the gap between major tick marks
        second integer is the gap between minor tick marks
    region : list of 2 integers, defaults to [1, length of sequence]
        start and end positions to plot. 1-indexed, inclusive.
    colorbars : bool, defaults to True
        Whether to plot color scales for the tracks, one per distinct colormap
    plot_kwargs : dictionary, defaults to {}
        Keyword-arguments passed to rnavigate.plots.Tracks (e.g. "track_labels")
        and matplotlib.pyplot.subplots. "rows" and "cols" are not allowed.

    Returns
    -------
    rnavigate.plots.Tracks
        the Tracks plot object

    Raises
    ------
    ValueError
        If `tracks` is empty or not a list, if there is no `sequence` and no
        profile track, if `group_by` is not "track" or "sample", or if
        `plot_kwargs` contains "rows" or "cols".
    """
    if not isinstance(tracks, list) or not tracks:
        raise ValueError(
            "plot_tracks needs a non-empty list of track dictionaries, e.g. "
            f'tracks=[{{"profile": "shapemap"}}], got {tracks!r}.'
        )
    profiles = [
        track["profile"]
        for track in tracks
        if isinstance(track, dict) and "profile" in track
    ]
    if sequence is None and not profiles:
        raise ValueError(
            "plot_tracks needs a plotting sequence: pass sequence=, or include a "
            '{"profile": ...} track dictionary.'
        )
    if profiles:
        default = profiles[0]
        default = default["profile"] if isinstance(default, dict) else default
    else:
        default = None
    sequence = get_sequence(sequence, samples[0], default)
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        alignment=sequence.null_alignment,
        tracks=tracks,
    )
    # the shorthand tracks are shared: resolved from the first sample only
    (shorthand,) = PlottingArgumentParser(
        samples=parsed_args.samples[:1],
        labels=parsed_args.labels[:1],
        alignment=sequence.null_alignment,
        annotations=annotations,
        domains=domains,
    ).data_dicts
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.Tracks")
    plot = plots.Tracks(
        num_samples=len(parsed_args.samples),
        nt_length=sequence.length,
        region=region,
        **plot_kwargs,
    )
    plot.plot_data(
        sample_tracks=[data_dict["tracks"] for data_dict in parsed_args.data_dicts],
        labels=parsed_args.labels,
        sequence=sequence,
        domains=shorthand["domains"],
        annotations=shorthand["annotations"],
        seqbar=seqbar,
        group_by=group_by,
        nt_ticks=nt_ticks,
    )
    plot.set_figure_size()
    if colorbars:
        plot.plot_colorbars()
    return plot


def plot_alignment(
    # required
    data1,
    data2,
    # optional display
    labels=None,
    plot_kwargs=None,
):
    """Plots the sequence alignment used to compare two sequences

    Parameters
    ----------
    data1 : tuple (rnavigate Sample, data keyword string)
        a sample and data keyword to retrieve a sequence
    data2 : tuple (rnavigate Sample, data keyword string)
        another sample and data keyword to retrieve a second sequence
    labels : list of 2 strings, defaults to "sample.sample: data keyword" for each
        Labels used for each sample
    plot_kwargs : dict, defaults to {}
        passed to matplotlib.pyplot.subplots()

    Returns
    -------
    rnavigate.plots.Alignment
        the Alignment plot object
    """
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.Alignment")
    if labels is None:
        labels = [f"{s.sample}: {seq}" for s, seq in [data1, data2]]
    plot = plots.Alignment(num_samples=1, **plot_kwargs)
    alignment = data.SequenceAlignment(data1[0].data[data1[1]], data2[0].data[data2[1]])
    plot.plot_data(alignment=alignment, label=labels)
    plot.set_figure_size()
    return plot


def plot_arcs(
    # required
    samples,
    sequence,
    # optional data inputs
    structure=None,
    structure2=None,
    interactions=None,
    interactions2=None,
    profile=None,
    profile2=None,
    annotations=None,
    domains=None,
    tracks=None,
    # optional data display
    labels=None,
    nt_ticks=(20, 5),
    profile_scale_factor=1,
    plot_error=False,
    annotation_mode="track",
    panels=None,
    seqbar=True,
    region="all",
    max_arc_height=None,
    # optional plot display
    colorbars=True,
    title=True,
    plot_kwargs=None,
):
    """Plots interactions and/or base-pairs as arcs.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    sequence : data keyword string, data object, or sequence string
        All data are mapped to this sequence before plotting
        If a data keyword string, data from the first sample will be used
    structure : data keyword string or data object, defaults to None
        secondary structure to plot as arcs
    structure2 : data keyword string or data object, defaults to None
        another secondary structure to compare with the first structure
        arcs will be colored depending on which structure they are in
        Defaults to None
    interactions : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot as arcs, no filtering performed
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
        format 3 (list of format 2 dictionaries)
            This format allows multiple filtering schemes to be applied,
            each will be plotted on a seperate axis
    interactions2 : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot as arcs, no filtering performed
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
    profile : data or data keyword, defaults to None
        Profile from which values will be plotted
    profile2 : data or data keyword, defaults to None
        Second profile to overlay on the arc plot.
        Plotted on the bottom panel by default (mirroring profile).
    annotations : list of data keyword strings or data objects, defaults to []
        Annotations used to highlight regions or sites of interest
    domains : data keyword string or data object, defaults to None
        domains to label along x-axis
    tracks : list of track dictionaries, defaults to None
        Tracks drawn between the bottom and top panels, top to bottom in list
        order, above the tracks from `annotations`, `domains`, and `seqbar`. Each
        dictionary draws exactly one track and has exactly one type key:
            {"profile": profile}
                one colored cell per nucleotide, in the profile's own colors,
                blank where the profile has no value; adds the profile's
                colorbar. `profile` is anything `profile` accepts, including a
                profile dictionary with filter options nested inside, e.g.
                {"profile": {"profile": "shapemap", "exclude_nts": [1, 2]}}
            {"domains": domains}
                all domains in one track, as `domains`
            {"annotations": annotation or list of annotations}
                a list is overlaid in one track, later on top. Compare
                ``annotations=[a, b]``, which draws two tracks, with
                ``tracks=[{"annotations": [a, b]}]``, which draws one
            {"sequence": True}
                the plotting sequence
            {"sequence": sequence}
                a related sequence projected onto the plotting sequence through
                their alignment: each aligned position shows the source's
                nucleotide in its own color, so mismatches are visible, and
                unaligned positions are blank. `sequence` is anything `sequence`
                accepts: a data keyword, a sequence string, or a data object
            {"gap": n}
                n track height units of empty space; takes no other keys
        Optional keys (not on gaps):
            "height" : positive number, in track height units (1/16 in).
                Defaults: sequence 2, annotations 2, domains 3, profile 3
            "label" : str. Defaults: the profile's colorbar title (else its
                metric), "domains", the annotation names joined by ", ", or
                "sequence" (the data keyword for a projected sequence given
                as one). False, None, or "" hides the label and its tick.
                ``plot_kwargs={"track_labels": False}`` hides every label
            "shared" : bool, defaults to False. If True, the track is resolved
                once from the first sample and drawn the same on every axes;
                otherwise each sample's axes shows that sample's data
            "font" : dict of matplotlib font properties ("family", "size",
                "weight", "style", "variant", "stretch") for the domain names or
                sequence letters; sequence and domain tracks only. Has no effect
                when sequences are drawn as bars
        The shorthand tracks are always drawn too: ``{"sequence": True}`` with the
        default ``seqbar=True`` draws two sequence tracks.
    labels : list of strings, defaults to sample.sample for each sample
        list containing Labels to be used in plot legends
    nt_ticks : tuple of two integers, defaults to (20, 5)
        first integer is the gap between major tick marks
        second integer is the gap between minor tick marks
    profile_scale_factor : number or list of 2 numbers, defaults to 1
        small profile values will be hard to see
        large profile values will overwhelm the plot
        e.g. use 1/10 to scale values down 10-fold, use 10 to scale up
        if profile2 is provided, a list of 2 values sets independent scale
        factors: [scale_for_profile, scale_for_profile2]
        Does not apply to profile tracks.
    plot_error : bool, defaults to False
        Whether to plot error bars, values are determined by profile.metric
        Does not apply to profile tracks.
    annotation_mode : { "track" | "bars"}, default "track"
        "track" will highlight annotations along the x-axis
        "bars" will use a vertical transparent bar over the plot
    panels : dict, optional
        a dictionary of whether plot elements are displayed on the "top"
        (above x-axis) or "bottom" (below x-axis)
        Only the values you wish to change from the default are needed
        defaults to {"interactions": "bottom", "interactions2": "bottom",
        "structure": "top", "profile": "top", "profile2": "bottom"}
    seqbar : bool, default ``True``
        whether to display the sequence along the x-axis
    region : list of 2 integers, defaults to [1, length of sequence]
        start and end positions to plot. 1-indexed, inclusive.
    max_arc_height : number, defaults to None
        maximum arc height, in nucleotides
        None draws arcs as semicircles (height is half the arc's span)
        a number draws arcs as flat-top pill shapes, good for long RNAs
    colorbars : bool, default ``True``
        Whether to plot colorbars for all plot elements
    title : bool, defaults to True
        Whether to display titles for each axis
    plot_kwargs : dict, defaults to {}
        Keyword-arguments passed to matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.AP
        the ArcPlot object
    """
    if isinstance(profile_scale_factor, (list, tuple)):
        if len(profile_scale_factor) != 2:
            raise ValueError(
                "profile_scale_factor must be a number or a list of exactly 2 numbers"
                f" (one per profile), got {len(profile_scale_factor)} values."
            )
        psf, psf2 = profile_scale_factor
    else:
        psf = profile_scale_factor
        psf2 = profile_scale_factor
    sequence = get_sequence(sequence, samples[0], structure)
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        alignment=sequence.null_alignment,
        annotations=annotations,
        domains=domains,
        tracks=tracks,
        structure=structure,
        structure2=structure2,
        profile=profile,
        profile2=profile2,
        interactions2=interactions2,
        interactions=interactions,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.AP")
    parsed_args.update_rows_cols(plot_kwargs)
    # initialize plot
    plot = plots.AP(
        num_samples=parsed_args.num_samples,
        nt_length=sequence.length,
        region=region,
        max_arc_height=max_arc_height,
        **plot_kwargs,
    )
    # loop through samples and interactions, adding each as a new axis
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(
            **data_dict,
            sequence=sequence,
            title=title,
            panels=panels,
            plot_error=plot_error,
            annotation_mode=annotation_mode,
            seqbar=seqbar,
            profile_scale_factor=psf,
            profile2_scale_factor=psf2,
            nt_ticks=nt_ticks,
        )
    plot.set_figure_size()
    if colorbars:
        plot.plot_colorbars()
    return plot


def plot_arcs_compare(
    # required
    samples,
    sequence,
    # optional data inputs
    structure=None,
    structure2=None,
    interactions=None,
    interactions2=None,
    profile=None,
    # optional data display
    labels=None,
    profile_scale_factor=1,
    plot_error=False,
    region="all",
    max_arc_height=None,
    # optional plot display
    colorbars=True,
    plot_kwargs=None,
):
    """Generates a single arc plot displaying combinations of secondary
    structures, per-nucleotide data, inter-nucleotide data, and sequence
    annotations. The first sample will be on top, the second on the bottom.
    Center shows how these sequences are being aligned. This view does not

    Parameters
    ----------
    samples : list of 2 rnavigate Samples
        samples used to retrieve data
        This plotting function can only compare two samples at a time
    sequence : data keyword string, data object, or sequence string
        All data are mapped to this sequence taken from their respective
        sample before plotting
    structure : data keyword string or data object, defaults to None
        secondary structure to plot as arcs
    structure2 : data keyword string or data object, defaults to None
        another secondary structure to compare with the first structure
        arcs will be colored depending on which structure they are in
    interactions : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot as arcs, no filtering performed
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
        format 3 (list of format 2 dictionaries)
            This format allows multiple filtering schemes to be applied,
            each will be plotted on a seperate axis
    interactions2 : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot as arcs, no filtering performed
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
    profile : data keyword string or data object, defaults to None
        Profile from which values will be plotted
    labels : list of strings, defaults to sample.sample for each sample
        list containing Labels to be used in plot legends
    profile_scale_factor : number, defaults to 1
        small profile values will be hard to see
        large profile values will overwhelm the plot
        e.g. use 1/10 to scale values down 10-fold, use 10 to scale up
    plot_error : bool, defaults to ``False``
        Whether to plot error bars, values are determined by profile.metric
    region : list of 2 integers, defaults to [1, length of sequence]
        start and end positions to plot. 1-indexed, inclusive.
    max_arc_height : number, defaults to None
        maximum arc height, in nucleotides
        None draws arcs as semicircles (height is half the arc's span)
        a number draws arcs as flat-top pill shapes, good for long RNAs
    colorbars : bool, defaults to ``True``
        Whether to plot color scales for all plot elements
    plot_kwargs : dict, defaults to {}
        Keyword-arguments passed to matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.AP plot
        object containing matplotlib figure and axes with additional plotting
        and file saving methods
    """
    if len(samples) != 2:
        raise ValueError("Only 2 samples can be compared.")
    seq1 = get_sequence(sequence, samples[0], structure)
    seq2 = get_sequence(sequence, samples[1], structure)
    alignment = data.SequenceAlignment(seq1, seq2, full=True)
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        structure=structure,
        structure2=structure2,
        profile=profile,
        interactions2=interactions2,
        interactions=interactions,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.AP")
    # initialize plot
    plot = plots.AP(
        num_samples=1,
        nt_length=len(alignment.target_sequence),
        region=region,
        max_arc_height=max_arc_height,
        **plot_kwargs,
    )
    # loop through samples and filters, adding each as a new axis
    labels = []
    for data_dict, seq, panel in zip(parsed_args.data_dicts, [1, 2], ["top", "bottom"]):
        if seq == 1:
            seq, other_seq = seq1, seq2
        else:
            seq, other_seq = seq2, seq1
        alignment = data.SequenceAlignment(seq, other_seq, full=True)
        panels = {
            "structure": panel,
            "interactions": panel,
            "interactions2": panel,
            "profile": panel,
        }
        labels.append(data_dict.pop("label"))
        data_dict = fit_data(data_dict, alignment)
        plot.plot_data(
            ax=0,
            sequence=data.Sequence(alignment.target_sequence),
            tracks=[{"gap": 6}],
            label="",
            seqbar=False,
            panels=panels,
            **data_dict,
            plot_error=plot_error,
            profile_scale_factor=profile_scale_factor,
        )
    ax = plot.axes[0, 0]
    plots.plot_sequence_alignment(
        ax=ax,
        alignment=alignment,
        labels=labels[::-1],
        transform=plots.track_transform(ax, 0, coords="data", unit="inch"),
        offset=0,
        height=6 * TRACK_HEIGHT_UNIT_IN,
    )
    plot.set_figure_size()
    if colorbars:
        plot.plot_colorbars()
    return plot


def plot_ss(
    # required
    samples,
    structure,
    # optional data inputs
    profile=None,
    annotations=None,
    interactions=None,
    interactions2=None,
    # optional data display
    labels=None,
    colors=None,
    nt_ticks=None,
    bp_style="dotted",
    # optional plot display
    colorbars=True,
    plot_kwargs=None,
):
    """Generates a multipanel secondary structure drawing with optional
    coloring by per-nucleotide data and display of inter-nucleotide data and/or
    sequence annotations. Each plot may display a unique sample and/or
    inter-nucleotide data filtering scheme.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    structure : data keyword string or data object
        secondary structure to plot as arcs
        All data are mapped to this sequence before plotting
    profile : data keyword string or data object, defaults to None
        Profile used for coloring if "profile" used in colors dictionary
    annotations : list of data keyword strings or data objects, defaults to []
        Annotations used to highlight regions or sites of interest
    interactions : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot on secondary structure, no filtering
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
        format 3 (list of format 2 dictionaries)
            This format allows multiple filtering schemes to be applied,
            each will be plotted on a seperate axis
    interactions2 : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot on secondary structure, no filtering
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
    labels : list of strings, defaults to sample.sample for each sample
        list containing Labels to be used in plot legends
        Defaults to sample.sample for each sample
    colors : dictionary, optional
        a dictionary of element: value pairs that determines how colors
        will be applied to each plot element and if that element is plotted
        only the elements you wish to change need to be included
        Keys can be "sequence" (letter labels), "nucleotides" (circles behind letters),
        "structure" (lines connecting nucleotides), and
        "basepairs" (lines connecting base-paired nucleotides).
        Values can be: None (don't plot), "sequence" (color by nucleotide identity),
        "position" (position in sequence), "annotations" (sequence annotations),
        "profile" (per-nucleotide data from profile argument),
        "structure" (base-pairing status), a single matplotlib color for all positions,
        or an array of one color per position which matches the structure length.
        "sequence" may also use "contrast" which automatically chooses white or black
        for each letter to contrast with that "nucleotide" color.
        Defaults to {"sequence": None, "nucleotides": "sequence", "structure": "grey",
        "basepairs": "grey"}
    nt_ticks : integer, defaults to None (no labels)
        gap between major tick marks
    bp_style : "dotted", "line", or "conventional", defaults to "dotted"
        "dotted" plots basepairs as a dotted line
        "line" plots basepairs as a solid line
        "conventional" plots basepairs using Leontis-Westhof conventions for canonical
        and wobble pairs ("G-A" plotted as solid dot)
    colorbars : bool, defaults to True
        Whether to plot color scales for all plot elements
    plot_kwargs : dict, defaults to {}
        Keyword-arguments passed to matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.SS plot
        object containing matplotlib figure and axes with additional plotting and
        file saving methods
    """
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        structure=structure,
        annotations=annotations,
        profile=profile,
        interactions=interactions,
        interactions2=interactions2,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.SS")
    parsed_args.update_rows_cols(plot_kwargs)
    # initialize plot using all structure drawings
    plot = plots.SS(num_samples=parsed_args.num_samples, **plot_kwargs)
    # loop through samples and filters, adding each as a new axis
    for data_dict in parsed_args.data_dicts:
        data_dict = fit_data(data_dict, data_dict["structure"].null_alignment)
        plot.plot_data(**data_dict, colors=colors, nt_ticks=nt_ticks, bp_style=bp_style)
    plot.set_figure_size()
    if colorbars:
        plot.plot_colorbars()
    return plot


def plot_mol(
    # required
    samples,
    structure,
    # optional data inputs
    profile=None,
    interactions=None,
    # optional data display
    labels=None,
    style="cartoon",
    hide_cylinders=False,
    colors="grey",
    atom="O2'",
    rotation=None,
    orientation=None,
    get_orientation=False,
    # optional viewer display
    title=True,
    colorbars=True,
    width=400,
    height=400,
    rows=None,
    cols=None,
    background_alpha=1,
    show=True,
):
    """Generates a multipanel interactive 3D molecular rendering of a PDB
    structure. Nucleotides may be colored by per-nucleotide data or custom
    color lists. Inter-nucleotide data may be displayed as cylinders connecting
    atoms or residues. Each plot may display a unique sample and/or filtering
    scheme.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    structure : data keyword string or data object
        3D structure to view as interactive molecule
        All data are mapped to this sequence before plotting
    profile : data keyword string or data object, defaults to None
        Profile used to color nucleotides if colors="profile"
    interactions : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot on molecule, no filtering performed
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
        format 3 (list of format 2 dictionaries)
            This format allows multiple filtering schemes to be applied,
            each will be plotted on a seperate axis
    labels : list of strings, defaults to sample.sample for each sample
        list containing Labels to be used in plot titles
    style : "cartoon", "cross", "line", "sphere" or "stick", defaults to "cartoon"
        sets the py3Dmol style for drawing the molecule
    hide_cylinders : bool, defaults to False
        whether to hide nucleotide cylinders (only shows backbone ribbon)
    colors : string or list of colors, defaults to "grey"
        "sequence": color by nucleotide identity
        "position": color by position in sequence
        "annotations": color by sequence annotations from `annotations`
        "profile": color by per-nucleotide data from `profile`
        "structure": color by base-pairing status
        matplotlib color: all positions plotted in this color
        array of colors: one per position, must match structure length
    atom : string or dictionary, defaults to "O2'"
        which atoms to draw interactions between
        for DMS reactive atoms (N1 for A and G, N3 for U and C) use "DMS"
        use a dictionary to specify a different atom for each nucleotide
        e.g. "DMS" == {"A": "N1", "G": "N1", "U": "N3", "C": "N3"}.
    rotation : dictionary, defaults to {"x": 0, "y": 0, "z": 0}
        axis-degrees pairs for setting the starting orientation of the
        molecule, only the axes to be rotated are needed
        e.g. {"x": 180} flips the molecule on the x-axis
    orientation : list of 9 floats, defaults to None
        set the precise starting orientation
        see get_orientation for more details
    get_orientation : bool, defaults to False
        allows getting the orientation for use with orientation argument
        all other arguments will be ignored and a larger, single panel view
        window is displayed with no title
        1. adjust the molecule to the desired orientation
        2. click on the molecule to display the orientation vector
        3. copy this orientation vector (manually)
        4. provide this list of values to the orientation argument
    title : bool, defaults to True
        whether to display the title
    colorbars : bool, defaults to True
        Whether to plot color scales for all plot elements
    width : integer, defaults to 400
        width of view window in pixels
    height : integer, defaults to 400
        height of view window in pixels
    rows : integer, defaults to None (set automatically)
        the number of rows in the view window
    cols : integer, defaults to None (set automatically)
        the number of columns in the view window
    background_alpha : float, defaults to 1 (completely opaque)
        the opacity of the view window, must be between 0 and 1
    show : bool, defaults to True
        whether to display the viewer object

    Returns
    -------
    rnavigate.plots.Mol:
        object containing py3dmol viewer with additional plotting and file saving
        methods
    """
    sequence = get_sequence(structure, samples[0])
    if get_orientation:
        plot = plots.Mol(num_samples=1, pdb=sequence, width=800, height=800)
        plot.plot_data(title=False, get_orientation=True)
        plot.view.show()
        return plot
    parsed_args = PlottingArgumentParser(
        samples=samples,
        alignment=sequence.null_alignment,
        labels=labels,
        profile=profile,
        interactions=interactions,
    )
    # initialize plot using 1st 3D structure (applies to all samples)
    structure = samples[0].get_data(structure)
    plot = plots.Mol(
        num_samples=parsed_args.num_samples,
        pdb=structure,
        width=width,
        height=height,
        background_alpha=background_alpha,
        rotation=rotation,
        orientation=orientation,
        style=style,
        rows=rows,
        cols=cols,
    )
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(**data_dict, colors=colors, atom=atom, title=title)
    # hide nucleotide cylinders in all viewers
    if hide_cylinders:
        plot.hide_cylinders()
    # show viewer grid
    if show:
        plot.view.show()
    if colorbars:
        plot.plot_colorbars()
    return plot


def plot_heatmap(
    # required
    samples,
    sequence,
    # optional data input
    structure=None,
    interactions=None,
    regions=None,
    # optional data display
    labels=None,
    levels=None,
    interpolation="nearest",
    atom="O2'",
    plot_type="heatmap",
    weights=None,
    # optional plot display
    rows=None,
    cols=None,
    plot_kwargs=None,
):
    """Generates a multipanel plot displaying a heatmap of inter-nucleotide
    data (nucleotide resolution of 2D KDE) and/or contour map of pdb
    distances. Each plot may display a unique sample and/or filtering scheme.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    sequence : data keyword string, data object, or sequence string
        All data are mapped to this sequence before plotting
    structure : data keyword string or data object, defaults to None
        secondary structure or 3D structure used to plot contour lines
        contour lines are drawn according to levels argument
    interactions : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot as a heatmap, no filtering performed
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
        format 3 (list of format 2 dictionaries)
            This format allows multiple filtering schemes to be applied,
            each will be plotted on a seperate axis
    regions : list of lists of 4 integers, defaults to None (no boxes)
        each inner list defines two regions of the RNA that are interacting
        a box will be drawn around this interaction on the heatmap
        e.g. [[10, 20, 50, 60], [35, 45, 70, 80]] draws 2 boxes
        the first connects nucleotides 10-20 and 50-60,
        the second connects nucleotides 35-45 and 70-80
    labels : list of strings, defaults to sample.sample for each sample
        Labels to be used as titles, must be same length as samples list
    levels : list of floats, defaults to [5] contact distance or [20] 3D distance
        contours are drawn separating nucleotides above and below these distances.
        If structure is a secondary structure, distance refers to contact distance.
        If structure is a 3D structure, distance refers to spatial distance in angstroms.
    interpolation : string, defaults to "nearest"
        one of matplotlib's interpolations for heatmap (used with imshow)
        "nearest" works well for shorter RNAs (under 300 nt)
        "none" works well for longer RNAs (over 1200 nt)
    atom : string or dictionary, defaults to "O2'"
        from which atoms to calculate distances
        for DMS reactive atoms (N1 for A and G, N3 for U and C) use "DMS"
        use a dictionary to specify a different atom for each nucleotide
        e.g. "DMS" == {"A": "N1", "G": "N1", "U": "N3", "C": "N3"}
    plot_type : "heatmap" or "kde", defaults to "heatmap"
        how to plot interactions data
        "heatmap" will plot raw data, each interaction is a pixel in a grid
        "kde" will calculate a kernel density estimate and plot 5 levels
    weights : string, defaults to None (no weights)
        weights to be used in kernel density estimation
        must be a column of interactions data
    rows : integer, defaults to None (determined automatically)
        number of rows of plots
    cols : integer, defaults to None (determined automatically)
        number of columns of plots
    plot_kwargs : dictionary, defaults to {}
        Keyword-arguments passed to matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.Heatmap
        object containing matplotlib figure and axes with additional plotting and
        file saving methods
    """
    sequence = get_sequence(sequence, samples[0], structure)
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        alignment=sequence.null_alignment,
        interactions=interactions,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.Heatmap")
    # initialize plot using 1st 3D pdb (applies to all samples)
    structure = samples[0].data[structure]
    plot = plots.Heatmap(
        parsed_args.num_samples, structure, rows=rows, cols=cols, **plot_kwargs
    )
    # loop through samples and interactions, adding each as a new axis
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(
            **data_dict,
            regions=regions,
            levels=levels,
            weights=weights,
            interpolation=interpolation,
            atom=atom,
            plot_type=plot_type,
        )
    plot.set_figure_size()
    return plot


def plot_circle(
    # required
    samples,
    sequence,
    # optional data inputs
    structure=None,
    structure2=None,
    interactions=None,
    interactions2=None,
    annotations=None,
    tracks=None,
    profile=None,
    # optional data display
    colors=None,
    nt_ticks=(20, 5),
    gap=30,
    labels=None,
    # optional plot display
    colorbars=True,
    plot_kwargs=None,
):
    """Creates a figure containing a circle plot for each sample given.

    Data that can be plotted on circle plots includes annotations (highlights
    regions around the edge.Generates a multipanel secondary structure drawing
    with optional coloring by per-nucleotide data and display of inter-
    nucleotide data and/or sequence annotations. Each plot may display a unique
    sample and/or inter-nucleotide data filtering scheme.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    sequence : data or data keyword
        All data are mapped to this sequence before plotting
    structure : data keyword string or data object, defaults to None
        Structure used to plot base-pairs on circle plot
    structure2 : data keyword str, data obj or list of either, defaults to None
        Structures to compare with Structure. Each base-pair is colored by
        which structure contains it or how many structures contain it.
    interactions : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot on cirle plot, no filtering
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
        format 3 (list of format 2 dictionaries)
            This format allows multiple filtering schemes to be applied,
            each will be plotted on a seperate axis
    interactions2 : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to plot on circle plot, no filtering
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
    annotations : list of data keyword strings or data objects, defaults to []
        Annotations drawn as one annotation track each (1/8 in), outside the
        nucleotide ring, the first nearest the ring. Each track is labelled with
        the annotation's name in the 5'/3' opening at the top
    tracks : list of track dictionaries, defaults to None
        Tracks drawn around the outside of the ring as circular tracks, from the
        outside in: the first dictionary is farthest from the ring, and the
        `annotations` tracks are nearest it. Each dictionary draws one track per
        axes, from that axes's sample (one shared track if "shared"), and has
        exactly one type key:
            {"profile": profile}
                one colored cell per nucleotide, in the profile's own colors,
                blank where the profile has no value; adds the profile's
                colorbar. `profile` is anything `profile` accepts, including a
                profile dictionary with filter options nested inside
            {"domains": domains}
                all domains in one track; names are flipped on the bottom half
            {"annotations": annotation or list of annotations}
                a list is overlaid in one track, later on top
            {"sequence": True}
                the plotting sequence, letters following the circle clockwise
            {"sequence": sequence}
                a related sequence projected onto the plotting sequence through
                their alignment; unaligned positions are blank
            {"gap": n}
                n track height units of empty space; takes no other keys. Unrelated
                to `gap`, the opening between the 5' and 3' ends in degrees
        Optional keys (not on gaps):
            "height" : positive number, in track height units (1/16 in, radially).
                Defaults: sequence 2, annotations 2, domains 3, profile 3
            "label" : str. Defaults: the profile's colorbar title (else its
                metric), "domains", the annotation names joined by ", ", or
                "sequence". False, None, or "" hides the label.
                ``plot_kwargs={"track_labels": False}`` hides every label
            "shared" : bool, defaults to False. If True, the track is resolved
                once from the first sample and drawn on every axes
            "font" : dict of matplotlib font properties ("family", "size",
                "weight", "style", "variant", "stretch") for the domain names or
                sequence letters; sequence and domain tracks only
        This is the only way to draw sequence and domain tracks on a circle plot.
    profile : data keyword string or data object, defaults to None
        Profile used for coloring if "profile" used in colors dictionary
    labels : list of strings, defaults to sample.sample for each sample
        list containing Labels to be used in plot legends
    colors : dictionary, optional
        a dictionary of element: value pairs that determines how colors
        will be applied to each plot element and if that element is plotted
        only the elements you wish to change need to be included
        Keys can be "sequence" (letter labels), "nucleotides" (circles behind letters),
        "structure" (lines connecting nucleotides), and
        "basepairs" (lines connecting base-paired nucleotides).
        Values can be: None (don't plot), "sequence" (color by nucleotide identity),
        "position" (position in sequence), "annotations" (sequence annotations),
        "profile" (per-nucleotide data from profile argument),
        "structure" (base-pairing status), a single matplotlib color for all positions,
        or an array of one color per position which matches the structure length.
        "sequence" may also use "contrast" which automatically chooses white or black
        for each letter to contrast with that "nucleotide" color.
        Defaults to {"sequence": None, "nucleotides": "sequence", "structure": "grey"}
    nt_ticks : tuple of two integers, defaults to (20, 5)
        first integer is the gap between major tick marks
        second integer is the gap between minor tick marks
    gap : integer, defaults to 30
        Width of gap between 5' and 3' end in degrees
    colorbars : bool, defaults to True
        Whether to plot color scales for all plot elements
    plot_kwargs : dict, defaults to {}
        Keyword-arguments passed to rnavigate.plots.Circle (e.g. "track_labels")
        and matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.Circle
        object containing matplotlib figure and axes with additional plotting and
        file saving methods
    """

    sequence = get_sequence(sequence, samples[0])
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        alignment=sequence.null_alignment,
        sequence=sequence,
        structure=structure,
        structure2=structure2,
        interactions2=interactions2,
        profile=profile,
        annotations=annotations,
        tracks=tracks,
        interactions=interactions,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.Circle")
    parsed_args.update_rows_cols(plot_kwargs)
    plot = plots.Circle(num_samples=parsed_args.num_samples, **plot_kwargs)
    # loop through samples and interactions, adding each as a new axis
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(**data_dict, colors=colors, nt_ticks=nt_ticks, gap=gap)
    plot.set_figure_size()
    if colorbars:
        plot.plot_colorbars()
    return plot


def plot_linreg(
    # required
    samples,
    profile,
    # optional data inputs
    sequence=None,
    structure=None,
    annotations=None,
    # optional data display
    labels=None,
    kde=False,
    scale="linear",
    regression="pearson",
    colors="sequence",
    column=None,
    region="all",
    # optional plot display
    colorbars=True,
    plot_kwargs=None,
):
    """Performs linear regression analysis and generates scatter plots of all
    sample-to-sample profile vs. profile comparisons. Colors nucleotides by
    identity or base-pairing status.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    profile : data keyword string or data object
        per-nucleotide data to perform linear regression
        all data are mapped to the sequence of the profile data from the
        first sample before plotting, unless sequence is supplied
    sequence : data keyword str, data obj, or sequence str, defaults to None
        a sequence from which to align all profiles
        if a data keyword, uses data from the first sample
    structure : data keyword string or data object, defaults to None
        Structure used for coloring if colors argument is "structure"
    annotations : list of data keyword strings or data objects, defaults to []
        Annotations used for coloring if colors argument is "annotations"
    labels : list of strings, defaults to sample.sample for each sample
        list containing Labels to be used in plot legends
    kde : bool, defaults to False
        whether to plot kde (density) instead of a scatter plot
    scale : "linear" or "log", defaults to "linear"
        "linear" performs regression on raw values, displays linear units
        "log" performs regression on log10(values), displays log10 units
    regression : "pearson" or "spearman", defaults to "pearson"
        "pearson" calculates Pearson R-squared (standard)
        "spearman" calculates Spearman R-squared (rank-order)
    colors : string or list of colors, defaults to "sequence"
        Values can be: None (don't plot), "sequence" (color by nucleotide identity),
        "position" (position in sequence), "annotations" (sequence annotations),
        "profile" (per-nucleotide data from profile argument),
        "structure" (base-pairing status), a single matplotlib color for all positions,
        or an array of one color per position which matches the structure length.
    column : string, defaults to profile.metric
        column name of values from profile to use in regression
    region : list of 2 integers, defaults to [1, length of sequence]
        start and end nucleotide positions to include. 1-indexed, inclusive
    colorbars : bool, defaults to ``True``
        Whether to plot colorbars for scatter plot colors
    plot_kwargs : dict, defaults to {}
        Keyword-arguments passed to matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.LinReg
        object containing matplotlib figure and axes with additional plotting and
        file saving methods
    """
    profile_sequence = profile["profile"] if isinstance(profile, dict) else profile
    sequence = get_sequence(sequence, samples[0], profile_sequence)
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        alignment=sequence.null_alignment,
        structure=structure,
        profile=profile,
        annotations=annotations,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.LinReg")
    plot = plots.LinReg(
        num_samples=parsed_args.num_samples,
        scale=scale,
        regression=regression,
        kde=kde,
        region=region,
        **plot_kwargs,
    )
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(**data_dict, colors=colors, column=column)
    plot.set_figure_size()
    if colorbars:
        plot.plot_colorbars()
    return plot


def plot_roc(
    # required
    samples,
    structure,
    profile,
    # optional data display
    labels=None,
    nts="AUCG",
    # optional plot display
    plot_kwargs=None,
):
    """Performs receiver operator characteristic analysis (ROC), calculates
    area under ROC curve (AUC), and generates ROC plots to assess how well
    per-nucleotide data predicts base-paired status. Does this for all
    positions as well as positions categorized by nucleotide
    5 plots: All, A, U, C, G

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    structure : data keyword string or data object
        secondary structure to use as classifier (paired or unpaired)
        profile data for each sample is first aligned to this structure
    profile : data keyword string or data object
        per-nucleotide data to perform ROC analysis
    labels : list of strings, defaults to sample.sample for each sample
        list containing Labels to be used in plot legends
    nts : string, defaults to "AUCG"
        which nucleotides to plot nucleotide-type ROC plots
    plot_kwargs : dict, defaults to {}
        Keyword-arguments passed to matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.ROC
        object containing matplotlib figure and axes with additional plotting and
        file saving methods
    """
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        structure=structure,
        profile=profile,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.ROC")
    plot = plots.ROC(parsed_args.num_samples, **plot_kwargs)
    for data_dict in parsed_args.data_dicts:
        data_dict = fit_data(data_dict, data_dict["structure"].null_alignment)
        plot.plot_data(**data_dict, nts=nts)
    plot.set_figure_size()
    return plot


def plot_disthist(
    # required
    samples,
    structure,
    interactions,
    # optional data inputs
    bg_interactions=None,
    # optional data display
    labels=None,
    same_axis=False,
    atom="O2'",
    # optional plot display
    rows=None,
    cols=None,
    plot_kwargs=None,
):
    """Calculates 3D distance of nucleotides in inter-nucleotide data and plots
    the distribution of these distances. Compares this to a "background"
    distribution consisting of either all pairwise distances in structure, or
    those defined by bg_interactions and bg_interactions_filter

    Parameters
    ----------
    samples : list of rnavigate Samples
        Samples from which to retreive data
        There will be one panel for each sample unless same_axis is True
    structure : data keyword string or data object
        secondary structure or 3D structure to calculate inter-nucleotide
        contact distance or 3D distance, respectively
    interactions : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions used to calculate distance histogram, no filtering
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
        format 3 (list of format 2 dictionaries)
            This format allows multiple filtering schemes to be applied,
            each will be plotted on a seperate axis
    bg_interactions : one of the formats below, defaults to None
        format 1 (data or data keyword)
            Interactions to calculate background distance histogram, no
            filtering is performed
        format 2 (dictionary)
            e.g. {"interactions": format 1}
            additional filtering options can be added to the dictionary
        if not provided, background distance histogram is calculated from
        all pairwise distances in structure
    labels : list of strings, defaults to sample.sample for each sample
        Labels to be used as titles, must be same length as samples list
        Defaults to sample.sample for each sample
    atom : string or dictionary, defaults to "O2'"
        from which atoms to calculate distances
        for DMS reactive atoms (N1 for A and G, N3 for U and C) use "DMS"
        use a dictionary to specify a different atom for each nucleotide
        e.g. "DMS" == {"A": "N1", "G": "N1", "U": "N3", "C": "N3"}
    rows : integer, defaults to None (determined automatically)
        number of rows of plots
    cols : integer, defaults to None (determined automatically)
        number of columns of plots
    plot_kwargs : dictionary, defaults to {}
        Keyword-arguments passed to matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.DistHist
        object containing matplotlib figure and axes with additional plotting and
        file saving methods
    """
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        structure=structure,
        bg_interactions=bg_interactions,
        interactions=interactions,
    )
    plot_kwargs = _parse_plot_kwargs(plot_kwargs, "rnavigate.plots.DistHist")
    # initialize plot
    if same_axis:
        plot = plots.DistHist(parsed_args.num_samples, rows=1, cols=1, **plot_kwargs)
        ax = plot.axes[0, 0]
    else:
        plot = plots.DistHist(
            parsed_args.num_samples, rows=rows, cols=cols, **plot_kwargs
        )
        ax = None
    # loop through samples and interactions, adding each as a new axis
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(**data_dict, ax=ax, atom=atom)
    plot.set_figure_size()
    return plot


def plot_ntdist(
    # required
    samples,
    profile,
    # optional data display
    labels=None,
    column=None,
    # optional plot display
    plot_kwargs=None,
):
    """Plots the distributions of values at A, U, C, and G.

    Calculates the kernel density estimate (KDE) for each nucleobase and plots
    them on one axis per sample.

    Parameters
    ----------
    samples : list of rnavigate Samples
        samples used to retrieve data
    profile : data keyword string or data object
        per-nucleotide data to plot per-nt-identity distributions
    labels : list of strings, defaults to sample.sample for each sample
        list containing Labels to be used in plot legends
    column : string, defaults to profile.metric
        which column of data to use for KDE
    plot_kwargs : dict, defaults to {}
        Keyword-arguments passed to matplotlib.pyplot.subplots

    Returns
    -------
    rnavigate.plots.NucleotideDistribution
        object containing matplotlib figure and axes with additional
        plotting and file saving methods
    """
    parsed_args = PlottingArgumentParser(
        samples=samples,
        labels=labels,
        profile=profile,
    )
    plot_kwargs = _parse_plot_kwargs(
        plot_kwargs, "rnavigate.plots.NucleotideDistribution"
    )
    plot = plots.NucleotideDistribution(parsed_args.num_samples, **plot_kwargs)
    for data_dict in parsed_args.data_dicts:
        plot.plot_data(**data_dict, column=column)
    plot.set_figure_size()
    return plot
