"""Contains PlottingArgumentParser for plotting_functions.py, fit_data for
retreiving aligned data objects, and resolve_data for resolving flexible
data-keyword arguments into fully-resolved Data objects."""

from numbers import Real

from rnavigate import Sample, data
from rnavigate.data_loading import get_sequence
from rnavigate.plots.functions.tracks import FONT_PROPERTIES
from rnavigate.plots.track_stack import TRACK_KEYS

__all__ = ["fit_data", "resolve_data", "PlottingArgumentParser"]

_TRACK_CLASSES = {
    "profile": data.Profile,
    "domains": list,
    "annotations": data.Annotation,
}


def _track_type_keys(track):
    """Return the type keys of a track dictionary (exactly one if it is valid)."""
    return [key for key in track if key in TRACK_KEYS]


def _is_track_data(track_type, value):
    """Whether a resolved type value is data a track of `track_type` can draw.

    A profile track takes one Profile. Domain and annotation tracks take one
    Annotation or a non-empty list of them.
    """
    if track_type == "profile":
        return isinstance(value, data.Profile)
    annotations = value if isinstance(value, list) else [value]
    return bool(annotations) and all(
        isinstance(each, data.Annotation) for each in annotations
    )


def _resolve_sequence_track(value, sample, alignment):
    """Resolve a sequence track's value to a string on the plotting sequence.

    Parameters
    ----------
    value : True, str, or rnavigate.data.Sequence
        True for the plotting sequence. Otherwise a data keyword, a sequence string
        (or fasta file), or a data object, whose sequence is projected onto the
        plotting sequence through the alignment.
    sample : rnavigate.Sample
        The sample that data keywords are looked up in.
    alignment : rnavigate.data.SequenceAlignment
        The alignment to the plotting sequence.

    Returns
    -------
    sequence : str
        One character per plotting-sequence position: the source's nucleotide where
        aligned (mismatches included), "." where unaligned.
    label : str or None
        The data keyword if `value` is one, else None (the track's default label).

    Raises
    ------
    ValueError
        If there is no plotting sequence, or `value` does not resolve as a sequence.
    """
    if alignment is None:
        raise ValueError("A sequence track needs a plotting sequence.")
    if value is True:
        return alignment.target_sequence, None
    expected = (
        f"A sequence track's value must be True (the plotting sequence), a data "
        f"keyword, a sequence string, or a data object, got {value!r}"
    )
    if isinstance(value, bool) or not isinstance(value, (str, data.Sequence)):
        raise ValueError(f"{expected}.")
    label = None
    source = value
    if isinstance(value, str):
        try:
            source = sample.get_data(value)
            label = value
        except ValueError:
            pass
    try:
        source = get_sequence(source, sample)
    except ValueError as exception:
        raise ValueError(
            f"{expected}, which did not resolve as a sequence in {sample.sample}."
        ) from exception
    projected = fit_data(data.Sequence(source.sequence), alignment)
    return projected.sequence, label


def _parse_plot_kwargs(plot_kwargs, plot):
    if plot_kwargs is None:
        plot_kwargs = {}
    elif not isinstance(plot_kwargs, dict):
        raise ValueError(
            "plot_kwargs must be a dictionary of keyword-arguments "
            f"to be passed to {plot}."
        )
    return plot_kwargs


def fit_data(data_object, alignment):
    """Given a sample and list of sample.data keys, Data objects are mapped to
    sequence

    Parameters
    ----------
    data_object : Data object or list or dict of Data objects
        Data object to be mapped to sequence
    alignment : SequenceAlignment
        SequenceAlignment object to be used for mapping

    Returns
    -------
    Data object or list or dict of Data objects
        A new copy of each Data object mapped to a new sequence
    """
    if alignment is None:
        return data_object
    if isinstance(data_object, dict):
        return {k: fit_data(v, alignment) for k, v in data_object.items()}
    if isinstance(data_object, list):
        return [fit_data(v, alignment) for v in data_object]
    if isinstance(data_object, data.Sequence):
        if isinstance(data_object, data.PDB):
            return data_object
        alignment = data.AlignmentChain(
            data.SequenceAlignment(data_object, alignment.starting_sequence), alignment
        )
        return data_object.get_aligned_data(alignment)
    else:
        return data_object


def resolve_data(value, data_class=data.Sequence, sample=None, alignment=None):
    """Resolves a flexible data argument into a fully-resolved Data object.

    This is the single entry point for RNAvigate's flexible data-keyword
    input: a bare Data object, a data keyword string (or list/dict of these,
    resolved via ``sample.get_data``), or -- for `rnavigate.data.Profile` and
    `rnavigate.data.Interactions` -- a dictionary requesting coloring and/or
    filtering.

    Parameters
    ----------
    value : rnavigate.data.Data, str, dict, list, or None
        The value to resolve.
        If None, None is returned.
        If a Data object, it is validated against `data_class` and returned
        (aligned, see `alignment` below).
        If a string (or list/dict of these), it is looked up via
        ``sample.get_data(value, data_class)``.
        If a dict (only supported when `data_class` is
        `rnavigate.data.Profile` or `rnavigate.data.Interactions`, or a
        subclass of either): the dict must contain a "profile" or
        "interactions" key (matching `data_class`) whose value is any of the
        above (a Data object, string, list, or None). The remaining dict keys
        configure coloring and filtering:
            "metric", "cmap", "normalization", "values" : set the resolved
                object's metric/coloring, equivalent to setting `.metric`
                with a dict.
            "metric_kwargs" : dict, additional metric dictionary keys (e.g.
                "color_column", "title", "ticks", "extend"), merged in after
                "metric"/"cmap"/"normalization"/"values".
            "structure" (and "profile", for Interactions) : sibling Data used
                by structure/profile-based filters (`ss_only`, `min_profile`,
                etc). If omitted, defaults to the sample's
                "default_structure"/"default_profile", silently falling back
                to None if the sample has no such default.
            "sequence" : the coordinate frame for `exclude_nts`/`isolate_nts`,
                resolved the same way as the top-level `sequence` plotting
                argument (a data keyword string, a literal sequence string, or
                a Data object) via `get_sequence`, then passed to `.filter()`.
            All other keys are passed to the resolved object's `.filter()`
            method (e.g. `exclude_nts`, `isolate_nts`, `nts`, column
            comparison filters like `Statistic_ge`).
        For Interactions, "metric" also accepts "Distance" or
        "Distance_<atom>", which computes 3D distance using the sample's
        "default_pdb".
    data_class : rnavigate.data.Data class or subclass, or tuple of these, optional
        The expected type of the resolved data. Used to validate bare Data
        objects, to look up data keywords via `sample.get_data`, and to
        determine whether dict input is supported. Defaults to
        `rnavigate.data.Sequence` (i.e. any RNAvigate data object).
    sample : rnavigate.Sample, optional
        The sample used to resolve data keywords (strings) and sibling
        defaults ("default_structure", "default_profile", "default_pdb").
        Required unless `value` is already a Data object or None.
    alignment : rnavigate.data.SequenceAlignment, optional
        If provided, the resolved data is aligned to this alignment's target
        sequence via `fit_data`. If None, no alignment is performed.

    Returns
    -------
    rnavigate.data.Data, list, dict, or None
        The resolved (and aligned) data, matching the structure of `value`.
    """
    if value is None:
        return None
    elif isinstance(value, list):
        return [
            resolve_data(v, data_class, sample=sample, alignment=alignment)
            for v in value
        ]
    elif isinstance(value, data.Sequence):
        if not isinstance(value, data_class):
            raise ValueError(f"{value} is not {data_class}")
    elif isinstance(value, dict):
        value = dict(value)
        if "sequence" in value:
            value["sequence"] = get_sequence(value["sequence"], sample)
        value = data_class.resolve_from_dict(value, sample)
    elif isinstance(value, str):
        if sample is None:
            raise ValueError(f"Cannot resolve data keyword {value} without a sample.")
        if not isinstance(sample, Sample):
            raise ValueError(f"sample must be a rnavigate.Sample, not {type(sample)}")
        value = sample.get_data(value, data_class)
    return fit_data(value, alignment)


class PlottingArgumentParser:
    """Parse arguments for high-level plotting functions.

    Given samples list and data keywords, returns a dictionary of data objects
    for each sample, optionally aligned to a target sequence.
    """

    def __init__(self, samples, labels, alignment=None, **data_dict):
        self.samples = self._parse_samples(samples)
        self.labels = self._parse_labels(labels)
        self.rows = len(samples)
        self.cols = 1
        # parse special formats
        for key, value in data_dict.items():
            if key == "interactions":
                data_dict[key] = self._parse_interactions(value)
                self.cols = len(data_dict[key])
            elif "interactions" in key:
                data_dict[key] = self._parse_interactions(value, False)
            elif key == "annotations":
                data_dict[key] = self._parse_annotations(value)
            elif key == "tracks":
                data_dict[key] = self._parse_tracks(value)
        self.data_dicts = []
        classes = {
            # in order of approximate usage
            "profile": data.Profile,
            "annotations": data.Annotation,
            "structure": (data.SecondaryStructure, data.PDB),
            "interactions": data.Interactions,
            "domains": list,
        }
        shared_tracks = {}
        for sample, label in zip(self.samples, self.labels):
            this_data_dict = {"label": label}
            for key, value in data_dict.items():
                if key == "tracks":
                    this_data_dict[key] = [
                        self._resolve_track(track, sample, alignment, shared_tracks, i)
                        for i, track in enumerate(value)
                    ]
                    continue
                if key == "sequence":
                    new_value = get_sequence(value, sample)
                    new_value = fit_data(new_value, alignment)
                    this_data_dict[key] = new_value
                    continue
                if key == "interactions":
                    # skip interactions in this loop in case it is a list.
                    continue
                for name, data_class in classes.items():
                    if name in key:
                        this_data_dict[key] = resolve_data(
                            value, data_class, sample=sample, alignment=alignment
                        )
                        break
                else:
                    this_data_dict[key] = value
            if "interactions" not in data_dict:
                self.data_dicts.append(this_data_dict)
            else:
                for each_interaction in data_dict["interactions"]:
                    new_value = resolve_data(
                        each_interaction,
                        data.Interactions,
                        sample=sample,
                        alignment=alignment,
                    )
                    self.data_dicts.append(this_data_dict | {"interactions": new_value})

    def update_rows_cols(self, plot_kwargs):
        if self.rows > 1 and self.cols > 1:
            plot_kwargs["rows"] = self.rows
            plot_kwargs["cols"] = self.cols

    @property
    def num_samples(self):
        return self.rows * self.cols

    def _parse_samples(self, samples):
        error = ValueError("`samples` must be a list of rnavigate.Sample")
        if isinstance(samples, Sample):
            samples = list(samples)
        elif not isinstance(samples, list):
            raise error
        return samples

    def _parse_labels(self, labels):
        """Ensures the value of labels is a list, same length as samples."""
        error = ValueError(
            "labels must be a list of strings of length equal to length of sample list."
        )
        if labels is None:
            labels = [sample.sample for sample in self.samples]
        elif not isinstance(labels, list):
            raise error
        elif len(labels) != len(self.samples):
            raise error
        return labels

    def _parse_annotations(self, annotations):
        """Ensures the value of annotations is a list.

        Parameters
        ----------
        annotations : None, list of str or rnav.data.Annotations
            None is converted to []
            a single string or data object is enclosed in a list

        Returns
        -------
        annotations list
            a list of annotations data or data keywords (or an empty list)
        """
        error = ValueError(
            "annotations must be a list containing data keywords or objects"
        )
        if annotations is None:
            return []
        if isinstance(annotations, list):
            for annotation in annotations:
                if not isinstance(annotation, (data.Annotation, str)):
                    raise error
            return annotations
        if isinstance(annotations, (data.Annotation, str)):
            return [annotations]
        raise error

    def _parse_tracks(self, tracks):
        """Check the shape of every track dictionary, before any data is resolved.

        Parameters
        ----------
        tracks : None or list of dict
            Track dictionaries. None is converted to [].

        Returns
        -------
        list of dict
            The track dictionaries, unresolved.

        Raises
        ------
        ValueError
            If `tracks` is not a list of dictionaries, or a track dictionary breaks
            the schema: not exactly one type key, a key its type does not allow, a
            `height` or gap that is not a positive number, a `shared` that is not a
            bool, or a `font` that is not a dictionary of known font properties.
        """
        if tracks is None:
            return []
        expected = (
            "tracks must be a list of track dictionaries, e.g. "
            '[{"profile": "shapemap"}, {"gap": 1}]'
        )
        if not isinstance(tracks, list):
            raise ValueError(f"{expected}, got {tracks!r}.")
        for track in tracks:
            if not isinstance(track, dict):
                raise ValueError(f"{expected}, got an entry {track!r}.")
            type_keys = _track_type_keys(track)
            if len(type_keys) != 1:
                raise ValueError(
                    f"Track dictionary {track!r} must have exactly one type key, got "
                    f"{len(type_keys)}. Type keys: {', '.join(TRACK_KEYS)}."
                )
            (track_type,) = type_keys
            allowed = TRACK_KEYS[track_type]
            for key in track:
                if key == track_type or key in allowed:
                    continue
                if key == "font":
                    accepting = [t for t, keys in TRACK_KEYS.items() if "font" in keys]
                    raise ValueError(
                        f'"font" is not allowed on a {track_type!r} track. Track '
                        f"types that accept it: {', '.join(accepting)}."
                    )
                if track_type == "gap":
                    raise ValueError(
                        f'A gap track takes only its height, e.g. {{"gap": 1}}, got '
                        f"key {key!r}."
                    )
                raise ValueError(
                    f"Unknown key {key!r} in {track_type!r} track dictionary. Allowed "
                    f"keys: {', '.join((track_type, *allowed))}."
                )
            if track_type == "gap":
                self._check_track_height(track["gap"], "gap")
            if "height" in track:
                self._check_track_height(track["height"], "height")
            label = track.get("label")
            if not isinstance(label, (str, type(None))) and label is not False:
                raise ValueError(
                    f'"label" must be a string, or False to hide it, got {label!r}.'
                )
            if "shared" in track and not isinstance(track["shared"], bool):
                raise ValueError(
                    f'"shared" must be True or False, got {track["shared"]!r}.'
                )
            if "font" in track:
                self._check_track_font(track["font"])
        return tracks

    @staticmethod
    def _check_track_height(height, key):
        if isinstance(height, bool) or not isinstance(height, Real) or height <= 0:
            raise ValueError(
                f"{key!r} must be a positive number of track height units, got "
                f"{height!r}."
            )

    @staticmethod
    def _check_track_font(font):
        if not isinstance(font, dict):
            raise ValueError(
                f'"font" must be a dictionary of font properties, got {font!r}. '
                f"Allowed properties: {', '.join(FONT_PROPERTIES)}."
            )
        for key in font:
            if key not in FONT_PROPERTIES:
                raise ValueError(
                    f"Unknown font property {key!r}. "
                    f"Allowed properties: {', '.join(FONT_PROPERTIES)}."
                )

    def _resolve_track(self, track, sample, alignment, shared_tracks, index):
        """Return `track` with its type value resolved and aligned for `sample`.

        A shared track is resolved once, from the first sample it is resolved for,
        and the same dictionary is returned for every sample.
        """
        if track.get("shared", False) and index in shared_tracks:
            return shared_tracks[index]
        (track_type,) = _track_type_keys(track)
        value = track[track_type]
        default_label = None
        if track_type == "sequence":
            value, default_label = _resolve_sequence_track(value, sample, alignment)
        elif track_type in _TRACK_CLASSES:
            if value is None:
                raise ValueError(
                    f"A {track_type!r} track's value must name its data, got None."
                )
            value = resolve_data(
                value, _TRACK_CLASSES[track_type], sample=sample, alignment=alignment
            )
            if not _is_track_data(track_type, value):
                raise ValueError(
                    f"{track[track_type]!r} did not resolve to {track_type} data "
                    f"in {sample.sample}."
                )
        resolved = track | {track_type: value}
        if default_label is not None and "label" not in track:
            resolved["label"] = default_label
        if track.get("shared", False):
            shared_tracks[index] = resolved
        return resolved

    def _parse_interactions(self, interactions, return_list=True):
        """Ensure interactions is the expected format.

        interactions must follow one of the following formats:
        format 1: a data keyword or data object
        format 2: dictionary containing format 1:
                    {'interactions': format 1, 'filter': True}
        format 3 (if return_list is True): list of format 2 dictionaries:
                    [format 2, format 2]
        1 is converted to 2 if return_list is False.
        1 and 2 are converted to 3 if return_list is True.

        Parameters
        ----------
        interactions : format 1, 2, or 3
        return_list : bool, defaults to True
            Whether to return format 3, otherwise returns format 2

        Returns
        -------
        interactions dict
            format 2 if return_list is False
        interactions list
            format 3 if return_list is True
        """
        error = ValueError(
            "interactions must follow one of the following formats:\n"
            "format 1: a data keyword or data object\n"
            "format 2: dictionary containing format 1:\n"
            "            {'interactions': format 1, 'filter': True}\n"
            "format 3: list of format 2 dictionaries:\n"
            "            [format 2, format 2]\n"
        )
        if interactions is None:
            if return_list:
                return [{"interactions": None}]
            else:
                return {"interactions": None}
        if isinstance(interactions, (data.Interactions, str)):
            interactions = {"interactions": interactions}
        if isinstance(interactions, dict):
            if return_list:
                return [interactions]
            else:
                return interactions
        if isinstance(interactions, list) and return_list:
            return interactions
        raise error
