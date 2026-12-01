from ._disjoint_view import DisjointView
from ._indexing import BASIC_INDICES, key_layout
from .diseq import DisjointIntervalSequence
from .interval import Interval
from typing import TypeAlias
import numpy as np
from numpy.typing import ArrayLike

# Interval-like types IntervalData can be backed by and indexed with. Both present
# the same 5'->3' coordinate-space interface (__len__, strand, end5.start, expand,
# as_opposite_strand, contains), so IntervalData stays agnostic to which one it holds.
_INTERVAL_LIKE = (Interval, DisjointIntervalSequence)
IntervalLike: TypeAlias = Interval | DisjointIntervalSequence

# The keys IntervalData can be indexed by, for error messages.
_SUPPORTED_KEYS = (
    "an Interval, a DisjointIntervalSequence or a list of Intervals, or "
    + BASIC_INDICES
)

# Python sequences converted to a numpy.ndarray.
_CONVERTED_SEQUENCES = (list, tuple, range)


class IntervalData:
    r"""Associates a data sequence with a genomic interval for convenient splicing.

    Conceptually, an IntervalData is similar to a :py:class:`~genome_kit.GenomeTrack`,
    but in-memory (doesn't require a file) and scoped to a single interval-like object.

    Indexing via ``[index]`` (an integer, ``slice``, tuple,
    :py:class:`~genome_kit.Interval`, or
    :py:class:`~genome_kit.DisjointIntervalSequence`) splices both the ``interval``
    and ``data``, and returns an IntervalData, unless an integer selects a single
    position on the aligned axis, in which case the indexed ``data`` is returned as
    NumPy would; the associated ``data`` is
    assumed to be unstranded 5'->3', so splicing via the opposite strand will
    reverse the ``data`` (similar to tracks).

    Examples
    --------
    >>> from genome_kit import Interval, IntervalData
    >>> import numpy as np
    >>> interval_len = 500
    >>> position = Interval('chr7', '+', 100000, 100000, 'hg19')
    >>> interval = position.expand(0, interval_len)
    >>> data = np.arange(5 * interval_len * 10).reshape(5, interval_len, 10)
    >>> interval_data = IntervalData(interval, data, axis=1)
    >>>
    >>> # Slicing with __getitem__ is applied to both the interval and data array
    >>> str(interval_data[:, 100:200, 2:6])
    '<<class \'numpy.ndarray\'> indexed by <Interval("chr7", "+", 100100, 100200, "hg19")>>'
    >>>
    >>> # Slicing with interval reproduces the same results
    >>> str(interval_data[position.shift(100).expand(0, 100)])
    '<<class \'numpy.ndarray\'> indexed by <Interval("chr7", "+", 100100, 100200, "hg19")>>'
    >>>
    >>> # Indexing with __getitem__ behaves like NumPy
    >>> interval_data[1, 0, 2:4]
    array([5002, 5003])

    """

    def __init__(self, interval: IntervalLike, data: ArrayLike, axis=0):
        """Initialize an IntervalData.

        An IntervalData can be backed by either a :py:class:`~genome_kit.Interval` or a
        :py:class:`~genome_kit.DisjointIntervalSequence`. The length of the Interval
        (or segment length for DisjointIntervalSequence) must match the length of the
        aligned axis of ``data``.

        Parameters
        ----------
        interval
            The genomic :py:class:`~genome_kit.Interval` or
            :py:class:`~genome_kit.DisjointIntervalSequence` of interest.
        data
            An ``ArrayLike`` the same length as ``interval`` along ``axis`` and
            ordered 5'->3'. A ``numpy.ndarray`` or ``DisjointView`` is stored as
            is, so writes reach it; a ``list``, ``tuple`` or ``range`` is
            converted to a ``numpy.ndarray``.
        axis
            Axis of the multidimensional ``data`` aligned to ``interval``.
            Defaults to 0.

        Raises
        ------
        IndexError
            If ``axis`` is negative.
        NotImplementedError
            If ``data`` is a subclass of ``numpy.ndarray`` (e.g.
            ``numpy.ma.MaskedArray``, ``numpy.matrix``, ``numpy.recarray`` or
            ``numpy.memmap``).
        ValueError
            If the length of ``data`` along ``axis`` does not match ``interval``.
        TypeError
            If ``interval`` is neither an :py:class:`~genome_kit.Interval` nor a
            :py:class:`~genome_kit.DisjointIntervalSequence`, or if ``data`` is not
            one of the types above.

        Examples
        --------
        >>> # backed by an Interval: one value per base of a contiguous region
        >>> interval = Interval("chr7", "+", 100000, 100500, "hg19")
        >>> data = np.arange(len(interval))          # length 500
        >>> interval_data = IntervalData(interval, data)
        >>>
        >>> # backed by a DIS: one value per base of the spliced sequence
        >>> dis = DisjointIntervalSequence.from_transcript(transcript)
        >>> data = np.arange(len(dis))
        >>> interval_data = IntervalData.from_dis(dis, data)
        >>>
        >>> # `axis` selects which axis of `data` is aligned to `interval`
        >>> data = np.zeros((5, len(interval), 10))   # length is on axis 1
        >>> interval_data = IntervalData(interval, data, axis=1)
        >>> len(interval_data)
        500
        """

        if not isinstance(interval, _INTERVAL_LIKE):
            raise TypeError(
                "interval must be an Interval or DisjointIntervalSequence, got {}.".format(
                    type(interval).__name__
                )
            )

        if axis < 0:
            raise IndexError("axis {} must be non-negative.".format(axis))
        if isinstance(data, np.ndarray):
            # Subclasses may change indexing, concatenation or assignment.
            if type(data) is not np.ndarray:
                raise NotImplementedError(
                    "{} data is not supported; use a numpy.ndarray.".format(type(data).__name__)
                )
        elif isinstance(data, _CONVERTED_SEQUENCES):
            data = np.asarray(data)
        elif not isinstance(data, DisjointView):
            raise TypeError(
                "data must be a numpy.ndarray, list, tuple or range, got {}.".format(
                    type(data).__name__
                )
            )
        if len(interval) != data.shape[axis]:
            raise ValueError(
                "interval ({}) and data axis ({}) must be of the same length.".format(
                    len(interval), data.shape[axis]
                )
            )
        self._axis = axis

        self._interval = interval
        self._data = data

    @classmethod
    def from_interval(cls, interval: Interval, data, axis=0) -> "IntervalData":
        """Construct an IntervalData from a single genomic Interval.

        Parameters
        ----------
        interval
            The genomic :py:class:`~genome_kit.Interval` of interest.
        data
            See :py:meth:`__init__`.
        axis
            See :py:meth:`__init__`.
        """
        return cls(interval, data, axis)

    @classmethod
    def from_dis(cls, dis: DisjointIntervalSequence, data, axis=0) -> "IntervalData":
        """Construct an IntervalData from a DisjointIntervalSequence.

        Parameters
        ----------
        dis
            The :py:class:`~genome_kit.DisjointIntervalSequence` whose segment
            defines the genomic interval(s).
        data
            See :py:meth:`__init__`.
        axis
            See :py:meth:`__init__`.
        """
        return cls(dis, data, axis)

    def __len__(self) -> int:
        """Return the number of aligned positions, i.e. ``len(interval)``."""
        return len(self._interval)

    def __iter__(self):
        """Iterate over the aligned positions, 5'->3'.

        Each item is ``data`` indexed by one position on the aligned axis, as
        returned by an integer key (see :py:meth:`__getitem__`).

        Examples
        --------
        >>> data = np.arange(6).reshape(2, 3)
        >>> interval = Interval("chr1", "+", 100, 103, "hg19")
        >>> [list(x) for x in IntervalData(interval, data, axis=1)]
        [[0, 3], [1, 4], [2, 5]]
        """
        leading_slices = self._axis * (slice(None),)
        for i in range(len(self)):
            yield self[leading_slices + (i,)]

    @property
    def interval(self) -> IntervalLike:
        """Return the backing interval-like object."""
        return self._interval

    @property
    def data(self) -> np.ndarray | DisjointView:
        """Return a read-only view of the backing data array.

        If data array backing the IntervalData is a ``numpy.ndarray``, the returned view
        shares its memory, so later writes on the IntervalData (or to the array) are
        reflected in the returned view.

        If the backing data is a ``DisjointView`` (e.g. after indexing with a
        :py:class:`~genome_kit.DisjointIntervalSequence` or a ``list`` of
        Intervals), no single array can share memory with the gapped regions, so
        this returns a view of a fresh concatenation of them: a snapshot that does
        not reflect later writes. Access ``data`` again to see them.
        """
        read_only_view = self._data.view()
        read_only_view.flags.writeable = False
        return read_only_view

    @property
    def axis(self) -> int:
        """Return the axis of ``data`` aligned to ``interval``."""
        return self._axis

    @staticmethod
    def _get_interval(interval: IntervalLike, slice_index: slice) -> IntervalLike:
        """Return the sub-interval selected by a slice along the aligned axis.

        A negative step reverses the slice and flips the result to the opposite
        strand, so it stays ordered 5'->3'.

        Parameters
        ----------
        interval
            The interval-like object being sliced.
        slice_index
            The slice applied to the aligned axis.

        Raises
        ------
        IndexError
            If ``slice_index`` stops before its start, or after it with a negative step.
        KeyError
            If ``slice_index`` has a step other than ``±1``.
        """
        length = len(interval)
        start, stop, step = slice_index.indices(length)
        if abs(step) != 1:
            raise KeyError("discontinuous steps are not supported for intervals.")
        if (stop - start) * step < 0:
            raise IndexError(
                "a slice with step {} must not stop ({}) {} its start ({}).".format(
                    step, stop, "before" if step > 0 else "after", start
                )
            )

        if step > 0:
            upstream = -start
            downstream = stop - length
        else:
            upstream = -(stop + 1)
            downstream = start - length + 1
        interval = interval.expand(upstream, downstream)
        if step < 0:
            interval = interval.as_opposite_strand()
        return interval

    @staticmethod
    def _get_slice(interval: IntervalLike, interval_slice: IntervalLike) -> slice:
        """Return the aligned-axis slice that selects an interval-like key.

        A key on the opposite strand produces a reversed (negative-step) slice.

        Parameters
        ----------
        interval
            The backing interval-like object.
        interval_slice
            The interval-like key to locate within ``interval``.

        Raises
        ------
        IndexError
            If ``interval`` does not contain ``interval_slice``.
        """
        if interval_slice.strand == interval.strand:
            if not interval.contains(interval_slice):
                raise IndexError(
                    "interval {} does not contain {}".format(interval, interval_slice)
                )

            start = abs(interval_slice.end5.start - interval.end5.start)
            stop = start + len(interval_slice)
            step = None
        else:
            opp_strand = interval_slice.as_opposite_strand()
            if not interval.contains(opp_strand):
                raise IndexError(
                    "interval {} does not contain {}".format(interval, interval_slice)
                )

            if len(opp_strand) == 0:
                return slice(0, 0, -1)

            stop = abs(opp_strand.end5.start - interval.end5.start) - 1
            start = stop + len(opp_strand)
            if stop < 0:
                stop = None
            step = -1
        return slice(start, stop, step)

    @staticmethod
    def _validate_interval_list(items: list) -> None:
        """Validate a ``list`` key/item of genomic Intervals.

        Every element must be an :py:class:`~genome_kit.Interval`, and no two
        elements may overlap (a shared boundary, e.g. ``[10, 20)`` and
        ``[20, 30)``, is fine).

        Raises
        ------
        TypeError
            If any element is not an :py:class:`~genome_kit.Interval`.
        ValueError
            If any two elements overlap.
        """
        if not all(isinstance(item, Interval) for item in items):
            raise TypeError("list elements must be Interval.")
        if len(items) < 2:
            return
        if items[0].strand == "+":
            sorted_items = sorted(items, key=lambda iv: iv.start)
        else:
            sorted_items = sorted(items, key=lambda iv: -iv.end)
        for a, b in zip(sorted_items, sorted_items[1:]):
            if a.overlaps(b):
                raise ValueError(
                    "list elements must not overlap: {} overlaps {}.".format(a, b)
                )

    def _lift_key(self, key: IntervalLike) -> IntervalLike:
        """Normalize an interval-like key into the backing interval's coordinate space.

        When this IntervalData is backed by a
        :py:class:`~genome_kit.DisjointIntervalSequence` and ``key`` is a genomic
        :py:class:`~genome_kit.Interval`, the key is lifted (via
        :py:meth:`~genome_kit.DisjointIntervalSequence.lift_interval`) so that
        indexing happens in the DIS's flattened coordinate space. All other cases
        — an Interval-backed IntervalData, or a key already in the backing
        coordinate space — pass through unchanged.

        Raises
        ------
        IndexError
            If ``key`` is not fully contained within the backing DIS's segment
            (see :py:meth:`~genome_kit.DisjointIntervalSequence.lift_interval`).
        """
        if isinstance(self._interval, DisjointIntervalSequence) and isinstance(
            key, Interval
        ):
            # lift_interval raises ValueError when `key` is not contained in the
            # segment or is on a mismatched chromosome/reference genome. From the
            # indexing caller's perspective those are all "key not in this data",
            # so surface an IndexError to match the Interval-backed path.
            try:
                lifted = self._interval.lift_interval(key)
            except ValueError as ex:
                raise IndexError(str(ex)) from ex
            if lifted is None:
                raise IndexError(
                    "interval {} does not contain {}".format(self._interval, key)
                )
            return lifted
        return key

    def __getitem__(
        self, item: slice | tuple | int | IntervalLike | list[Interval]
    ) -> "IntervalData | np.ndarray | DisjointView":
        """Splice both the interval and data together.

        Slices and Interval-like keys return a new :py:class:`IntervalData` whose
        ``interval`` and ``data`` still line up. Splicing onto the opposite strand reverses
        ``data``, so index 0 always corresponds to the 5' end of the result.

        A plain ``slice`` selects a sub-range along the aligned axis; a negative step
        reverses the slice and flips the strand of the interval, so the data
        and interval stay consistent. Only steps of ``±1`` are supported.
        An integer selects a single position along the aligned axis. There is no
        interval left to align, so the result is ``data`` indexed exactly as NumPy
        would index it (dropping the aligned axis), not an IntervalData. As with
        NumPy, basic indexing returns a view, so chained writes such as
        ``interval_data[5][3] = 0`` reach the original ``data``.
        If ``axis > 0``, a plain ``slice`` or integer is ambiguous. Use a tuple that
        indexes the aligned axis explicitly instead.

        A tuple indexes ``data`` with NumPy basic indexing (integers, slices,
        ``None`` and ``Ellipsis``). Its aligned-axis entry is applied as above;
        the other entries apply to ``data`` only, and the aligned axis of the result
        moves to account for any dimensions they remove or insert. Advanced
        indexing (index arrays and masks) is not supported.

        Indexing with an Interval-like (:py:class:`~genome_kit.Interval`,
        :py:class:`~genome_kit.DisjointIntervalSequence`, ``List[Interval]``) key
        selects the portion of the data corresponding to that region,
        and the result is indexed by the key itself. The key is lifted or
        lowered to the backing coordinate space if necessary.

        Raises
        ------
        IndexError
            If ``item`` is a plain ``slice`` or integer and the aligned axis is not
            axis 0, or if the key is not well-formed.
        KeyError
            If ``item`` is a ``slice`` (or a tuple whose aligned-axis entry is a
            ``slice``) with a step other than ``±1``.
        NotImplementedError
            If ``item`` (or an entry of a tuple ``item``) is an advanced index: an
            index array, a nested sequence or a mask.
        TypeError
            If ``item`` (or an entry of a tuple ``item``) is not one of the
            supported index types, or if ``item`` is a ``list`` containing an
            element that is not an :py:class:`~genome_kit.Interval`.
        ValueError
            If ``item`` is a ``list`` containing two overlapping Intervals.

        Examples
        --------
        >>> data = np.arange(30).reshape(3, 10)
        >>> interval = Interval("chr1", "+", 100, 103, "hg19")
        >>> interval_data = IntervalData(interval, data)
        >>> interval_data[0]                   # data at the first position
        array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9])
        >>>
        >>> sub = interval_data[1:]            # drop the first position
        >>> sub.interval
        Interval("chr1", "+", 101, 103, "hg19")
        >>> len(sub)
        2
        >>>
        >>> rev = interval_data[::-1]
        >>> rev.interval.strand
        '-'
        >>>
        >>> base = Interval("chr1", "+", 100, 103, "hg19")
        >>> key = base.expand(-1, 0)           # drop one base at the 5' end
        >>> sub = interval_data[key]
        >>> sub.interval == key
        True
        """
        if isinstance(item, _INTERVAL_LIKE) or isinstance(item, list):
            return self._get_interval_like(item)
        if isinstance(item, tuple):
            return self._get_index(item)
        if isinstance(item, (slice, int, np.integer)) and not isinstance(item, bool):
            if self._axis > 0:
                raise IndexError(
                    "aligned axis {} requires multidimensional index.".format(self._axis)
                )
        return self._get_index((item,))

    def _get_index(self, item: tuple) -> "IntervalData | np.ndarray | DisjointView":
        """Return the sub-``IntervalData`` selected by a tuple of basic indices.

        If the aligned-axis entry is an integer, return ``data`` indexed by
        ``item`` instead, as NumPy would.

        Raises
        ------
        IndexError
            If ``item`` has too many indices or more than one ``Ellipsis``, or if
            an integer on the aligned axis is out of bounds.
        KeyError
            If the aligned-axis entry is a ``slice`` with a step other than ``±1``.
        NotImplementedError
            If an entry of ``item`` is an index array, a nested sequence or a mask.
        TypeError
            If an entry of ``item`` is not an integer, ``slice``, ``None`` or
            ``Ellipsis``.
        """
        layout = key_layout(item, self._data.ndim, self._axis, _SUPPORTED_KEYS)
        if layout.new_axis is None:
            # The aligned axis was dropped, so there is no interval
            # left to align: return `data` directly
            return self._data[item]
        return IntervalData(
            self._get_interval(self._interval, layout.expanded_key[layout.axis_key_index]),
            self._data[item],
            layout.new_axis,
        )

    def _get_interval_like(self, item: IntervalLike | list[Interval]) -> "IntervalData":
        """Return the sub-``IntervalData`` selected by an interval-like item.

        If ``item`` is a :py:class:`~genome_kit.DisjointIntervalSequence` or ``List``,
        the multi-region data returned from this IntervalData is presented as its
        concatenation along the aligned axis, in 5'->3' order (see
        :py:meth:`_concat_pieces`).

        Raises
        ------
        TypeError
            If ``item`` is a ``list`` containing an element that is not an
            :py:class:`~genome_kit.Interval`.
        ValueError
            If ``item`` is a ``list`` containing two overlapping Intervals.
        """
        if isinstance(item, list):
            self._validate_interval_list(item)
            dis = DisjointIntervalSequence.from_intervals(item)
            return IntervalData(dis, self._concat_pieces(dis.lower()), self._axis)

        if isinstance(self._interval, Interval) and isinstance(item, DisjointIntervalSequence):
            return IntervalData(item, self._concat_pieces(item.lower()), self._axis)

        lifted = self._lift_key(item)
        slice_index = self._get_slice(self._interval, lifted)
        if self._axis > 0:
            slices = self._data.ndim * [slice(None)]
            slices[self._axis] = slice_index
            slice_index = tuple(slices)
        return IntervalData(lifted, self._data[slice_index], self._axis)

    def _concat_pieces(self, intervals: list[Interval]) -> np.ndarray | DisjointView:
        """Fetch the data slices for ``intervals`` and join them (in order) along
        the aligned axis.

        If provided multiple intervals, the result is wrapped in a ``DisjointView``.
        """
        pieces = [self._get_interval_like(iv)._data for iv in intervals]
        # Return a DisjointView as np.concatenate creates a copy
        return pieces[0] if len(pieces) == 1 else DisjointView(self._data, pieces, self._axis)

    # The forms a value assigned via an interval-like key may take. See
    # :py:meth:`_resolve_value_form`.
    _SCALAR = "scalar"
    _BLOCK = "block"
    _POSITION = "position"

    @staticmethod
    def _value_shape(value) -> tuple | None:
        """Return ``value``'s shape, or ``None`` if it has no well-defined one
        (e.g. a ragged nested ``list``).
        """
        if hasattr(value, "shape"):
            return value.shape
        try:
            return np.shape(value)
        except ValueError:
            return None

    def _resolve_value_form(self, value, total: int) -> str:
        """Classify ``value`` against the ``total`` aligned positions selected by
        an interval-like key.

        Exactly three forms are accepted, chosen so that which axis of ``value``
        is the aligned one is never ambiguous — ``value``'s rank pins it down:

        ``"block"``
            ``value`` has ``data``'s shape with the aligned axis resized to
            ``total``, i.e. the shape :py:meth:`__getitem__` returns for the same
            key. Supplies one value per selected position.
        ``"position"``
            ``value`` has ``data``'s shape with the aligned axis removed. Describes
            a single position, and is broadcast to every selected one.
        ``"scalar"``
            ``value`` has no shape at all, and is broadcast to everything.

        A value that would otherwise reach the aligned axis only through NumPy's
        right-aligned broadcasting is rejected, since the axis it lands on depends
        on its rank rather than on the caller's intent.

        Raises
        ------
        ValueError
            If ``value`` matches none of the three forms.
        """
        shape = self._value_shape(value)
        if shape == ():
            return self._SCALAR
        data_shape = self._data.shape
        block = data_shape[: self._axis] + (total,) + data_shape[self._axis + 1 :]
        position = data_shape[: self._axis] + data_shape[self._axis + 1 :]
        if shape == block:
            return self._BLOCK
        if shape == position:
            return self._POSITION
        raise ValueError(
            f"value shape {shape if shape is not None else 'unknown'} does not fit "
            f"{total} aligned position(s): expected {block} (one value per position), "
            f"{position} (one value broadcast to every position), or a scalar."
        )

    def _normalize_to_backing_coord(self, key: IntervalLike | list[Interval]) -> list[IntervalLike]:
        """Resolve an interval-like key into the region(s) of the aligned axis it
        selects, each normalized into the backing coordinate space and ordered
        5'->3'.

        A ``list`` key is normalized through a
        :py:class:`~genome_kit.DisjointIntervalSequence`, so its elements come back
        merged where adjacent and in 5'->3' order

        Raises
        ------
        TypeError
            If ``key`` is a ``list`` containing an element that is not an
            :py:class:`~genome_kit.Interval`.
        ValueError
            If ``key`` is an empty ``list``, or a ``list`` containing two
            overlapping Intervals.
        IndexError
            If ``key`` is not contained within the backing interval.
        """
        if isinstance(key, list):
            self._validate_interval_list(key)
            key = DisjointIntervalSequence.from_intervals(key)
            return [self._lift_key(iv) for iv in key.lower()]
        if isinstance(key, DisjointIntervalSequence) and isinstance(self._interval, Interval):
            return [self._lift_key(iv) for iv in key.lower()]
        return [self._lift_key(key)]

    def _set_interval_like(self, key: IntervalLike | list[Interval], value) -> None:
        """Assign ``value`` into ``data`` at the aligned-axis region(s) selected by
        an interval-like key.

        A ``"block"`` value is split along the aligned axis, one chunk per selected
        region in 5'->3' order; the other forms are broadcast to every region.

        Raises
        ------
        TypeError
            If ``key`` is a ``list`` containing an element that is not an
            :py:class:`~genome_kit.Interval`.
        ValueError
            If ``key`` is an empty ``list`` or contains overlapping Intervals, or if
            ``value`` matches none of the accepted forms.
        IndexError
            If ``key`` is not contained within the backing interval.
        """
        keys = self._normalize_to_backing_coord(key)
        lengths = [len(interval) for interval in keys]
        form = self._resolve_value_form(value, sum(lengths))

        if form == self._BLOCK:
            value = np.array(value)  # Creates a copy incase value shares memory with self._data
            offset = 0
            for interval, length in zip(keys, lengths):
                self._set_slice(interval, self._slice_axis(value, offset, offset + length))
                offset += length
            return
        if form == self._POSITION:
            # Re-insert the aligned axis so NumPy broadcasts `value` along it;
            # left as-is it would right-align onto the trailing axes instead.
            value = np.expand_dims(value, self._axis)
        for interval in keys:
            self._set_slice(interval, value)

    def _set_slice(self, key: IntervalLike, value) -> None:
        """Assign ``value`` into ``data`` at the aligned-axis slice selected by a
        single ``key`` already normalized into the backing coordinate space.
        """
        slice_index = self._get_slice(self._interval, key)
        if self._axis > 0:
            slices = self._data.ndim * [slice(None)]
            slices[self._axis] = slice_index
            slice_index = tuple(slices)
        self._data[slice_index] = value

    def _slice_axis(self, value, start: int, stop: int):
        """Return ``value`` sliced to ``[start:stop)`` along the aligned axis
        of this IntervalData.
        """
        slices = value.ndim * [slice(None)]
        slices[self._axis] = slice(start, stop)
        return value[tuple(slices)]

    def __setitem__(self, key: slice | tuple | IntervalLike | list[Interval], value):
        """Assign into ``data`` in place.

        When setting by a ``slice``, integer or tuple key, the value is forwarded
        directly to the underlying array. Only basic indexing
        (integers, slices, ``None`` and ``Ellipsis``) is supported.

        When setting by an Interval-like key (:py:class:`~genome_kit.Interval`, a
        :py:class:`~genome_kit.DisjointIntervalSequence`, or a ``list`` of
        non-overlapping :py:class:`~genome_kit.Interval` objects), the key is first
        lifted or lowered to the backing coordinate-space, then data is assigned at
        the positions corresponding to that key. The key must be fully contained within
        the backing interval. A ``list`` of Intervals is normalized 5'->3'.

        For an interval-like ``key``, ``value`` must take one of three forms:
        ``data``'s shape with the aligned axis resized to the key's length,
            supplying one value per selected position;
        ``data``'s shape with the aligned axis removed, describing a
            single position to broadcast to every selected one;
        or a scalar.
        Any other shape raises ``ValueError`` to prevent silent bugs due to ambiguous
            assignment.

        Raises
        ------
        IndexError
            If ``key`` is a plain ``slice`` or integer and the aligned axis is not axis 0,
            if an interval-like ``key`` is not contained within ``interval``, or
            if ``key``'s indices don't match the expected shape.
        NotImplementedError
            If ``key`` (or an entry of a tuple ``key``) is an advanced index: an
            index array, a nested sequence or a mask.
        TypeError
            If ``key`` (or an entry of a tuple ``key``) is not one of the supported
            index types, or if ``key`` is a ``list`` containing an element that is
            not an :py:class:`~genome_kit.Interval`.
        ValueError
            If ``key`` is an empty ``list`` or a ``list`` containing two
            overlapping Intervals, or if ``value`` matches none of the accepted
            forms.

        Examples
        --------
        >>> interval_data[0] = -interval_data[0]
        >>>
        >>> base = Interval("chr1", "+", 100, 103, "hg19")
        >>> data = np.arange(30).reshape(3, 10)
        >>> interval_data = IntervalData(base, data.copy())
        >>> interval_data[base.expand(-1, 0)] = 0    # zero out all but the first position
        >>>
        >>> exons = [Interval("chr1", "+", 100, 102, "hg19"),
        ...          Interval("chr1", "+", 104, 106, "hg19")]
        >>> base = Interval("chr1", "+", 100, 106, "hg19")
        >>> interval_data = IntervalData(base, np.zeros((6, 10), dtype=int))
        >>> interval_data[exons] = np.arange(40).reshape(4, 10)   # one value per position
        >>> interval_data[exons] = np.arange(10)                  # one row, to all selected positions
        >>> interval_data[exons] = 0                              # scalar
        """
        if isinstance(key, _INTERVAL_LIKE) or isinstance(key, list):
            self._set_interval_like(key, value)
            return
        if isinstance(key, (slice, int, np.integer)) and not isinstance(key, bool):
            if self._axis > 0:
                raise IndexError(
                    "aligned axis {} requires multidimensional index.".format(self._axis)
                )
        # Only to reject unsupported keys, as NumPy would accept them.
        key_layout(
            key if isinstance(key, tuple) else (key,), self._data.ndim, self._axis, _SUPPORTED_KEYS
        )
        self._data[key] = value

    def __repr__(self):
        """Return a human-readable representation."""
        return "IntervalData({}, {}, {})".format(
            repr(self._interval), repr(self._data), repr(self._axis)
        )

    def __str__(self):
        """Return the data type together with the interval it is indexed by."""
        return "<{} indexed by <{}>>".format(type(self._data), self._interval)
