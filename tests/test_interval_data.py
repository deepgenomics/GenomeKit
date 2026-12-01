from copy import deepcopy
from genome_kit import Interval, IntervalData
from genome_kit.diseq import DisjointIntervalSequence
from tests import MiniGenome
import numpy as np
import os
import tempfile
import unittest
import warnings

nucleotide_complement = str.maketrans('ACGT', 'TGCA')
REFG = "hg19.mini"


def _assert_writes_back(interval_data, accessed, original_data, *regions):
    """Assert a write through ``accessed`` lands in ``original_data``, the data array
    backing ``interval_data``.

    ``regions`` are the views of ``original_data`` that ``accessed`` was taken from,
    in 5'->3' order. Every position in them must take the written value, every
    other position must stay unchanged, and ``interval_data`` must read back
    ``original_data``. ``original_data`` is restored afterwards.
    """
    before = original_data.copy()
    # Integer keys on the aligned axis return plain data, with no aligned axis.
    axis = getattr(accessed, "axis", 0)
    # Each x becomes -1 - x (0 -> -1, 5 -> -6, ...). Every new value differs from
    # every original non-negative value, so a misplaced write can't hide.
    assigned_values = -1 - np.concatenate(regions, axis=axis)
    try:
        accessed[...] = assigned_values
        np.testing.assert_array_equal(assigned_values, np.concatenate(regions, axis=axis))
        assert np.count_nonzero(original_data != before) == assigned_values.size
        np.testing.assert_array_equal(original_data, interval_data.data)
    finally:
        original_data[...] = before


def _make_intervals(specs, refg=REFG):
    """Build Intervals from a list of ``(chrom, strand, start, end)`` specs."""
    return [
        Interval(chrom, strand, start, end, refg) for chrom, strand, start, end in specs
    ]


def _dis_cases(length):
    """Return ``(label, dis)`` pairs realizing a ``length``-base segment in
    several :py:class:`~genome_kit.DisjointIntervalSequence` configurations.
    """
    cases = []
    for strand in ("+", "-"):
        # Contiguous segment interior to a single coord interval, with room to
        # expand/contract on both sides.
        single = _make_intervals([("chr1", strand, 100, 200)])
        cases.append(
            (
                f"single_{strand}_coord_iv",
                DisjointIntervalSequence(single, start=50, end=50 + length),
            )
        )
        cases.append(
            (
                f"single_{strand}_coord_iv_dis_off_coord_strand",
                DisjointIntervalSequence(single, start=50, end=50 + length, on_coordinate_strand=False),
            )
        )
    if length >= 2:
        for strand in ("+", "-"):
            # Two coord intervals with a gap. The first is 10 bases, so a segment
            # starting at index 9 straddles the internal boundary at index 10.
            double_coord_iv = _make_intervals(
                [("chr1", strand, 100, 110), ("chr1", strand, 200, 210)]
            )
            cases.append(
                (
                    f"spans_2_{strand}_coord_ivs",
                    DisjointIntervalSequence(double_coord_iv, start=9, end=9 + length),
                )
            )
    return cases


def _slice_index_cases(num_bases):
    """Slice-index cases exercised by the ``[start:stop:step]`` tests."""
    return [('empty', dict(start=0, stop=0)),
            ('none', dict()),
            ('full', dict(start=0, stop=num_bases, step=1)),
            ('stop_full', dict(stop=num_bases)),
            ('stop_middle', dict(stop=1)),
            ('stop_after_range', dict(stop=num_bases * 2)),
            ('stop_negative', dict(stop=-1)),
            ('stop_negative_before_range', dict(stop=-(num_bases * 2))),
            ('start_full', dict(start=0)),
            ('start_middle', dict(start=1)),
            ('start_after_range', dict(start=num_bases * 2)),
            ('start_negative', dict(start=-1)),
            ('start_negative_before_range', dict(start=-(num_bases * 2))),
            ('step_forward', dict(step=1)),
            ('step_reverse', dict(step=-1)),
            ('step_discontinuous', dict(step=2, throws=True)),
            ('reverse_segment', dict(start=1, step=-1)),
            ('reverse_negative_segment', dict(start=-1, stop=1, step=-1)),
            ('reverse_outside_range', dict(start=num_bases * 2, stop=-(num_bases * 2), step=-1))]


class TestIntervalData(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.genome = MiniGenome(REFG)

    def test_same_dimension(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)
        self.assertEqual(len(interval), len(interval_data))
        self.assertEqual(interval, interval_data._interval)
        np.testing.assert_equal(data, [x for x in interval_data])

    def test_same_dimension_dis(self):
        data = np.arange(0, 30).reshape(3, 10)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                self.assertEqual(len(dis), len(interval_data))
                self.assertEqual(dis, interval_data._interval)
                np.testing.assert_equal(data, [x for x in interval_data])

    def test_empty(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval_data = IntervalData(position, [])
        self.assertEqual(0, len(interval_data))
        self.assertEqual(0, len([x for x in interval_data]))

    def test_empty_dis(self):
        for name, dis in _dis_cases(0):
            with self.subTest(name):
                interval_data = IntervalData(dis, [])
                self.assertEqual(0, len(interval_data))
                self.assertEqual(0, len([x for x in interval_data]))

    def test_invalid_dimension(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        with self.assertRaises(ValueError):
            IntervalData(position.expand(1), [1])

    def test_invalid_dimension_dis(self):
        for name, dis in _dis_cases(2):
            with self.subTest(name):
                with self.assertRaises(ValueError):
                    IntervalData(dis, [1])

    def test_list_data_converted_to_np_array(self):
        backing = Interval('chr1', '+', 100, 106, self.genome)
        key = [
            Interval('chr1', '+', 100, 101, self.genome),
            Interval('chr1', '+', 103, 105, self.genome),
        ]
        # backing covers rows 0-5 (chr1:100-106); key selects rows 0 and 3-4.
        # data is a plain list: [[0, 0], [1, 1], [2, 2], [3, 3], [4, 4], [5, 5]]
        data = [[i, i] for i in range(len(backing))]
        for name, value, expected in [
            ("block", [[9, 9], [8, 8], [7, 7]], [[9, 9], [8, 8], [7, 7]]),
            ("position", [9, 9], [[9, 9]] * 3),
            ("scalar", 9, [[9, 9]] * 3),
        ]:
            with self.subTest(name):
                interval_data = IntervalData(backing, deepcopy(data))
                self.assertIsInstance(interval_data.data, np.ndarray)
                # block:    rows 0, 3, 4 = [9, 9], [8, 8], [7, 7]
                # position: [9, 9] is broadcast to rows 0, 3, 4
                # scalar:   9 is broadcast to every element of rows 0, 3, 4
                interval_data[key] = value
                self.assertEqual((len(backing), 2), interval_data.data.shape)
                np.testing.assert_array_equal(interval_data.data[[0, 3, 4]], expected)
                # Rows outside the key keep their values: [1, 1], [2, 2], [5, 5].
                np.testing.assert_array_equal(
                    interval_data.data[[1, 2, 5]], [data[1], data[2], data[5]]
                )

    def test_non_interval_backing_rejected(self):
        with self.assertRaises(TypeError):
            IntervalData("chr1:100-103", np.zeros(3))

    def test_outside_range(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)
        with self.assertRaises(IndexError):
            interval_data[len(data)]

    def test_outside_range_dis(self):
        data = np.arange(0, 30).reshape(3, 10)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                with self.assertRaises(IndexError):
                    interval_data[len(data)]

    def test_get_index(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)
        for index, start in [(1, 1), (-1, 2), (np.int64(0), 0)]:
            with self.subTest(index=index):
                indexed = interval_data[index]
                self.assertIsInstance(indexed, np.ndarray)
                np.testing.assert_equal(data[index], indexed)
                _assert_writes_back(interval_data, indexed, data, data[start])

    def test_get_index_negative_strand(self):
        interval = Interval('chr1', '-', 100, 103, self.genome)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)
        # Integer keys follow data order on either strand: [0] is data row 0.
        indexed = interval_data[0]
        np.testing.assert_equal(data[0], indexed)
        _assert_writes_back(interval_data, indexed, data, data[0])

    def test_get_index_dis(self):
        data = np.arange(0, 30).reshape(3, 10)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                # [-1] is the last data row (row 2), even when the DIS spans several regions.
                indexed = interval_data[-1]
                self.assertIsInstance(indexed, np.ndarray)
                np.testing.assert_equal(data[2], indexed)
                _assert_writes_back(interval_data, indexed, data, data[2])

    def test_iter(self):
        interval = Interval('chr1', '+', 100, 103, self.genome)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)
        items = [x for x in interval_data]
        self.assertEqual(len(interval_data), len(items))
        for i, item in enumerate(items):
            self.assertIsInstance(item, np.ndarray)
            np.testing.assert_equal(data[i], item)
            _assert_writes_back(interval_data, item, data, data[i])

    def test_iter_dis(self):
        data = np.arange(0, 30).reshape(3, 10)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                items = [x for x in IntervalData(dis, data)]
                np.testing.assert_equal(list(data), items)

    def test_iter_disjoint_view(self):
        base = Interval('chr1', '+', 100, 106, self.genome)
        data = np.arange(0, 60).reshape(6, 10)
        # The exons are data rows 0-1 and 4-5, so sub is backed by a DisjointView.
        exons = [Interval('chr1', '+', 100, 102, self.genome), Interval('chr1', '+', 104, 106, self.genome)]
        sub = IntervalData(base, data)[exons]
        items = [x for x in sub]
        np.testing.assert_equal([data[0], data[1], data[4], data[5]], items)
        # items[2] is a view of data row 4, so this sets data[4] to all -1.
        items[2][...] = -1
        np.testing.assert_equal(-1, data[4])

    def test_chained_index(self):
        interval = Interval('chr1', '+', 100, 110, self.genome)
        data = np.arange(10 * 4 * 3 * 2).reshape(10, 4, 3, 2)
        interval_data = IntervalData(interval, data)
        np.testing.assert_equal(data[5][3][2], interval_data[5][3][2])

        value = [-1, -2]
        expected = data.copy()
        expected[5][3][2] = value
        interval_data[5][3][2] = value
        np.testing.assert_equal(expected, data)
        np.testing.assert_equal(expected, interval_data.data)

    def test_get_slice_stop_past_start(self):
        interval = Interval('chr1', '+', 100, 107, self.genome)
        data = np.arange(7)
        interval_data = IntervalData(interval, data)
        # NumPy returns an empty array for each of these. There's no interval for
        # a slice that stops on the wrong side of its start, so IntervalData raises
        keys = [
            slice(5, 2), slice(-1, 1), (slice(3, 2),),
            slice(1, -1, -1), slice(2, 5, -1), (slice(2, 3, -1),),
        ]
        for key in keys:
            with self.subTest(key=key):
                with self.assertRaises(IndexError):
                    interval_data[key]

    def test_get_empty_slice(self):
        # 0-length slices are valid since 0-length intervals are valid
        interval = Interval('chr1', '+', 100, 107, self.genome)
        data = np.arange(7)
        interval_data = IntervalData(interval, data)
        sliced = interval_data[3:3]
        self.assertEqual(0, len(sliced))
        self.assertEqual(Interval('chr1', '+', 103, 103, self.genome), sliced.interval)
        np.testing.assert_equal(data[3:3], sliced.data)

        # A negative step flips the strand, so the empty interval is on '-'
        sliced = interval_data[3:3:-1]
        self.assertEqual(0, len(sliced))
        self.assertEqual(Interval('chr1', '-', 104, 104, self.genome), sliced.interval)
        np.testing.assert_equal(data[3:3:-1], sliced.data)

    def test_ndarray_subclass_unsupported(self):
        # ndarray subclasses (masked, matrix, record, memmap) are rejected
        interval = Interval('chr1', '+', 100, 103, self.genome)
        with warnings.catch_warnings():
            # np.matrix is pending deprecation.
            warnings.simplefilter('ignore', PendingDeprecationWarning)
            matrix = np.matrix([[1], [2], [3]])
        subclassed = [
            np.ma.array([1, 2, 3], mask=[False, True, False]),
            matrix,
            np.rec.array([(1,), (2,), (3,)], dtype=[('a', int)]),
        ]
        with tempfile.TemporaryDirectory() as directory:
            subclassed.append(
                np.memmap(os.path.join(directory, 'data'), dtype=int, mode='w+', shape=(3,))
            )
            for data in subclassed:
                with self.subTest(type(data).__name__):
                    with self.assertRaises(NotImplementedError):
                        IntervalData(interval, data)
            # Release the memmap before the directory is removed.
            del subclassed, data

    def test_data_types(self):
        interval = Interval('chr1', '+', 100, 103, self.genome)
        for data in [[1, 2, 3], (1, 2, 3), range(1, 4)]:
            with self.subTest(type(data).__name__):
                interval_data = IntervalData(interval, data)
                self.assertIs(type(interval_data.data), np.ndarray)
                np.testing.assert_equal([1, 2, 3], interval_data.data)
        for data in [{1, 2, 3}, 'abc', {0: 1, 1: 2, 2: 3}, iter([1, 2, 3])]:
            with self.subTest(type(data).__name__):
                with self.assertRaises(TypeError):
                    IntervalData(interval, data)

    def test_get_ellipsis(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)
        sliced = interval_data[...]
        self.assertEqual(interval, sliced.interval)
        np.testing.assert_equal(data, sliced.data)
        _assert_writes_back(interval_data, sliced, data, data)

    def test_get_advanced_key(self):
        # Advanced indexing (index arrays and masks) is not implemented, on any axis.
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)
        keys = [
            np.array([2, 0]), np.array([True, False, True]), data > 5, True, np.True_,
            (0, [1, 2]), (slice(1, None), [0, 4]), (slice(None), data[0] > 4),
        ]
        for key in keys:
            with self.subTest(key=key):
                with self.assertRaises(NotImplementedError):
                    interval_data[key]

    def test_get_unsupported_key(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        interval_data = IntervalData(interval, np.arange(0, 30).reshape(3, 10))
        for key in ['chr1', 1.5, (0, 'chr1')]:
            with self.subTest(key=key):
                with self.assertRaises(TypeError):
                    interval_data[key]

    def test_set_unsupported_key(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)
        for key in [np.array([2, 0]), data > 5, True, (slice(1, None), [0, 4])]:
            with self.subTest(key=key):
                with self.assertRaises(NotImplementedError):
                    interval_data[key] = 0
        for key in ['chr1', (0, 1.5)]:
            with self.subTest(key=key):
                with self.assertRaises(TypeError):
                    interval_data[key] = 0
        np.testing.assert_equal(np.arange(0, 30).reshape(3, 10), data)

    def test_too_many_indices(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)
        with self.assertRaises(IndexError):
            interval_data[0, 0, 0]
        with self.assertRaises(IndexError):
            interval_data[..., 0, ...]

    def test_set(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, deepcopy(data))
        interval_data[0] = -interval_data[0]
        np.testing.assert_equal(-data[0], interval_data[0])

    def test_set_dis(self):
        data = np.arange(0, 30).reshape(3, 10)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, deepcopy(data))
                interval_data[0] = -interval_data[0]
                np.testing.assert_equal(-data[0], interval_data[0])

    def test_data_read_only_does_not_affect_backing_array(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        # data = [[ 0,  1, ...,  9],
        #         [10, 11, ..., 19],
        #         [20, 21, ..., 29]]
        data = np.arange(0, 30).reshape(3, 10)
        interval_data = IntervalData(interval, data)

        view = interval_data.data
        self.assertFalse(view.flags.writeable)
        with self.assertRaises(ValueError):
            view[0, 0] = 1

        self.assertTrue(data.flags.writeable)
        interval_data[0] = -1
        np.testing.assert_equal([-1] * 10, interval_data[0])

    def test_set_after_single_piece_concat(self):
        base = Interval('chr1', '+', 100, 106, self.genome)
        piece = Interval('chr1', '+', 101, 103, self.genome)
        keys = {
            'list': [piece],
            'dis': DisjointIntervalSequence.from_intervals([piece]),
        }
        for name, key in keys.items():
            with self.subTest(name):
                interval_data = IntervalData(base, np.zeros((6, 4), dtype=int))
                sub: IntervalData = interval_data[key]
                # sub row 0 is backing row 1, so this sets data[1] = [1, 1, 1, 1].
                sub[0] = 1
                np.testing.assert_equal(np.ones(4), sub[0])
                np.testing.assert_equal(np.ones(4), interval_data[1])


class TestIntervalDataSliceIndex(unittest.TestCase):
    num_bases = 3

    @classmethod
    def setUpClass(cls):
        cls.genome = MiniGenome(REFG)

    def test_slice_index(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        dna = self.genome.dna(interval)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, data)

        for name, kwargs in _slice_index_cases(self.num_bases):
            with self.subTest(name):
                start = kwargs.get('start')
                stop = kwargs.get('stop')
                step = kwargs.get('step')
                if kwargs.get('throws'):
                    with self.assertRaises(KeyError):
                        interval_data[start:stop:step]
                else:
                    sliced = interval_data[start:stop:step]
                    expected_dna = dna[start:stop:step]
                    if step is not None and step < 0:
                        expected_dna = expected_dna.translate(nucleotide_complement)
                    self.assertEqual(expected_dna, self.genome.dna(sliced.interval))
                    np.testing.assert_equal(
                        [x for x in data[start:stop:step]], [x for x in sliced]
                    )
                    _assert_writes_back(interval_data, sliced, data, data[start:stop:step])

    def test_slice_index_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)

        for dis_name, dis in _dis_cases(self.num_bases):
            interval_data = IntervalData(dis, data)
            dna = dis.dna()
            for name, kwargs in _slice_index_cases(self.num_bases):
                with self.subTest(f"{dis_name}:{name}"):
                    start = kwargs.get('start')
                    stop = kwargs.get('stop')
                    step = kwargs.get('step')
                    if kwargs.get('throws'):
                        with self.assertRaises(KeyError):
                            interval_data[start:stop:step]
                    else:
                        sliced = interval_data[start:stop:step]
                        expected_dna = dna[start:stop:step]
                        if step is not None and step < 0:
                            expected_dna = expected_dna.translate(nucleotide_complement)
                        self.assertEqual(expected_dna, sliced.interval.dna())
                        np.testing.assert_equal(
                            [x for x in data[start:stop:step]], [x for x in sliced]
                        )
                        _assert_writes_back(interval_data, sliced, data, data[start:stop:step])

    def test_negative_strand_negative_step(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases).as_opposite_strand()
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        start = None
        stop = 1
        step = -1  # Will flip the strand and reverse the slice
        parent = IntervalData(interval, data)
        interval_data = parent[start:stop:step]
        dna = self.genome.dna(interval)[start:stop:step].translate(nucleotide_complement)
        expected_data = data[start:stop:step]
        self.assertEqual(dna, self.genome.dna(interval_data.interval))
        np.testing.assert_equal([x for x in expected_data], [x for x in interval_data])
        _assert_writes_back(parent, interval_data, data, data[start:stop:step])

    def test_negative_strand_negative_step_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        start = None
        stop = 1
        step = -1  # Will flip the strand and reverse the slice
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                backing = dis.as_opposite_strand()
                parent = IntervalData(backing, data)
                interval_data = parent[start:stop:step]
                dna = backing.dna()[start:stop:step].translate(nucleotide_complement)
                expected_data = data[start:stop:step]
                self.assertEqual(dna, interval_data.interval.dna())
                np.testing.assert_equal(
                    [x for x in expected_data], [x for x in interval_data]
                )
                _assert_writes_back(parent, interval_data, data, data[start:stop:step])

    def test_negative_strand(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases).as_opposite_strand()
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        start = 2
        stop = None
        step = 1
        parent = IntervalData(interval, data)
        interval_data = parent[start:stop:step]
        dna = self.genome.dna(interval)[start:stop:step]
        expected_data = data[start:stop:step]
        self.assertEqual(dna, self.genome.dna(interval_data.interval))
        np.testing.assert_equal([x for x in expected_data], [x for x in interval_data])
        _assert_writes_back(parent, interval_data, data, data[start:stop:step])

    def test_negative_strand_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        start = 2
        stop = None
        step = 1
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                backing = dis.as_opposite_strand()
                parent = IntervalData(backing, data)
                interval_data = parent[start:stop:step]
                dna = backing.dna()[start:stop:step]
                expected_data = data[start:stop:step]
                self.assertEqual(dna, interval_data.interval.dna())
                np.testing.assert_equal(
                    [x for x in expected_data], [x for x in interval_data]
                )
                _assert_writes_back(parent, interval_data, data, data[start:stop:step])


class TestIntervalDataSliceInterval(unittest.TestCase):
    num_bases = 3

    @classmethod
    def setUpClass(cls):
        cls.genome = MiniGenome(REFG)

    def test_empty(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, data)
        sliced = interval_data[position]
        self.assertEqual(position, sliced.interval)
        self.assertEqual(0, len([x for x in sliced]))
        _assert_writes_back(interval_data, sliced, data, data[0:0])

    def test_empty_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                sliced = interval_data[dis.end5]
                self.assertEqual(dis.end5, sliced.interval)
                self.assertEqual(0, len([x for x in sliced]))
                _assert_writes_back(interval_data, sliced, data, data[0:0])

    def test_empty_opposite_strand(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                position = Interval('chr1', strand, 100, 100, self.genome)
                interval = position.expand(0, self.num_bases)
                key = interval.end5.as_opposite_strand()
                interval_data = IntervalData(interval, deepcopy(data))
                sliced = interval_data[key]
                self.assertEqual(key, sliced.interval)
                self.assertEqual(0, len(sliced))
                self.assertEqual((0, 10), sliced.data.shape)
                interval_data[key] = -1
                np.testing.assert_array_equal(data, interval_data.data)

    def test_empty_opposite_strand_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                key = dis.end5.as_opposite_strand()
                interval_data = IntervalData(dis, deepcopy(data))
                sliced = interval_data[key]
                self.assertEqual(key, sliced.interval)
                self.assertEqual(0, len(sliced))
                self.assertEqual((0, 10), sliced.data.shape)
                interval_data[key] = -1
                np.testing.assert_array_equal(data, interval_data.data)

    def test_full(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, data)
        sliced = interval_data[interval]
        self.assertEqual(interval, sliced.interval)
        np.testing.assert_equal(data, [x for x in sliced])
        _assert_writes_back(interval_data, sliced, data, data)

    def test_full_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                sliced = interval_data[dis]
                self.assertEqual(dis, sliced.interval)
                np.testing.assert_equal(data, [x for x in sliced])
                _assert_writes_back(interval_data, sliced, data, data)

    def test_dis_key_on_interval_backed(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, data)
        key = DisjointIntervalSequence([interval], start=1, end=self.num_bases)
        sliced = interval_data[key]
        self.assertEqual(key, sliced.interval)
        np.testing.assert_equal(data[1:, :], sliced.data)
        _assert_writes_back(interval_data, sliced, data, data[1:, :])

    def test_dis_key_on_interval_backed_multi_region(self):
        # DIS spans two coord intervals with a gap between them; lowering it
        # against Interval-backed data must fetch (and concatenate) each
        # genomic sub-interval's data separately, skipping the gap.
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, data)
        key = DisjointIntervalSequence([e1, e2], start=0, end=10)
        sliced = interval_data[key]
        self.assertEqual(key, sliced.interval)
        np.testing.assert_equal(
            np.concatenate([data[0:5, :], data[100:105, :]]), sliced.data
        )
        _assert_writes_back(interval_data, sliced, data, data[0:5, :], data[100:105, :])

    def test_list_key_on_interval_backed(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, data)
        key = [
            Interval('chr1', '+', 101, 102, self.genome),
            Interval('chr1', '+', 102, 103, self.genome),
        ]
        sliced = interval_data[key]
        np.testing.assert_equal(data[1:, :], sliced.data)
        _assert_writes_back(interval_data, sliced, data, data[1:, :])

    def test_list_key_on_dis_backed(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        single = _make_intervals([("chr1", "+", 100, 200)])
        dis = DisjointIntervalSequence(single, start=50, end=50 + self.num_bases)
        interval_data = IntervalData(dis, data)
        key = [
            Interval("chr1", "+", 151, 152, self.genome),
            Interval("chr1", "+", 152, 153, self.genome),
        ]
        sliced = interval_data[key]
        np.testing.assert_equal(data[1:, :], sliced.data)
        _assert_writes_back(interval_data, sliced, data, data[1:, :])

    def test_list_key_multi_region(self):
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, data)
        sliced = interval_data[[e1, e2]]
        np.testing.assert_equal(
            np.concatenate([data[0:5, :], data[100:105, :]]), sliced.data
        )
        _assert_writes_back(interval_data, sliced, data, data[0:5, :], data[100:105, :])

    def test_list_key_invalid_element(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, data)
        key = [Interval('chr1', '+', 101, 102, self.genome), slice(0, 1)]
        with self.assertRaises(TypeError):
            interval_data[key]

    def test_list_key_overlapping(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, data)
        key = [
            Interval('chr1', '+', 100, 102, self.genome),
            Interval('chr1', '+', 101, 103, self.genome),
        ]
        with self.assertRaises(ValueError):
            interval_data[key]

    def test_list_key_overlapping_unordered(self):
        # a and c overlap; b sits elsewhere and overlaps neither
        backing = Interval('chr1', '+', 100, 215, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, data)
        a = Interval('chr1', '+', 100, 110, self.genome)
        b = Interval('chr1', '+', 200, 210, self.genome)
        c = Interval('chr1', '+', 105, 115, self.genome)
        with self.assertRaises(ValueError):
            interval_data[[a, b, c]]

    def test_outside_range(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, data)
        with self.assertRaises(IndexError):
            interval_data[interval.shift(1)]

    def test_outside_range_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                with self.assertRaises(IndexError):
                    interval_data[dis.shift(1)]

    def test_opposite_strand_outside_range(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, data)
        # The backing is chr1:+100-103. The key is chr1:-101-104: it runs one base
        # past the backing's end and is on the other strand, so it has no data.
        with self.assertRaises(IndexError):
            interval_data[interval.shift(1).as_opposite_strand()]

    def test_key_on_different_chromosome_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                key = Interval('chr2', dis.strand, 150, 150 + self.num_bases, self.genome)
                with self.assertRaises(IndexError):
                    interval_data[key]

    def test_start_middle(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        base = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(base, data)
        interval = base.expand(-1, 0)
        sliced = interval_data[interval]
        self.assertEqual(interval, sliced.interval)
        np.testing.assert_equal(data[1:], [x for x in sliced])
        _assert_writes_back(interval_data, sliced, data, data[1:])

    def test_start_middle_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                key = dis.expand(-1, 0)
                sliced = interval_data[key]
                self.assertEqual(key, sliced.interval)
                np.testing.assert_equal(data[1:], [x for x in sliced])
                _assert_writes_back(interval_data, sliced, data, data[1:])

    def test_end_middle(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        base = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(base, data)
        interval = base.expand(0, -1)
        sliced = interval_data[interval]
        self.assertEqual(interval, sliced.interval)
        np.testing.assert_equal(data[:-1], [x for x in sliced])
        _assert_writes_back(interval_data, sliced, data, data[:-1])

    def test_end_middle_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                key = dis.expand(0, -1)
                sliced = interval_data[key]
                self.assertEqual(key, sliced.interval)
                np.testing.assert_equal(data[:-1], [x for x in sliced])
                _assert_writes_back(interval_data, sliced, data, data[:-1])

    def test_reverse_full(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        base = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(base, data)
        interval = base.as_opposite_strand()
        sliced = interval_data[interval]
        self.assertEqual(interval, sliced.interval)
        np.testing.assert_equal(data[::-1], [x for x in sliced])
        _assert_writes_back(interval_data, sliced, data, data[::-1])

    def test_reverse_full_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                key = dis.as_opposite_strand()
                sliced = interval_data[key]
                self.assertEqual(key, sliced.interval)
                np.testing.assert_equal(data[::-1], [x for x in sliced])
                _assert_writes_back(interval_data, sliced, data, data[::-1])

    def test_reverse_start_middle(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        base = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(base, data)
        interval = base.as_opposite_strand().expand(-1, 0)
        sliced = interval_data[interval]
        self.assertEqual(interval, sliced.interval)
        np.testing.assert_equal(data[-2::-1], [x for x in sliced])
        _assert_writes_back(interval_data, sliced, data, data[-2::-1])

    def test_reverse_start_middle_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                key = dis.as_opposite_strand().expand(-1, 0)
                sliced = interval_data[key]
                self.assertEqual(key, sliced.interval)
                np.testing.assert_equal(data[-2::-1], [x for x in sliced])
                _assert_writes_back(interval_data, sliced, data, data[-2::-1])

    def test_reverse_end_middle(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        base = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(base, data)
        interval = base.as_opposite_strand().expand(0, -1)
        sliced = interval_data[interval]
        self.assertEqual(interval, sliced.interval)
        np.testing.assert_equal(data[:0:-1], [x for x in sliced])
        _assert_writes_back(interval_data, sliced, data, data[:0:-1])

    def test_reverse_end_middle_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, data)
                key = dis.as_opposite_strand().expand(0, -1)
                sliced = interval_data[key]
                self.assertEqual(key, sliced.interval)
                np.testing.assert_equal(data[:0:-1], [x for x in sliced])
                _assert_writes_back(interval_data, sliced, data, data[:0:-1])

    def test_negative_strand(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases).as_opposite_strand()
        data = tuple(range(len(interval)))  # tuple to force evaluation
        interval_data = IntervalData(interval, data)
        np.testing.assert_equal(interval_data[interval.end5.expand(0, 1)].data, data[:1])
        np.testing.assert_equal(interval_data[interval].data, data)
        array = interval_data._data
        _assert_writes_back(
            interval_data, interval_data[interval.end5.expand(0, 1)], array, array[:1]
        )
        _assert_writes_back(interval_data, interval_data[interval], array, array)

    def test_negative_strand_dis(self):
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                backing = dis.as_opposite_strand()
                data = tuple(range(len(backing)))  # tuple to force evaluation
                interval_data = IntervalData(backing, data)
                np.testing.assert_equal(
                    interval_data[backing.end5.expand(0, 1)].data, data[:1]
                )
                np.testing.assert_equal(interval_data[backing].data, data)
                array = interval_data._data
                _assert_writes_back(
                    interval_data, interval_data[backing.end5.expand(0, 1)], array, array[:1]
                )
                _assert_writes_back(interval_data, interval_data[backing], array, array)

    def test_set_data(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, deepcopy(data))
        interval_data[interval.expand(-1, 0)] = 0
        np.testing.assert_array_equal(
            interval_data._data[1:, :], np.zeros_like(interval_data._data[1:, :])
        )
        np.testing.assert_array_equal(interval_data._data[:1, :], data[:1, :])

    def test_set_data_dis_key_on_interval_backed(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, deepcopy(data))
        key = DisjointIntervalSequence([interval], start=1, end=self.num_bases)
        interval_data[key] = 0
        np.testing.assert_array_equal(
            interval_data._data[1:, :], np.zeros_like(interval_data._data[1:, :])
        )
        np.testing.assert_array_equal(interval_data._data[:1, :], data[:1, :])

    def test_set_data_dis(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for name, dis in _dis_cases(self.num_bases):
            with self.subTest(name):
                interval_data = IntervalData(dis, deepcopy(data))
                interval_data[dis.expand(-1, 0)] = 0
                np.testing.assert_array_equal(
                    interval_data._data[1:, :],
                    np.zeros_like(interval_data._data[1:, :]),
                )
                np.testing.assert_array_equal(interval_data._data[:1, :], data[:1, :])

    def test_set_data_dis_key_on_interval_backed_multi_region(self):
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        key = DisjointIntervalSequence([e1, e2], start=0, end=10)
        interval_data[key] = 0

        zeroed_mask = np.zeros(len(backing), dtype=bool)
        zeroed_mask[0:5] = True
        zeroed_mask[100:105] = True
        np.testing.assert_array_equal(
            interval_data._data[zeroed_mask], np.zeros_like(interval_data._data[zeroed_mask])
        )
        np.testing.assert_array_equal(interval_data._data[~zeroed_mask], data[~zeroed_mask])

    def test_set_data_dis_key_on_interval_backed_multi_region_array_value(self):
        # value's length matches the combined length of the DIS's lowered
        # sub-intervals, so it should be split per sub-interval rather than
        # broadcast whole into each one.
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        key = DisjointIntervalSequence([e1, e2], start=0, end=10)
        value = -np.arange(1, 10 * 10 + 1).reshape(10, 10)
        interval_data[key] = value

        np.testing.assert_array_equal(interval_data._data[0:5, :], value[0:5, :])
        np.testing.assert_array_equal(interval_data._data[100:105, :], value[5:10, :])
        untouched_mask = np.ones(len(backing), dtype=bool)
        untouched_mask[0:5] = False
        untouched_mask[100:105] = False
        np.testing.assert_array_equal(interval_data._data[untouched_mask], data[untouched_mask])

    def test_set_list_key_on_interval_backed(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, deepcopy(data))
        key = [
            Interval('chr1', '+', 101, 102, self.genome),
            Interval('chr1', '+', 102, 103, self.genome),
        ]
        interval_data[key] = 0
        np.testing.assert_array_equal(
            interval_data._data[1:, :], np.zeros_like(interval_data._data[1:, :])
        )
        np.testing.assert_array_equal(interval_data._data[:1, :], data[:1, :])

    def test_set_list_key_on_dis_backed(self):
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        single = _make_intervals([("chr1", "+", 100, 200)])
        dis = DisjointIntervalSequence(single, start=50, end=50 + self.num_bases)
        interval_data = IntervalData(dis, deepcopy(data))
        key = [
            Interval("chr1", "+", 151, 152, self.genome),
            Interval("chr1", "+", 152, 153, self.genome),
        ]
        interval_data[key] = 0
        np.testing.assert_array_equal(
            interval_data._data[1:, :], np.zeros_like(interval_data._data[1:, :])
        )
        np.testing.assert_array_equal(interval_data._data[:1, :], data[:1, :])

    def test_set_list_key_multi_region(self):
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        interval_data[[e1, e2]] = 0

        zeroed_mask = np.zeros(len(backing), dtype=bool)
        zeroed_mask[0:5] = True
        zeroed_mask[100:105] = True
        np.testing.assert_array_equal(
            interval_data._data[zeroed_mask], np.zeros_like(interval_data._data[zeroed_mask])
        )
        np.testing.assert_array_equal(interval_data._data[~zeroed_mask], data[~zeroed_mask])

    def test_set_list_key_multi_region_array_value(self):
        # value's length matches the combined length of the list's elements,
        # so it should be split per element rather than broadcast whole into
        # each one.
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        value = -np.arange(1, 10 * 10 + 1).reshape(10, 10)
        interval_data[[e1, e2]] = value

        np.testing.assert_array_equal(interval_data._data[0:5, :], value[0:5, :])
        np.testing.assert_array_equal(interval_data._data[100:105, :], value[5:10, :])
        untouched_mask = np.ones(len(backing), dtype=bool)
        untouched_mask[0:5] = False
        untouched_mask[100:105] = False
        np.testing.assert_array_equal(interval_data._data[untouched_mask], data[untouched_mask])

    def test_set_list_key_invalid_value_shape(self):
        # value's length along the aligned axis (7) doesn't match the
        # combined length of the list's elements (10), so the up-front shape
        # check should raise before any assignment.
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        value = np.zeros((7, 10))
        with self.assertRaises(ValueError):
            interval_data[[e1, e2]] = value
        np.testing.assert_array_equal(interval_data._data, data)

    def test_set_list_key_multi_region_nested_list_value(self):
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        # data is (105, 10); e1 is rows 0-4 and e2 is rows 100-104.
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        # value is (10, 10): [[-1, ..., -10], [-11, ..., -20], ..., [-91, ..., -100]]
        value = -np.arange(1, 10 * 10 + 1).reshape(10, 10)
        # value rows 0-4 go to e1, rows 5-9 to e2.
        interval_data[[e1, e2]] = value.tolist()

        np.testing.assert_array_equal(interval_data._data[0:5, :], value[0:5, :])
        np.testing.assert_array_equal(interval_data._data[100:105, :], value[5:10, :])

    def test_set_list_key_invalid_value_shape_list(self):
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        # A ragged list should be rejected
        with self.assertRaises(ValueError):
            # [[0], [0], [0], [0], [0], [0], [0], [0], [0], [0], [0, 0, 0]]
            interval_data[[e1, e2]] = [*[[0]] * 9, [0, 0, 0]]
        np.testing.assert_array_equal(interval_data._data, data)

    def test_set_data_invalid_value_shape(self):
        # value's length along the aligned axis (7) doesn't match the
        # length of the Interval key (2), so the up-front shape check
        # should raise before any assignment.
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, deepcopy(data))
        value = np.zeros((7, 10))
        with self.assertRaises(ValueError):
            interval_data[interval.expand(-1, 0)] = value
        np.testing.assert_array_equal(interval_data._data, data)

    def test_set_data_position_value(self):
        # value has data's shape with the aligned axis removed, so it describes a
        # single position and is broadcast to every position the key selects.
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, deepcopy(data))
        value = -np.arange(1, 11)
        interval_data[interval.expand(-1, 0)] = value

        np.testing.assert_array_equal(
            interval_data._data[1:, :], np.broadcast_to(value, (self.num_bases - 1, 10))
        )
        np.testing.assert_array_equal(interval_data._data[:1, :], data[:1, :])

    def test_set_list_key_multi_region_position_value(self):
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        value = -np.arange(1, 11)
        interval_data[[e1, e2]] = value

        selected_mask = np.zeros(len(backing), dtype=bool)
        selected_mask[0:5] = True
        selected_mask[100:105] = True
        np.testing.assert_array_equal(
            interval_data._data[selected_mask], np.broadcast_to(value, (10, 10))
        )
        np.testing.assert_array_equal(interval_data._data[~selected_mask], data[~selected_mask])

    def test_set_data_dis_key_on_interval_backed_position_value(self):
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        value = -np.arange(1, 11)
        interval_data[DisjointIntervalSequence([e1, e2], start=0, end=10)] = value

        selected_mask = np.zeros(len(backing), dtype=bool)
        selected_mask[0:5] = True
        selected_mask[100:105] = True
        np.testing.assert_array_equal(
            interval_data._data[selected_mask], np.broadcast_to(value, (10, 10))
        )
        np.testing.assert_array_equal(interval_data._data[~selected_mask], data[~selected_mask])

    def test_set_data_broadcastable_value_rejected(self):
        # (num_bases, 1) and (1, 10) would each reach the aligned axis only through
        # NumPy's right-aligned broadcasting, so neither is accepted even though
        # NumPy would stretch them to fit.
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        for shape in [(self.num_bases, 1), (1, 10)]:
            with self.subTest(shape):
                interval_data = IntervalData(interval, deepcopy(data))
                with self.assertRaises(ValueError):
                    interval_data[interval] = np.zeros(shape)
                np.testing.assert_array_equal(interval_data._data, data)

    def test_set_list_key_unordered_splits_5p_to_3p(self):
        # __getitem__ concatenates a list key in 5'->3' order, so __setitem__ must
        # split a block-shaped value in that order too, whatever order was given.
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        value = -np.arange(1, 10 * 10 + 1).reshape(10, 10)
        interval_data[[e2, e1]] = value

        np.testing.assert_array_equal(interval_data._data[0:5, :], value[0:5, :])
        np.testing.assert_array_equal(interval_data._data[100:105, :], value[5:10, :])
        np.testing.assert_array_equal(interval_data[e1].data, value[0:5, :])
        np.testing.assert_array_equal(interval_data[e2].data, value[5:10, :])

    def test_set_list_key_unordered_splits_5p_to_3p_minus_strand(self):
        # on the minus strand 5'->3' runs from high coordinates to low, so e2 is the
        # 5'-most region
        e1 = Interval('chr1', '-', 100, 105, self.genome)
        e2 = Interval('chr1', '-', 200, 205, self.genome)
        backing = Interval('chr1', '-', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        value = -np.arange(1, 10 * 10 + 1).reshape(10, 10)
        interval_data[[e1, e2]] = value

        # index 0 is the 5' end, i.e. genomic 205, so e2 takes the first chunk
        np.testing.assert_array_equal(interval_data._data[0:5, :], value[0:5, :])
        np.testing.assert_array_equal(interval_data._data[100:105, :], value[5:10, :])
        np.testing.assert_array_equal(interval_data[e2].data, value[0:5, :])
        np.testing.assert_array_equal(interval_data[e1].data, value[5:10, :])

    def test_set_list_key_round_trip(self):
        # a block-shaped value is exactly what __getitem__ returns for the same
        # key, so writing it straight back must leave data untouched.
        e1 = Interval('chr1', '+', 100, 105, self.genome)
        e2 = Interval('chr1', '+', 200, 205, self.genome)
        backing = Interval('chr1', '+', 100, 205, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        for name, key in [("ordered", [e1, e2]), ("unordered", [e2, e1])]:
            with self.subTest(name):
                interval_data = IntervalData(backing, deepcopy(data))
                interval_data[key] = interval_data[key].data
                np.testing.assert_array_equal(interval_data._data, data)

    def test_set_list_key_value_overlaps_data(self):
        e1 = Interval('chr1', '+', 100, 102, self.genome)
        e2 = Interval('chr1', '+', 104, 106, self.genome)
        backing = Interval('chr1', '+', 100, 106, self.genome)
        # data = [0, 1, 2, 3, 4, 5]; e1 is indices 0-1 and e2 is indices 4-5.
        data = np.arange(6)
        interval_data = IntervalData(backing, data)
        # The value reads [0, 1, 4, 5] reversed, i.e. [5, 4, 1, 0], from data itself.
        # e1 gets [5, 4] and e2 gets [1, 0]; indices 2-3 are untouched.
        interval_data[[e1, e2]] = interval_data[[e1, e2]][::-1]
        np.testing.assert_array_equal([5, 4, 2, 3, 1, 0], data)

        data = np.arange(6)
        interval_data = IntervalData(backing, data)
        # The value is a view of data: data[0:4][::-1] = [3, 2, 1, 0]. e1 gets [3, 2]
        # and e2 gets [1, 0]
        interval_data[[e1, e2]] = data[0:4][::-1]
        np.testing.assert_array_equal([3, 2, 2, 3, 1, 0], data)

    def test_set_list_key_empty(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, deepcopy(data))
        with self.assertRaises(ValueError):
            interval_data[[]] = 0
        np.testing.assert_array_equal(interval_data._data, data)

    def test_set_list_key_invalid_element(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, deepcopy(data))
        key = [Interval('chr1', '+', 101, 102, self.genome), slice(0, 1)]
        with self.assertRaises(TypeError):
            interval_data[key] = 0
        np.testing.assert_array_equal(interval_data._data, data)

    def test_set_list_key_overlapping(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, self.num_bases)
        data = np.arange(0, 10 * self.num_bases).reshape(self.num_bases, 10)
        interval_data = IntervalData(interval, deepcopy(data))
        key = [
            Interval('chr1', '+', 100, 102, self.genome),
            Interval('chr1', '+', 101, 103, self.genome),
        ]
        with self.assertRaises(ValueError):
            interval_data[key] = 0
        np.testing.assert_array_equal(interval_data._data, data)

    def test_set_list_key_overlapping_unordered(self):
        # a and c overlap; b sits elsewhere and overlaps neither. Passed in
        # list order [a, b, c] to verify the overlap is still caught after
        # sorting 5'->3', even though a and c are not adjacent in the given
        # (unsorted) list order.
        backing = Interval('chr1', '+', 100, 215, self.genome)
        data = np.arange(0, 10 * len(backing)).reshape(len(backing), 10)
        interval_data = IntervalData(backing, deepcopy(data))
        a = Interval('chr1', '+', 100, 110, self.genome)
        b = Interval('chr1', '+', 200, 210, self.genome)
        c = Interval('chr1', '+', 105, 115, self.genome)
        with self.assertRaises(ValueError):
            interval_data[[a, b, c]] = 0
        np.testing.assert_array_equal(interval_data._data, data)


class TestIntervalDataAxisAlign(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.genome = MiniGenome(REFG)

    def test_same_dimension(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        self.assertEqual(len(interval), len(interval_data))
        self.assertEqual(interval, interval_data._interval)
        np.testing.assert_equal(data, interval_data.data)

    def test_same_dimension_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data, axis=1)
                self.assertEqual(len(dis), len(interval_data))
                self.assertEqual(dis, interval_data._interval)
                np.testing.assert_equal(data, interval_data.data)

    def test_negative_axis(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        with self.assertRaises(IndexError):
            IntervalData(interval, data, -1)

    def test_negative_axis_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                with self.assertRaises(IndexError):
                    IntervalData(dis, data, -1)

    def test_invalid_dimensions(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        with self.assertRaises(ValueError):
            IntervalData(interval, data)
        with self.assertRaises(ValueError):
            IntervalData(interval, data, 2)

    def test_invalid_dimensions_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                with self.assertRaises(ValueError):
                    IntervalData(dis, data)
                with self.assertRaises(ValueError):
                    IntervalData(dis, data, 2)

    def test_outside_range(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        with self.assertRaises(IndexError):
            interval_data[0, data.shape[1], 0]

    def test_outside_range_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data, axis=1)
                with self.assertRaises(IndexError):
                    interval_data[0, data.shape[1], 0]

    def test_invalid_slice(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        with self.assertRaises(IndexError):
            interval_data[1:]

    def test_invalid_slice_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data, axis=1)
                with self.assertRaises(IndexError):
                    interval_data[1:]

    def test_invalid_index(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        # A bare key indexes axis 0, but the aligned axis is 1, so it must be a tuple.
        with self.assertRaises(IndexError):
            interval_data[0]

    def test_get_index(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        # The returned slice should be equivalent to slicing the data array directly,
        # since we index the aligned axis by an integer
        for key in [(2, 1), (slice(None), -1, 0), (None, slice(None), 1), (Ellipsis, 1, 0)]:
            with self.subTest(key=key):
                indexed = interval_data[key]
                self.assertIsInstance(indexed, np.ndarray)
                np.testing.assert_equal(data[key], indexed)
                self.assertTrue(np.shares_memory(data, indexed))

    def test_iter(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        items = [x for x in interval_data]
        self.assertEqual(3, len(items))
        for i, item in enumerate(items):
            np.testing.assert_equal(data[:, i], item)
            self.assertTrue(np.shares_memory(data, item))

    def test_get_slice_moves_axis(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        # (key, the same selection on `data`, the result's aligned axis)
        cases = [
            # Dropping axis 0 moves the aligned axis from 1 to 0
            ((2, slice(1, 2)), data[2, 1:2], 0),
            ((slice(None), slice(-1, None), 0), data[:, 2:3, 0], 1),
            # Inserting an axis in front (None) moves it to 2
            ((None, slice(None), slice(1, 2)), data[None, :, 1:2], 2),
            ((Ellipsis, slice(1, 2), 0), data[..., 1:2, 0], 1),
        ]
        for key, expected, axis in cases:
            with self.subTest(key=key):
                sliced = interval_data[key]
                self.assertIsInstance(sliced, IntervalData)
                self.assertEqual(axis, sliced.axis)
                self.assertEqual(1, len(sliced))
                np.testing.assert_equal(expected, sliced.data)
                _assert_writes_back(interval_data, sliced, data, expected)

    def test_get_index_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data, axis=1)
                indexed = interval_data[2, 1]
                np.testing.assert_equal(data[2, 1], indexed)
                _assert_writes_back(interval_data, indexed, data, data[2, 1])

    def test_slice_with_leading_index(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        # [0, 1:] takes row 0 and positions 1-2: the interval loses its first base
        # (chr1:101-103), and the aligned axis moves from 1 to 0.
        sliced = interval_data[0, 1:]
        self.assertEqual(interval.expand(-1, 0), sliced.interval)
        self.assertEqual(0, sliced.axis)
        np.testing.assert_equal(data[0, 1:], sliced.data)
        _assert_writes_back(interval_data, sliced, data, data[0, 1:])

    def test_invalid_slice_set(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        with self.assertRaises(IndexError):
            interval_data[1:] = 0

    def test_invalid_index_set(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        # If axis != 0, need to slice via tuple to explicitly slice/index each dimension
        for key in [0, np.int64(0)]:
            with self.subTest(key=key):
                with self.assertRaises(IndexError):
                    interval_data[key] = 0
        np.testing.assert_equal(np.arange(0, 30).reshape(5, 3, 2), data)

    def test_get_unsupported_key(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 60).reshape(5, 3, 4)
        interval_data = IntervalData(interval, data, axis=1)
        # Only basic indexing supported
        for key in [([0, 2], slice(1, 3)), (slice(None), slice(None), [1, 0]), (data[:, 0, 0] > 10,)]:
            with self.subTest(key=key):
                with self.assertRaises(NotImplementedError):
                    interval_data[key]

    def test_invalid_slice_set_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data, axis=1)
                with self.assertRaises(IndexError):
                    interval_data[1:] = 0

    def test_slice_index(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        start = 1
        sliced = interval_data[:, start:, ...]
        self.assertEqual(interval.expand(-1, 0), sliced.interval)
        np.testing.assert_equal(data[:, start:, ...], sliced.data)
        _assert_writes_back(interval_data, sliced, data, data[:, start:, ...])

    def test_slice_index_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        start = 1
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data, axis=1)
                sliced = interval_data[:, start:, ...]
                self.assertEqual(dis.expand(-1, 0), sliced.interval)
                np.testing.assert_equal(data[:, start:, ...], sliced.data)
                _assert_writes_back(interval_data, sliced, data, data[:, start:, ...])

    def test_slice_interval(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        base = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(base, data, axis=1)
        interval = base.expand(-1, 0)
        sliced = interval_data[interval]
        self.assertEqual(interval, sliced.interval)
        np.testing.assert_equal(data[:, 1:, ...], sliced.data)
        _assert_writes_back(interval_data, sliced, data, data[:, 1:, ...])

    def test_slice_interval_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, data, axis=1)
                key = dis.expand(-1, 0)
                sliced = interval_data[key]
                self.assertEqual(key, sliced.interval)
                np.testing.assert_equal(data[:, 1:, ...], sliced.data)
                _assert_writes_back(interval_data, sliced, data, data[:, 1:, ...])

    def test_dis_key_on_interval_backed(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        key = DisjointIntervalSequence([interval], start=1, end=3)
        sliced = interval_data[key]
        self.assertEqual(key, sliced.interval)
        np.testing.assert_equal(data[:, 1:, ...], sliced.data)
        _assert_writes_back(interval_data, sliced, data, data[:, 1:, ...])

    def test_list_key_on_interval_backed(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, data, axis=1)
        key = [
            Interval('chr1', '+', 101, 102, self.genome),
            Interval('chr1', '+', 102, 103, self.genome),
        ]
        sliced = interval_data[key]
        np.testing.assert_equal(data[:, 1:, ...], sliced.data)
        _assert_writes_back(interval_data, sliced, data, data[:, 1:, ...])

    def test_set_data(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, deepcopy(data), axis=1)
        interval_data[interval.expand(-1, 0)] = 0
        np.testing.assert_array_equal(
            interval_data._data[:, 1:, :], np.zeros_like(interval_data._data[:, 1:, :])
        )
        np.testing.assert_array_equal(interval_data._data[:, :1, :], data[:, :1, :])

    def test_set_data_dis_key_on_interval_backed(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, deepcopy(data), axis=1)
        key = DisjointIntervalSequence([interval], start=1, end=3)
        interval_data[key] = 0
        np.testing.assert_array_equal(
            interval_data._data[:, 1:, :], np.zeros_like(interval_data._data[:, 1:, :])
        )
        np.testing.assert_array_equal(interval_data._data[:, :1, :], data[:, :1, :])

    def test_set_list_key_on_interval_backed(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, deepcopy(data), axis=1)
        key = [
            Interval('chr1', '+', 101, 102, self.genome),
            Interval('chr1', '+', 102, 103, self.genome),
        ]
        interval_data[key] = 0
        np.testing.assert_array_equal(
            interval_data._data[:, 1:, :], np.zeros_like(interval_data._data[:, 1:, :])
        )
        np.testing.assert_array_equal(interval_data._data[:, :1, :], data[:, :1, :])

    def test_set_list_key_on_interval_backed_array_value(self):
        # value's length along the aligned axis matches the combined length
        # of the list's elements, so it should be split per element rather
        # than broadcast whole into each one.
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        interval_data = IntervalData(interval, deepcopy(data), axis=1)
        key = [
            Interval('chr1', '+', 101, 102, self.genome),
            Interval('chr1', '+', 102, 103, self.genome),
        ]
        value = -np.arange(1, 5 * 2 * 2 + 1).reshape(5, 2, 2)
        interval_data[key] = value
        np.testing.assert_array_equal(interval_data._data[:, 1, :], value[:, 0, :])
        np.testing.assert_array_equal(interval_data._data[:, 2, :], value[:, 1, :])
        np.testing.assert_array_equal(interval_data._data[:, :1, :], data[:, :1, :])

    def test_set_list_key_multi_region_nested_list_value(self):
        interval = Interval('chr1', '+', 100, 106, self.genome)
        # 0 to 59, reshaped to (5, 6, 2)
        data = np.arange(0, 5 * 6 * 2).reshape(5, 6, 2)
        interval_data = IntervalData(interval, deepcopy(data), axis=1)
        # The key selects positions 0-1 and 4-5 on axis 1.
        key = [
            Interval('chr1', '+', 100, 102, self.genome),
            Interval('chr1', '+', 104, 106, self.genome),
        ]
        # -1 to -40 arranged in an array of shape (5, 4, 2)
        # value[:, 0:2] goes to positions 0-1, value[:, 2:4] to 4-5.
        value = -np.arange(1, 5 * 4 * 2 + 1).reshape(5, 4, 2)
        interval_data[key] = value.tolist()
        np.testing.assert_array_equal(interval_data._data[:, 0:2, :], value[:, 0:2, :])
        np.testing.assert_array_equal(interval_data._data[:, 4:6, :], value[:, 2:4, :])
        # Positions 2-3 (the gap between the two regions) are unchanged.
        np.testing.assert_array_equal(interval_data._data[:, 2:4, :], data[:, 2:4, :])

    def test_set_position_value(self):
        # data's shape with the aligned axis (1) removed is (5, 2); that value is
        # broadcast along the aligned axis, not right-aligned onto the trailing one.
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        value = -np.arange(1, 5 * 2 + 1).reshape(5, 2)
        key = [
            Interval('chr1', '+', 101, 102, self.genome),
            Interval('chr1', '+', 102, 103, self.genome),
        ]
        for name, item in [("interval", interval.expand(-1, 0)), ("list", key)]:
            with self.subTest(name):
                interval_data = IntervalData(interval, deepcopy(data), axis=1)
                interval_data[item] = value
                np.testing.assert_array_equal(interval_data._data[:, 1, :], value)
                np.testing.assert_array_equal(interval_data._data[:, 2, :], value)
                np.testing.assert_array_equal(interval_data._data[:, :1, :], data[:, :1, :])

    def test_set_ambiguous_value_rejected(self):
        position = Interval('chr1', '+', 100, 100, self.genome)
        interval = position.expand(0, 3)
        data = np.arange(0, 30).reshape(5, 3, 2)
        key = [
            Interval('chr1', '+', 101, 102, self.genome),
            Interval('chr1', '+', 102, 103, self.genome),
        ]
        # Shapes where assignment is ambigous should be rejected
        for shape in [(2,), (1, 1, 2), (2, 2), (5, 2, 1)]:
            with self.subTest(shape):
                interval_data = IntervalData(interval, deepcopy(data), axis=1)
                with self.assertRaises(ValueError):
                    interval_data[key] = np.zeros(shape)
                np.testing.assert_array_equal(interval_data._data, data)

    def test_set_data_dis(self):
        data = np.arange(0, 30).reshape(5, 3, 2)
        for name, dis in _dis_cases(3):
            with self.subTest(name):
                interval_data = IntervalData(dis, deepcopy(data), axis=1)
                interval_data[dis.expand(-1, 0)] = 0
                np.testing.assert_array_equal(
                    interval_data._data[:, 1:, :],
                    np.zeros_like(interval_data._data[:, 1:, :]),
                )
                np.testing.assert_array_equal(interval_data._data[:, :1, :], data[:, :1, :])


if __name__ == '__main__':
    unittest.main()
