#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Functions to test the lcheapo functions
"""
# from os import system
import unittest
import inspect
from pathlib import Path

import numpy as np
from numpy import array
from obspy.core import UTCDateTime
from obspy.core.stream import read as stream_read, Stream, Trace

from tiskitpy import CleanedStream, TimeSpans, _get_time_bounds


class TestMethods(unittest.TestCase):
    """
    Test suite
    """
    def setUp(self):
        self.path = Path(inspect.getfile(
            inspect.currentframe())).resolve().parent
        self.test_path = self.path / "data" / "time_spans"

    def test_time_bounds(self):
        """Test `_time_bounds()` method"""
        st = '2013-07-15T13:59:00'
        et = '2013-07-15T13:59:10'
        expected_output = (UTCDateTime(st), UTCDateTime(et))
        self.assertEqual(expected_output, _get_time_bounds((st, et)))
        trace = Trace(array([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
                      {'starttime': UTCDateTime(st),
                       'sampling_rate': 1})
        self.assertEqual(expected_output, _get_time_bounds(trace))
        stream = Stream([trace, trace, trace, trace])
        self.assertEqual(expected_output, _get_time_bounds(stream))
        with self.assertRaises(TypeError):
            _get_time_bounds(24)

    def test_overlaps(self):
        """
        Test overlaps in a TimeSpan object
        """
        start_times = [UTCDateTime(2011, 11, 1),
                       UTCDateTime(2011, 11, 2),
                       UTCDateTime(2011, 12, 1)]
        end_times = [x + 100000 for x in start_times]
        ts = TimeSpans(start_times=start_times, end_times=end_times)
        self.assertEqual(len(ts), 2)
        self.assertEqual(
            ts, TimeSpans(start_times=[UTCDateTime(2011, 11, 1),
                                       UTCDateTime(2011, 12, 1)],
                          end_times=[UTCDateTime(2011, 11, 2) + 100000,
                                     UTCDateTime(2011, 12, 1) + 100000]))

    def test_creator(self):
        """
        Test TimeSpan creator
        """
        start_times = [UTCDateTime(2011, 11, 1), UTCDateTime(2011, 12, 1)]
        end_times = [x + 86400 for x in start_times]
        spans = [[x, x+86400] for x in start_times]
        ts1 = TimeSpans(start_times=start_times, end_times=end_times)
        ts2 = TimeSpans(spans)
        ts3 = TimeSpans(start_times=['2011-11-01', '2011-12-01'],
                        end_times=['2011-11-02', '2011-12-02'])
        ts4 = TimeSpans([['2011-11-01', '2011-11-02'],
                         ['2011-12-01', '2011-12-02']])
        self.assertEqual(ts1, ts2)
        self.assertEqual(ts2, ts3)
        self.assertEqual(ts3, ts4)
        # Does this belong here?
        self.assertEqual(ts1.start_times, start_times)
        self.assertEqual(ts1.end_times, end_times)
        self.assertEqual(ts1.spans, spans)

        # CHECK ERRORS
        # Input value that can't be converted to a UTCDateTime
        with self.assertRaises(TypeError):
            TimeSpans([['2011-11-01', '2011-11-02'],
                       ['2011-12-01', 'BLAH']])
        # Non-increasing span
        with self.assertRaises(ValueError):
            TimeSpans([['2011-11-01', '2011-11-02'],
                       ['2011-12-04', '2011-12-02']])
            TimeSpans(starttimes=['2011-11-01', '2011-12-04'],
                      end_times=['2011-11-02', '2011-12-02'])
        # Different-length start_times and end_times
        with self.assertRaises(ValueError):
            TimeSpans(start_times=['2011-11-01'],
                      end_times=['2011-11-02', '2011-12-02'])

    def test_properties(self):
        """
        Test TimeSpan object, including combining overlaps
        """
        start_times = [UTCDateTime(2011, 11, 1),
                       UTCDateTime(2011, 11, 2),
                       UTCDateTime(2011, 12, 1)]
        end_times = [x + 1000 for x in start_times]
        ts = TimeSpans(start_times=start_times, end_times=end_times)
        self.assertEqual(start_times, ts.start_times)
        self.assertEqual(end_times, ts.end_times)
        self.assertEqual(ts.spans,
                         [[x, y] for x, y in zip(start_times, end_times)])

    def test_invert(self):
        """
        Test TimeSpan object's invert() method'.
        """
        base = UTCDateTime(2011, 11, 1)
        ts = TimeSpans([[base, base+100],
                         [base+1000, base+1100],
                         [base+2000, base + 2100]])
                                
        # Start and End Times before and after time_spans
        self.assertEqual(ts.invert(base-100, base+3000),
                         TimeSpans([[base-100, base],
                                    [base+100, base+1000],
                                    [base+1100, base+2000],
                                    [base+2100, base+3000]]))
        # Start after start of time_spans
        self.assertEqual(ts.invert(base+50, base+3000),
                         TimeSpans([[base+100, base+1000],
                                    [base+1100, base+2000],
                                    [base+2100, base+3000]]))
        self.assertEqual(ts.invert(base+150, base+3000),
                         TimeSpans([[base+150, base+1000],
                                    [base+1100, base+2000],
                                    [base+2100, base+3000]]))
        # End before end of time_spans
        self.assertEqual(ts.invert(base-100, base+2000),
                         TimeSpans([[base-100, base],
                                    [base+100, base+1000],
                                    [base+1100, base+2000]]))
        self.assertEqual(ts.invert(base-100, base+2500),
                          TimeSpans([[base-100, base],
                                    [base+100, base+1000],
                                    [base+1100, base+2000],
                                    [base+2100, base+2500]]))
        # Start after time_spans start and end before time_spans end
        self.assertEqual(ts.invert(base+200, base+2100),
                         TimeSpans([[base+200, base+1000],
                                    [base+1100, base+2000]]))
        # Start and end between two time spans
        self.assertEqual(ts.invert(base+200, base+900),
                         TimeSpans([[base+200, base+900]]))
        # Unspecified Start and End Times: use first end_time as start and
        # last start_time as end
        self.assertEqual(ts.invert(None, None),
                         TimeSpans([[base+100, base+1000],
                                    [base+1100, base+2000]]))
        # Start after time_spans
        self.assertEqual(ts.invert(base+5000, base+6000),
                         TimeSpans([[base+5000, base+6000]]))
        # End before time_spans
        self.assertEqual(ts.invert(base-5000, base-2000),
                         TimeSpans([[base-5000, base-2000]]))
        # ERRORS:
        # Start after end
        with self.assertRaises(ValueError):
            ts.invert(base+1000, base+100)
        # Start equals end
        with self.assertRaises(ValueError):
            ts.invert(base+1000, base+1000)
       
    def test_time_spans_zero_interp(self):
        """
        Test TimeSpan object's zero() and interp() methods.
        """
        stream = stream_read(str(self.test_path / 'XS.S10D.LH.mseed'))
        st = UTCDateTime(2016, 12, 5, 6)
        et = UTCDateTime(2016, 12, 5, 12)
        ts = TimeSpans([[st, et]])  # , save_eq_file=False, quiet=True)
        zeroed = ts.zero(stream)
        self.assertEqual(zeroed[0].trim(st, et).data[0], 0)
        interped = ts.interp(stream)
        # (stream+interped).select(component='Z').plot()
        self.assertAlmostEqual(
            interped.select(component='Z')[0].trim(st, et).data[0], 213.70,
            delta=0.01)

    def test_time_spans_split(self):
        """
        Test TimeSpan object's split().
        """
        stream = stream_read(str(self.test_path / 'XS.S10D.LH.mseed'))
        st = stream[0].stats.starttime
        et = UTCDateTime(2016, 12, 5, 12)
        ts = TimeSpans([[st-3600, st+3600],
                        [st+2*3600, st+4*3600],
                        [st+6*3600, st+12*3600],
                        [st+200*3600, st+204*3600]])
        split_stream = ts.split(stream)
        # split_stream.plot(equal_scale=False)
        self.assertEqual(len(stream), len(split_stream))
        split_stream = ts.split(stream, merge=False)
        self.assertEqual(3*len(stream), len(split_stream))

    def test_time_spans_and_or(self):
        """
        Test TimeSpan object's and().
        """
        st = UTCDateTime('2016-12-05')
        ts_a = TimeSpans([[st + 0*3600, st + 2*3600],
                          [st + 6*3600, st + 12*3600]])
        ts_b = TimeSpans([[st + 1*3600, st + 3*3600],
                          [st + 5*3600, st + 7*3600]])
        ts_and = ts_a & ts_b
        self.assertEqual(ts_and, TimeSpans([[st + 1*3600, st + 2*3600],
                                            [st + 6*3600, st + 7*3600]]))
        ts_or = ts_a | ts_b
        self.assertEqual(ts_or, TimeSpans([[st + 0*3600, st + 3*3600],
                                           [st + 5*3600, st + 12*3600]]))

    def _ramp(self, n=1000, sr=1., channel='BHZ'):
        return Trace(np.arange(1, n+1),
                     {'station': 'STA', 'channel': channel,
                      'sampling_rate': sr,
                      'starttime': UTCDateTime(2011, 11, 1)})

    def test_cutout(self):
        """Test TimeSpan object's cutout() method"""
        st = UTCDateTime(2011, 11, 1)
        for sr in (1., 10., 50., 62.5, 100.):
            with self.subTest(sampling_rate=sr):
                stream = Stream([self._ramp(sr=sr, channel=x)
                                 for x in ('BHZ', 'BDH')])
                ts = TimeSpans([[st+29/sr, st+40/sr], [st+990/sr, st+2000/sr]])
                expected = np.zeros(1000, bool)
                expected[29: 41] = True   # first and last samples included
                expected[990:] = True
                cut = ts.cutout(stream)
                self.assertIsInstance(cut, CleanedStream)
                self.assertEqual([x.id for x in cut], [x.id for x in stream])
                for tr, orig in zip(cut, stream):
                    np.testing.assert_array_equal(
                        np.ma.getmaskarray(tr.data), expected)
                    np.testing.assert_array_equal(
                        tr.data.compressed(), orig.data[~expected])
                    self.assertEqual(tr.stats, orig.stats)
                    self.assertNotIsInstance(orig.data, np.ma.MaskedArray)
        # A trace, outside of the spans or already masked
        tr = self._ramp()
        cut = TimeSpans([[st+5000, st+6000]]).cutout(tr)
        self.assertIsInstance(cut, Trace)
        self.assertNotIsInstance(cut.data, np.ma.MaskedArray)
        cut = TimeSpans([[st+10, st+19]]).cutout(tr)
        cut = TimeSpans([[st+15, st+29]]).cutout(cut)
        self.assertEqual(np.ma.count_masked(cut.data), 20)
        with self.assertRaises(TypeError):
            TimeSpans([]).cutout(tr.data)

    def test_gaps_cutout_roundtrip(self):
        """cutout() masks exactly the samples found by from_gaps()"""
        for sr in (1., 50., 62.5, 100.):
            with self.subTest(sampling_rate=sr):
                tr = self._ramp(sr=sr)
                mask = np.zeros(1000, bool)
                for i, j in ((0, 3), (29, 30), (57, 58), (115, 230), (999, 1000)):
                    mask[i:j] = True
                tr.data = np.ma.masked_array(tr.data, mask)
                cut = TimeSpans.from_gaps(Stream([tr, self._ramp(sr=sr, channel='BDH')])
                                          ).cutout(self._ramp(sr=sr))
                np.testing.assert_array_equal(np.ma.getmaskarray(cut.data), mask)

    def test_split_interp_trace(self):
        """split() and interp() on a Trace"""
        st = UTCDateTime(2011, 11, 1)
        tr = self._ramp()
        split = TimeSpans([[st+10, st+19], [st+50, st+59]]).split(tr, merge=False)
        self.assertEqual([len(x) for x in split], [10, 10])
        # interp does not modify its input, and can go past the end
        tr.data[500] = 0
        orig = tr.copy()
        interped = TimeSpans([[st+490, st+510], [st+990, st+1100]]).interp(tr)
        self.assertEqual(tr, orig)
        self.assertEqual(interped.data[500], 501)

    def test_organize(self):
        """Test ordering and combining of nested and overlapping spans"""
        st = UTCDateTime(2011, 11, 1)
        for spans, expected in (
                ([[0, 100], [10, 20]], [[0, 100]]),
                ([[10, 20], [0, 100]], [[0, 100]]),
                ([[0, 100], [10, 20], [30, 40]], [[0, 100]]),
                ([[0, 100], [10, 20], [200, 300]], [[0, 100], [200, 300]]),
                ([[0, 100], [50, 200]], [[0, 200]]),
                ([[0, 10], [10, 20]], [[0, 20]]),
                ([[0, 10], [20, 30]], [[0, 10], [20, 30]])):
            with self.subTest(spans=spans):
                ts = TimeSpans([[st+x, st+y] for x, y in spans])
                self.assertEqual([[x-st, y-st] for x, y in ts.spans], expected)

    def test_empty(self):
        """Test that an empty TimeSpans can be used"""
        st = UTCDateTime(2011, 11, 1)
        empty = TimeSpans([])
        full = TimeSpans([[st, st+100]])
        self.assertEqual(empty.invert(st, st+100), full)
        self.assertEqual(len(full.invert(st, st+100)), 0)
        with self.assertRaises(ValueError):
            empty.invert(None, None)
        self.assertEqual(len(full & empty), 0)
        self.assertEqual(full + empty, full)
        # Spans that only touch have nothing in common
        self.assertEqual(len(full & TimeSpans([[st+100, st+200]])), 0)

    def test_from_gaps(self):
        """Test `from_gaps()` method"""
        st = UTCDateTime(2011, 11, 1)
        sr = 10.

        def trace(channel, gaps=(), n=1000, offset=0):
            data = np.ma.masked_array(np.arange(n), np.zeros(n, bool))
            for i, j in gaps:
                data[i:j] = np.ma.masked
            return Trace(data, {'station': 'STA', 'channel': channel,
                                'sampling_rate': sr,
                                'starttime': st + offset/sr})

        def samples(stream):
            return [(round((x-st)*sr), round((y-st)*sr))
                    for x, y in TimeSpans.from_gaps(stream).spans]
        self.assertEqual(samples(Stream([trace('BHZ'), trace('BDH')])), [])
        # Union of the channels, including a one-sample gap
        stream = Stream([trace('BHZ', [(100, 200), (500, 501)]),
                         trace('BDH', [(150, 300)])])
        expected = [(100, 299), (500, 500)]
        self.assertEqual(samples(stream), expected)
        self.assertEqual(samples(stream.split()), expected)
        # Late start and early end
        stream = Stream([trace('BHZ'), trace('BDH', n=500, offset=100)])
        self.assertEqual(samples(stream), [(0, 99), (600, 999)])

    def test_from_constant(self):
        """Test `from_constant()` method"""
        st = UTCDateTime(2011, 11, 1)
        stream = Stream([self._ramp(channel=x) for x in ('BHZ', 'BDH')])
        stream[0].data[:100] = 0        # at the start, exactly long enough
        stream[0].data[300:399] = 0     # one sample too short
        stream[1].data[500:650] = -7    # other channel, not zero
        stream[1].data[900:] = 0        # at the end

        def samples(inp, *args):
            return [(round(x-st), round(y-st))
                    for x, y in TimeSpans.from_constant(inp, *args).spans]
        self.assertEqual(samples(stream), [(0, 99), (500, 649), (900, 999)])
        self.assertEqual(samples(stream, 99),
                         [(0, 99), (300, 398), (500, 649), (900, 999)])
        self.assertEqual(samples(stream, 151), [])
        # cutout() masks exactly these samples, on every channel
        for tr in TimeSpans.from_constant(stream).cutout(stream):
            np.testing.assert_array_equal(
                np.flatnonzero(~np.ma.getmaskarray(tr.data)),
                np.r_[100:500, 650:900])
        # Masked samples separate runs, and are not runs themselves
        stream[1].data = np.ma.masked_array(stream[1].data,
                                            np.zeros(1000, bool))
        stream[1].data[575] = np.ma.masked
        self.assertEqual(samples(stream), [(0, 99), (900, 999)])
        with self.assertRaises(ValueError):
            samples(stream, 1)
        stream[0].data[:] = 3
        with self.assertRaises(ValueError):
            samples(stream)

    def test_from_eqs(self):
        """Test `from_eqs()` method"""
        eq_spans = TimeSpans.from_eqs(
            (UTCDateTime('2013-07-17T00:00'), UTCDateTime('2013-07-28T00:00')),
            minmag=5.5, days_per_magnitude=1.5,
            eq_file = str(self.test_path / 'test_cat.qml'))
        self.assertEqual(eq_spans, TimeSpans(
                [[UTCDateTime('2013-07-15T13:59:04.59'), UTCDateTime('2013-07-18T06:51:39.88')], 
                 [UTCDateTime('2013-07-19T11:40:42.00'), UTCDateTime('2013-07-19T18:52:42.00')],
                 [UTCDateTime('2013-07-20T19:17:10.14'), UTCDateTime('2013-07-23T11:49:42.50')],
                 [UTCDateTime('2013-07-24T03:32:33.59'), UTCDateTime('2013-07-24T17:56:33.59')],
                 [UTCDateTime('2013-07-26T07:07:15.63'), UTCDateTime('2013-07-28T02:20:59.99')]
                ]))

def suite():
    return unittest.makeSuite(TestMethods, 'test')


if __name__ == '__main__':
    unittest.main(defaultTest='suite')
