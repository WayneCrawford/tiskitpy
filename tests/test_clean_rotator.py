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
from obspy.core import Stream, Trace, UTCDateTime
from obspy.core.stream import read as stream_read
from scipy.signal import butter, lfilter

from tiskitpy import CleanRotator, TimeSpans
from tiskitpy.clean_rotator import rotate_clean
from tiskitpy.util_classes import CleanSequence as CS


class TestMethods(unittest.TestCase):
    """
    Test suite
    """
    def setUp(self):
        self.path = Path(inspect.getfile(
            inspect.currentframe())).resolve().parent
        self.test_path = self.path / "data" / "rotate_clean"

    def test_clean_rotator(self):
        """
        Test CleanRotator class.
        """
        # this file only has 3 minutes and an EQ, is it enough?
        stream = stream_read(str(self.test_path / 'XS.S10D.LH.mseed'))
        rotator = CleanRotator(
            stream, verbose=False,
            remove_eqs=str(self.test_path /
                          "20161205T-20161207T_MM5.85_eqcat.qml"),
            save_eq_file=False)
        self.assertAlmostEqual(rotator.angle, 0.18, delta=0.01)
        self.assertAlmostEqual(rotator.azimuth, 241.67, delta=0.01)
        
        rot_stream = rotator.apply(stream)
        rotZ = rot_stream.select(channel='*Z')[0]
        self.assertEqual(rotZ.get_id(), 'XS.S10D..LHZ')
        self.assertEqual(CS.seedid_tag(rotZ).get_id(), 'XS.S10D.-ROT.LHZ')
        self.assertEqual(CS.seedid_tag(rotZ, 'min_code').get_id(), 'XS.S10D.-ROT.LHZ')


START = UTCDateTime(2020, 1, 1)


def _trace(data, channel, gaps=()):
    if gaps:
        data = np.ma.masked_array(data.copy(), np.zeros(len(data), bool))
        for i, j in gaps:
            data[i:j] = np.ma.masked
    return Trace(data, {'network': 'XX', 'station': 'STA', 'location': '00',
                        'channel': channel, 'starttime': START})


def _is_masked(n, gaps):
    mask = np.zeros(n, bool)
    for i, j in gaps:
        mask[i:j] = True
    return mask


class TestGaps(unittest.TestCase):
    """Test data with gaps.  Z is tilted by 3 degrees towards channel 1"""
    N = 100000
    GAPS = {'BHZ': [(20000, 25000)], 'BH1': [(24000, 30000)],
            'BH2': [(70000, 70001)], 'BDH': [(50000, 60000)]}

    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(0)
        b, a = butter(2, 0.01)

        def noise(amp):
            return lfilter(b, a, rng.normal(0, amp, cls.N))
        h1, h2 = noise(1e5), noise(1e5)
        cls.data = {'BDH': rng.normal(0, 10, cls.N),
                    'BHZ': rng.normal(0, 10, cls.N) + np.sin(np.radians(3))*h1,
                    'BH1': h1, 'BH2': h2}

    def _stream(self, gaps={}):
        return Stream([_trace(v, k, gaps.get(k, ()))
                       for k, v in self.data.items()])

    def test_calculate(self):
        # Data in the gaps are not used, even if they are horrible
        stream = self._stream(self.GAPS)
        for tr in stream:
            tr.data.data[tr.data.mask] = 1e9
        for inp in (stream, stream.split()):
            rotator = CleanRotator(inp, remove_eqs=False, verbose=False)
            self.assertAlmostEqual(rotator.angle, 3., delta=0.02)
            self.assertAlmostEqual((rotator.azimuth + 180) % 360, 180, delta=1)
            # Only gaps on the seismometer channels are avoided
            self.assertEqual(
                rotator.avoided_spans,
                TimeSpans([[START+20000, START+29999],
                           [START+70000, START+70000]]))

    def test_rotate_clean(self):
        """rotate_clean() is the same as CleanRotator() then apply()"""
        stream = self._stream()
        rotator = CleanRotator(stream, remove_eqs=False, verbose=False)
        for horiz_too in (False, True):
            rotated, angle, azimuth = rotate_clean(
                stream, horiz_too=horiz_too, remove_eqs=False, verbose=False)
            self.assertEqual((angle, azimuth),
                             (rotator.angle, rotator.azimuth))
            self.assertEqual(rotated,
                             rotator.apply(stream, horiz_too=horiz_too))

    def test_relative_gain(self):
        """Different H/Z gains give the same angle and physical correction."""
        stream = self._stream()
        options = dict(remove_eqs=False, verbose=False)
        reference = CleanRotator(stream, **options)
        for ratio in (0.5, 4.):
            with self.subTest(ratio=ratio):
                scaled = stream.copy()
                scaled.select(component='Z')[0].data /= ratio
                before = scaled.copy()
                rotator = CleanRotator(scaled, H_over_Z=ratio, **options)
                self.assertAlmostEqual(rotator.angle, reference.angle)
                self.assertAlmostEqual(rotator.azimuth, reference.azimuth)
                expected = reference.apply(stream, set_dtype=False)
                actual = rotator.apply(scaled, set_dtype=False)
                np.testing.assert_allclose(
                    actual.select(component='Z')[0].data * ratio,
                    expected.select(component='Z')[0].data)
                self.assertEqual(scaled, before)

    def test_gain_in_preview(self):
        """Both plotted traces must be in the input vertical units."""
        from unittest.mock import patch

        options = dict(remove_eqs=False, verbose=False, plot=True)
        with patch.object(Stream, 'plot', autospec=True) as plot:
            CleanRotator(self._stream(), **options)
            reference = plot.call_args[0][0]
            scaled = self._stream()
            scaled.select(component='Z')[0].data /= 4.
            CleanRotator(scaled, H_over_Z=4., **options)
            preview = plot.call_args[0][0]
        self.assertEqual(len(preview), 2)
        for tr, expected in zip(preview, reference):
            np.testing.assert_allclose(tr.data * 4., expected.data)

    def test_rotate_clean_gain(self):
        """The convenience function forwards the relative sensor gain."""
        stream = self._stream()
        stream.select(component='Z')[0].data /= 4.
        options = dict(remove_eqs=False, verbose=False, H_over_Z=4.)
        rotator = CleanRotator(stream, **options)
        result, angle, azimuth = rotate_clean(stream, **options)
        self.assertEqual((angle, azimuth), (rotator.angle, rotator.azimuth))
        self.assertEqual(result, rotator.apply(stream))

    def test_avoid_spans_without_eqs(self):
        spans = TimeSpans([[START+1000, START+2000]])
        rotator = CleanRotator(self._stream(), remove_eqs=False,
                               avoid_spans=spans, verbose=False)
        self.assertEqual(rotator.avoided_spans, spans)

    def test_apply(self):
        full = self._stream()
        rotator = CleanRotator(full, remove_eqs=False, verbose=False)
        seis_gaps = self.GAPS['BHZ'] + self.GAPS['BH1'] + self.GAPS['BH2']
        stream = self._stream(self.GAPS)
        for inp in (stream, stream.split()):
            for horiz_too in (False, True):
                expected = dict(self.GAPS, BHZ=seis_gaps)
                if horiz_too:
                    expected.update(BH1=seis_gaps, BH2=seis_gaps)
                ref = rotator.apply(full, horiz_too=horiz_too)
                rotated = rotator.apply(inp, horiz_too=horiz_too)
                self.assertEqual(len(rotated), 4)
                for code, gaps in expected.items():
                    tr = rotated.select(channel=code)[0]
                    mask = _is_masked(self.N, gaps)
                    np.testing.assert_array_equal(
                        np.ma.getmaskarray(tr.data), mask)
                    np.testing.assert_allclose(
                        tr.data.compressed(),
                        ref.select(channel=code)[0].data[~mask])


def suite():
    return unittest.makeSuite(TestMethods, 'test')


if __name__ == '__main__':
    unittest.main(defaultTest='suite')
