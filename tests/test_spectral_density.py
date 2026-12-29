#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Functions to test spectral functions
"""
import unittest
import inspect
import copy
import io
import logging
from pathlib import Path

import numpy as np
from obspy.core import Stream, Trace, UTCDateTime, read

from tiskitpy import SpectralDensity, TimeSpans
from tiskitpy.spectral_density.spectral_density import (
    WINDOW_TAPERS, DEFAULT_OVERLAPS, MAX_OVERLAP)
from make_test_stream import make_test_stream


class TestMethods(unittest.TestCase):
    """
    Test suite
    """

    def setUp(self):
        self.path = (Path(inspect.getfile(inspect.currentframe()))
                     .resolve().parent)
        self.test_path = self.path / "data" / "spectral_density"
        self.stream, self.sineparms = make_test_stream()
        self.sd = SpectralDensity.from_stream(self.stream, window_s=100.0,
                                              overlap=0)
        stream2 = self.stream.copy()
        trace = stream2.select(channel='*3')[0]
        trace.stats['clean_sequence'] = ['ROT']
        self.sd_tagged = SpectralDensity.from_stream(stream2, window_s=100.)
        

    def test_str(self):
        """Test __str__ function"""
        self.assertEqual(
            self.sd.__str__(),
            "SpectralDensity object:\n"
            "\tids=['XX.STA.00.BX1', 'XX.STA.00.BX2', 'XX.STA.00.BX3', 'XX.STA.00.BDH']\n"
            "\tchannel_units=['Counts', 'Counts', 'Counts', 'Counts']\n"
            "\t8192 frequencies, from 0.0061 to 50Hz\n"
            "\tn_windows=6\n"
            "\twindow_type=prol4pi\n"
            "\toverlap=0.0",
        )

    def test_ids(self):
        """Test derived property "ids" """
        self.assertEqual(self.sd.ids, ["XX.STA.00.BX1", "XX.STA.00.BX2",
                                       "XX.STA.00.BX3",  "XX.STA.00.BDH"])
        self.assertEqual(self.sd_tagged.ids, ["XX.STA.00.BX1", "XX.STA.00.BX2",
                                              "XX.STA.00-ROT.BX3",  "XX.STA.00.BDH"])
        self.assertEqual(self.sd_tagged.seed_ids, ["XX.STA.00.BX1", "XX.STA.00.BX2",
                                                   "XX.STA.00.BX3",  "XX.STA.00.BDH"])
        self.assertEqual(self.sd_tagged.seed_id("XX.STA.00-ROT.BX3"),  "XX.STA.00.BX3")
        self.assertEqual(self.sd_tagged.seed_id("XX.STA.00.BX2"),  "XX.STA.00.BX2")

    def test_freqs(self):
        """Test freqs derived property"""
        stop = self.stream[0].stats.sampling_rate / 2
        num = len(self.sd.freqs)
        self.assertTrue(
            np.all(self.sd.freqs == np.arange(1, num + 1) * stop / num)
        )

    def test_other_properties(self):
        """Test other properties"""
        # window_type
        self.assertEqual(self.sd.window_type, "prol4pi")
        sts = self.sd.starttimes
        self.assertEqual(sts[0], self.stream[0].stats.starttime)
        self.assertEqual(len(sts), 6)
        self.assertEqual(sts[1] - sts[0], 16384 / 100.0)
        self.assertEqual(self.sd.n_windows, 6)
        self.assertEqual(self.sd.overlap, 0)
        self.assertAlmostEqual(self.sd.n_independent_windows, 6)

    def test_overlap(self):
        """Test the overlap parameter"""
        self.assertEqual(set(DEFAULT_OVERLAPS), set(WINDOW_TAPERS) | {'bartlett'})
        ws, n = 64, 1000
        st = UTCDateTime(2020, 1, 1)
        stream = Stream([Trace(np.random.default_rng(0).normal(0, 1, n),
                               {'channel': 'BHZ', 'starttime': st})])

        def calc(**kwargs):
            return SpectralDensity.from_stream(stream, window_s=ws,
                                               z_threshold=None, **kwargs)
        # Defaults and specified values
        for taper, default in DEFAULT_OVERLAPS.items():
            for overlap in (None, 0, 0.3, MAX_OVERLAP):
                with self.subTest(taper=taper, overlap=overlap):
                    sd = calc(windowtype=taper, overlap=overlap)
                    expected = default if overlap is None else overlap
                    self.assertEqual(sd.overlap, expected)
                    ss = round(ws*(1-expected))
                    self.assertEqual(sd.n_windows, (n-ws)//ss + 1)
                    self.assertEqual([x-st for x in sd.starttimes],
                                     [i*ss for i in range(sd.n_windows)])
                    if overlap == 0:
                        self.assertAlmostEqual(sd.n_independent_windows,
                                               sd.n_windows)
                    else:
                        self.assertLess(sd.n_independent_windows, sd.n_windows)
                        self.assertGreater(sd.n_independent_windows, n//ws)
        for overlap in (-0.1, 0.96, 1, np.nan):
            with self.assertRaises(ValueError):
                calc(overlap=overlap)
        # Not used if starttimes are provided
        starts = [st, st+100, st+132]
        sd = calc(starttimes=starts, windowtype='hanning')
        self.assertEqual(sd.starttimes, starts)
        self.assertIsNone(sd.overlap)
        # 50% overlapped hanning windows have a correlation of 1/6
        self.assertAlmostEqual(sd.n_independent_windows, 9/(3 + 2/36),
                               places=2)
        # Constructor
        args = (np.array([0.1, 0.5]), ['XX.STA.00.BHZ'], ['m'], 10)
        kwargs = {'chan_clean_sequences': [[]]}
        sd = SpectralDensity(*args, 'hanning', 10., **kwargs)
        self.assertEqual(sd.overlap, 0.5)
        self.assertAlmostEqual(sd.n_independent_windows, 100/(10 + 18/36),
                               places=2)
        sd = SpectralDensity(*args, 'hanning', 10., overlap=0, **kwargs)
        self.assertAlmostEqual(sd.n_independent_windows, 10)
        with self.assertRaises(ValueError):
            SpectralDensity(*args, 'hanning', 10., overlap=1, **kwargs)

    def test_coh_signif(self):
        """The expected fraction of incoherent data exceeds coh_signif()"""
        rng = np.random.default_rng(0)
        for taper, overlap in (('hanning', 0), ('prol1pi', None),
                               ('prol4pi', None), ('prol4pi', 0.9)):
            sds = [SpectralDensity.from_stream(
                Stream([Trace(rng.normal(0, 1, 5120), {'channel': x})
                        for x in ('BHZ', 'BDH')]),
                window_s=256, windowtype=taper, overlap=overlap,
                z_threshold=None) for _ in range(40)]
            for prob in (0.5, 0.95):
                with self.subTest(taper=taper, overlap=overlap, prob=prob):
                    above = np.mean([sd.coherence('*Z', '*H')[8:-8]
                                     > sd.coh_signif(prob) for sd in sds])
                    self.assertAlmostEqual(above/(1-prob), 1, delta=0.25)

    def test_independent_windows(self):
        """n_independent_windows predicts the scatter of the PSD"""
        rng = np.random.default_rng(0)
        for taper in ('hanning', 'prol1pi', 'prol4pi'):
            for overlap in (0, None, 0.9):
                with self.subTest(taper=taper, overlap=overlap):
                    psds = []
                    for _ in range(60):
                        sd = SpectralDensity.from_stream(
                            Stream([Trace(rng.normal(0, 1, 5120),
                                          {'channel': 'BHZ'})]),
                            window_s=256, windowtype=taper, overlap=overlap,
                            z_threshold=None)
                        psds.append(np.real(sd.autospect('*Z'))[8:-8])
                    n = 1/np.mean(np.var(psds, 0, ddof=1)/np.mean(psds, 0)**2)
                    self.assertAlmostEqual(n/sd.n_independent_windows, 1,
                                           delta=0.12)

    def test_autospect(self):
        """Test autospect retrieval function"""
        x = self.sd.autospect("XX.STA.00.BX1")
        # Verify that it returns a numpy array of the right size
        self.assertEqual(x.size, 8192)
        self.assertIsInstance(x, np.ndarray)
        # Verify that a bad channel name raises a ValueError
        self.assertRaises(ValueError, self.sd.autospect, *["blah"])

    def test_crossspect(self):
        """Test crossspect retrieval function"""
        x = self.sd.crossspect("XX.STA.00.BX1", "XX.STA.00.BX2")
        # Verify that it returns a numpy array of the right size
        self.assertEqual(x.size, 8192)
        self.assertIsInstance(x, np.ndarray)
        # Verify that the phase of the cross-spect equals 45°
        sineparm = self.sineparms["XX.STA.00.BX2"][0]
        ifreq = np.argmin(np.abs(self.sd.freqs - sineparm.frequency))
        self.assertAlmostEqual(np.degrees(np.angle(x[ifreq])), sineparm.phase,
                               places=2)
        # Verify that crossspect for same channel is same as autospect
        chan = "XX.STA.00.BX1"
        self.assertTrue(np.all(self.sd.crossspect(chan, chan)
                        == self.sd.autospect(chan)))

    def test_channel_id(self):
        """Test channel_id() function"""
        # Verify that a bad channel id raises a ValueError
        with self.assertRaises(ValueError):
            self.sd.channel_id("blah")
        # Verify that a bad channel type raises a TypeError
        with self.assertRaises(TypeError):
            self.sd.channel_id(2)
        # Verify that a good channel name returns nothing
        self.assertEqual(self.sd.channel_id("XX.STA.00.BX1"), "XX.STA.00.BX1")
        self.assertEqual(self.sd.channel_id("*BX1"), "XX.STA.00.BX1")
        # Verify that multiple fitting channel name raises a ValueError
        with self.assertRaises(ValueError):
            self.sd.channel_id("*.BX*")

    def test_replace_channel_id(self):
        """Test replace_channel_id() method"""
        x = copy.deepcopy(self.sd)
        x.replace_channel_id("XX.STA.00.BX1", "toto")
        self.assertEqual(x.ids, ["toto", "XX.STA.00.BX2",
                                 "XX.STA.00.BX3", 'XX.STA.00.BDH'])
        self.assertTrue(
            np.all(x.autospect("toto") == self.sd.autospect("XX.STA.00.BX1"))
        )

    def test_channel_units(self):
        """Test channel_units function"""
        # No response in test case, so units are Counts
        self.assertEqual(self.sd.channel_units("XX.STA.00.BX1"), "Counts")

    def test_units(self):
        """Test units function"""
        # No response in test case, so units are (Counts)^2/Hz
        self.assertEqual(
            self.sd.units("XX.STA.00.BX1", "XX.STA.00.BX2"), "(Counts)^2/Hz"
        )

    def test_coherence(self):
        """Test coherence retrieval function"""
        x = self.sd.coherence("XX.STA.00.BX1", "XX.STA.00.BX2")
        # self.sd.plot_coherences()
        # Verify that coherence at shared frequency is nearly 1.0
        f = 13
        ifreq = np.argmin(np.abs(self.sd.freqs - f))
        self.assertAlmostEqual(x[ifreq], 1.0, places=6)

    def test_make_class(self):
        # test window_s > data_len
        self.assertRaises(ValueError, SpectralDensity.from_stream,
                          *[self.stream], **dict(window_s=2000.0))

    def test_spectral_density_values(self):
        delfreq = self.sd.freqs[1] - self.sd.freqs[0]
        # self.sd.plot(overlay=True)
        ihf = 3  # half-width of frequency bins to sum
        # The area under a sinusoid's peak is its variance: amplitude**2 / 2
        # First channel's main peak is at 13 Hz
        s = self.sd.autospect("XX.STA.00.BX1")
        sp = self.sineparms["XX.STA.00.BX1"][0]
        ifreq = np.argmin(np.abs(self.sd.freqs - sp.frequency))
        self.assertAlmostEqual(
            np.sqrt(np.sum(s[ifreq - ihf: ifreq + ihf]) * delfreq),
            sp.amplitude / np.sqrt(2), delta=0.01)
        # Second channel should have peaks at 13, 10 and 42 Hz
        s = self.sd.autospect("XX.STA.00.BX2")
        for sp in self.sineparms["XX.STA.00.BX2"]:
            ifreq = np.argmin(np.abs(self.sd.freqs - sp.frequency))
            self.assertAlmostEqual(
                np.sqrt(np.sum(s[ifreq - ihf: ifreq + ihf]) * delfreq),
                sp.amplitude / np.sqrt(2), delta=0.01)

    def test_psd_level(self):
        """The area under a one-sided PSD is the variance of the data"""
        npts = 100000
        rng = np.random.default_rng(0)
        for sr in (0.1, 1., 62.5, 100.):
            sine = 10 * np.sin(2 * np.pi * 0.1 * np.arange(npts))
            noise = rng.normal(0, 3, npts)
            for data in (sine, noise):
                for windowtype in ('prol1pi', 'prol4pi', 'hanning'):
                    trace = Trace(data.copy(), dict(sampling_rate=sr,
                                                    channel='BHZ'))
                    sd = SpectralDensity.from_stream(
                        Stream([trace]), window_s=1024/sr, z_threshold=None,
                        windowtype=windowtype)
                    area = np.sum(np.abs(sd.autospect('*Z'))) * sd.freqs[0]
                    self.assertAlmostEqual(area / np.var(data), 1, delta=0.03)

    def test_power_of_two(self):
        """Test the number of samples in each window"""
        npts = 20000
        rng = np.random.default_rng(0)
        for sr in (0.1, 62.5, 100.):
            data = (rng.normal(0, 0.01, npts)
                    + np.sin(2 * np.pi * 0.1 * np.arange(npts)))
            stream = Stream([Trace(data, dict(sampling_rate=sr,
                                              channel='BHZ'))])
            for pts, kwargs, expected in (
                    (5000, {}, 8192),
                    (5000, {'power_of_two': True}, 8192),
                    (5000, {'power_of_two': False}, 5000),
                    (4999.2, {'power_of_two': False}, 5000),
                    (4998, {'power_of_two': False}, 4998),   # 2*3*7^2*17
                    (9998, {'power_of_two': False}, 9998),   # 2*4999
                    (8192, {'power_of_two': False}, 8192)):
                with self.subTest(sr=sr, pts=pts, kwargs=kwargs):
                    sd = SpectralDensity.from_stream(
                        stream, window_s=pts/sr, z_threshold=None, **kwargs)
                    self.assertAlmostEqual(sd.window_seconds * sr, expected)
                    self.assertEqual(len(sd.freqs), expected / 2)
                    self.assertAlmostEqual(sd.freqs[-1], sr / 2)
                    psd = np.abs(sd.autospect('*Z'))
                    self.assertAlmostEqual(
                        np.sum(psd) * sd.freqs[0] / np.var(data), 1,
                        delta=0.03)
                    self.assertLessEqual(
                        abs(sd.freqs[np.argmax(psd)] - 0.1 * sr),
                        sd.freqs[0] / 2 * 1.001)
        # Window as long as the data, with an odd number of samples
        stream[0].data = stream[0].data[:4999]
        sd = SpectralDensity.from_stream(stream, window_s=4999/sr,
                                         power_of_two=False)
        self.assertAlmostEqual(sd.window_seconds * sr, 4998)

    def test_sliding_window(self):
        """Test the _sliding_window() function"""
        logging.disable()
        npts = 100000
        logging.disable(logging.NOTSET)
        # Window longer than the data
        self.assertEqual(SpectralDensity._sliding_window(npts, 200000), [])
        # Window almost as long as the data
        offsets = SpectralDensity._sliding_window(npts, 65536)
        self.assertEqual(len(offsets), 1)
        # Window much smaller than the data
        offsets = SpectralDensity._sliding_window(npts, 64)
        self.assertEqual(len(offsets), 1562)
        # Normal window size
        offsets = SpectralDensity._sliding_window(npts, 10000)
        self.assertEqual(len(offsets), 10)
        offsets = SpectralDensity._sliding_window(npts, 10001)
        self.assertEqual(len(offsets), 9)
        # Overlap
        offsets = SpectralDensity._sliding_window(npts, 10000, ss=9000)
        self.assertEqual(len(offsets), 11)

    def test_make_windows(self):
        """Test the _make_windows() function"""
        # Test a window = data but whos power of two is larger
        logging.disable()
        tr = self.stream[0]  # 1000 s at 100 sps
        logging.disable(logging.NOTSET)
        cls = SpectralDensity
        tr_start = tr.stats.starttime
        tr_end = tr.stats.endtime
        sr = 100
        wind_s = 100
        ws = sr*wind_s  # Standard window length in samples
        ws_toolong = 200000  # Window length > data

        # Test error cases
        # no TimeSpan within the data
        ts = TimeSpans(start_times=[tr_end+wind_s], end_times=[tr_end+10*wind_s])
        a, sts = cls._make_windows(tr, ws, ws, "hanning", None, ts)
        # starttimes outside of trace times
        starttimes = [tr_start + x for x in (-1, 100, 200)]
        with self.assertRaises(ValueError):
            cls._make_windows(tr, ws, ws, "hanning", starttimes, None)
        starttimes = [tr_start + x for x in (0, 100, 2000)]
        with self.assertRaises(ValueError):
            cls._make_windows(tr, ws, ws, "hanning", starttimes, None)
        
        # Test non-errors
        starttimes = [tr_start + x for x in (0, 100, 200, 300)]
        ts = TimeSpans(start_times=[tr_start], end_times=[tr_end+1])
        a, sts = cls._make_windows(tr, ws, ws, "hanning", None, None)
        self.assertEqual(a.shape, (10, ws))
        self.assertEqual(a.shape[0], len(sts))
        a, sts = cls._make_windows(tr, ws, ws, "hanning", None, ts)
        self.assertEqual(a.shape, (10, ws))
        self.assertEqual(a.shape[0], len(sts))
        a, sts = cls._make_windows(tr, ws, ws, "hanning", starttimes, None)
        self.assertEqual(a.shape, (len(starttimes), ws))
        self.assertEqual(a.shape[0], len(sts))
        # time_spans outside of specified range (just skips bad times)
        ts = TimeSpans(start_times=[tr_start+wind_s], end_times=[tr_end+wind_s])
        a, sts = cls._make_windows(tr, ws, ws, "hanning", None, ts)
        self.assertEqual(a.shape, (9, ws))
        ts = TimeSpans(start_times=[tr_start-wind_s], end_times=[tr_end-wind_s+1])
        a, sts = cls._make_windows(tr, ws, ws, "hanning", None, ts)
        self.assertEqual(a.shape, (9, ws))
        # Window longer than the data
        self.assertEqual(cls._make_windows(tr, ws_toolong, ws_toolong,
                         "hanning",None, None), (None, None))
       
        # Test other errors
        # Bad window_taper name
        with self.assertRaises(ValueError):
            cls._make_windows(tr, ws, ws, "harpo", None, None)
        # Both starttimes and time_spans specified
        with self.assertRaises(RuntimeError):
            cls._make_windows(tr, ws, ws, "hanning", starttimes, ts)

    def test_integer_data(self):
        """Spectra do not depend on the data type, even for a few counts"""
        data = np.round(np.random.default_rng(0).normal(0, 2, 50000))
        spects = []
        for dtype in (np.int32, np.float32, np.float64):
            stream = Stream([Trace(data.astype(dtype), {'channel': 'BHZ'})])
            sd = SpectralDensity.from_stream(stream)
            spects.append(sd.autospect('*Z'))
        np.testing.assert_allclose(spects[0], spects[2])
        np.testing.assert_allclose(spects[1], spects[2])

    def test_remove_outliers(self):
        """Test the _remove_outliers() method"""
        # Create a 15-element data array with 3 elements whose variance is > 3
        # 2 with variance > 10, 1 with variance > 100
        t = np.arange(0, 100, 0.01)
        amps = [1.05, 1.1, 1.1, 1.1, 1.1, 1.09, 1.11, 1.12, 1.1, 1.13, 1.15, 2.5, 3.5, 20, 200]
        data = np.sin(t) + 1j*np.cos(t)
        A = [am*data for am in amps]
        # for am in amps:
        #     A.append(am*data)
        fts = {'test': np.array(A),
               'ch2': 10*np.array(A)}
        sts = ['test' for x in A]
        self.assertEqual(len(sts), len(amps))
        
        # Test the method
        ft, newsts = SpectralDensity._remove_outliers(fts, sts)
        self.assertEqual(len(newsts), 13)
        ft, newsts = SpectralDensity._remove_outliers(fts, sts, z_threshold=3.5)
        self.assertEqual(len(newsts), 15)
        ft, newsts = SpectralDensity._remove_outliers(fts, sts, z_threshold=2.2)
        self.assertEqual(len(newsts), 9)


class TestLogFrequencyRejection(unittest.TestCase):
    """Optional equal weight per log-frequency interval (#38)."""

    def test_log_mean(self):
        # A power law is a straight line in log power vs log frequency.
        # Its mean is the midpoint of the two endpoint values.
        freq = np.arange(1., 65.)
        ft = np.array([freq, 2j * freq**-2])
        expected = [np.log10(64), np.log10(4) - 2*np.log10(64)]
        np.testing.assert_allclose(
            SpectralDensity._log_frequency_mean(ft), expected, atol=1e-12)
        np.testing.assert_allclose(
            SpectralDensity._log_frequency_mean(ft[:, :1]),
            [0, np.log10(4)], atol=1e-12)

    def test_low_frequency_outlier(self):
        # One anomalous low bin out of 512 has little linear-bin weight.
        # A flat second channel must not hide the first channel's outlier.
        ft = 10**np.linspace(-0.1, 0.1, 21)[:, None] * np.ones((21, 512))
        ft[10, 0] *= 1e5
        sts = list(range(len(ft)))
        spectra = {'Z': ft, 'P': np.zeros_like(ft)}
        reject = SpectralDensity._remove_outliers
        self.assertEqual(reject({'Z': ft}, sts)[1], sts)
        kept, times = reject(spectra, sts, log_f=True)
        self.assertEqual(times, sts[:10] + sts[11:])
        for key in spectra:
            np.testing.assert_array_equal(kept[key],
                                          np.delete(spectra[key], 10, axis=0))

    def test_from_stream(self):
        # A low-frequency burst on an otherwise repeated background.
        n = 1024
        wave = np.random.default_rng(1234).normal(size=n)
        data = 10**np.linspace(-0.12, 0.12, 21)[:, None] * wave
        data[10] += 100 * np.cos(2*np.pi*np.arange(n)/n)
        tr = Trace(data.ravel(), dict(channel='BHZ', sampling_rate=1.))
        stream = Stream([tr])
        options = dict(window_s=n, overlap=0, windowtype='hanning')
        calc = SpectralDensity.from_stream
        default = calc(stream, **options)
        self.assertEqual(default.n_windows, 21)
        weighted = calc(stream, log_f=True, **options)
        self.assertEqual(weighted.starttimes,
                         default.starttimes[:10] + default.starttimes[11:])
        disabled = calc(stream, z_threshold=None, log_f=True, **options)
        self.assertEqual(disabled.starttimes, default.starttimes)
        explicit = calc(stream, window_s=n, starttimes=default.starttimes,
                        log_f=True, windowtype='hanning')
        self.assertEqual(explicit.starttimes, default.starttimes)


class TestGaps(unittest.TestCase):
    """
    Test that data gaps are never used, whichever channel they are on

    Z = 2P + noise + a slow large sine: expect Z/P = 2.00, coherence = 0.941
    """
    START = UTCDateTime(2013, 7, 17)  # covered by test_cat.qml
    GAPS = [(20000, 40000), (90000, 95000), (150000, 151500)]
    OTHER_GAPS = [(60000, 70000), (120000, 126000)]

    @classmethod
    def setUpClass(cls):
        n = 200000
        rng = np.random.default_rng(0)
        cls.P = rng.normal(0, 1000, n)
        cls.Z = (2*cls.P + rng.normal(0, 500, n)
                 + 20000*np.sin(2*np.pi*np.arange(n)/50000))
        cls.eq_file = str(Path(__file__).resolve().parent / "data"
                          / "time_spans" / "test_cat.qml")

    def setUp(self):
        logging.disable()

    def tearDown(self):
        logging.disable(logging.NOTSET)

    def _trace(self, data, channel, gaps=(), sampling_rate=1.):
        if gaps:
            data = np.ma.masked_array(data.copy(), np.zeros(len(data), bool))
            for i, j in gaps:
                data[i:j] = np.ma.masked
        return Trace(data, {'network': 'XX', 'station': 'STA',
                            'location': '00', 'channel': channel,
                            'sampling_rate': sampling_rate,
                            'starttime': self.START})

    def _stream(self, z_gaps=(), p_gaps=(), **kwargs):
        return Stream([self._trace(self.Z, 'BHZ', z_gaps, **kwargs),
                       self._trace(self.P, 'BDH', p_gaps, **kwargs)])

    def _n_touching(self, sd, gaps, sampling_rate=1.):
        """Number of windows containing at least one gap sample"""
        starts = [round((x-self.START)*sampling_rate) for x in sd.starttimes]
        ws = round(sd.window_seconds*sampling_rate)
        return sum(any(x < j and x+ws > i for i, j in gaps) for x in starts)

    def _assert_good(self, sd, gaps):
        z, p = sd.channel_id('*Z'), sd.channel_id('*H')
        f = sd.freqs > 0.01
        ratio = np.mean(np.real(sd.crossspect(p, z)/sd.autospect(p))[f])
        self.assertAlmostEqual(ratio, 2.00, delta=0.01)
        self.assertAlmostEqual(np.mean(np.abs(sd.coherence(p, z))[f]), 0.941,
                               delta=0.01)
        self.assertEqual(self._n_touching(sd, gaps), 0)

    def test_gaps_by_channel(self):
        """Gaps on either, both, or differently on each channel"""
        for z_gaps, p_gaps in (((), ()),
                               (self.GAPS, self.GAPS),
                               (self.GAPS, ()),
                               ((), self.GAPS),
                               (self.GAPS, self.OTHER_GAPS)):
            with self.subTest(z_gaps=z_gaps, p_gaps=p_gaps):
                stream = self._stream(z_gaps, p_gaps)
                all_gaps = list(z_gaps) + list(p_gaps)
                sd = SpectralDensity.from_stream(stream, z_threshold=None)
                self._assert_good(sd, all_gaps)
                # Gaps do not change channel order or names
                self.assertEqual(sd.ids, ['XX.STA.00.BHZ', 'XX.STA.00.BDH'])
                # Split traces give the same result
                sd_split = SpectralDensity.from_stream(stream.split(),
                                                       z_threshold=None)
                self.assertEqual(sd.starttimes, sd_split.starttimes)
                np.testing.assert_array_equal(
                    sd.crossspect('*Z', '*H'), sd_split.crossspect('*Z', '*H'))

    def test_input_not_modified(self):
        stream = self._stream(self.GAPS)
        original = stream.copy()
        SpectralDensity.from_stream(stream)
        for tr, orig in zip(stream, original):
            np.testing.assert_array_equal(np.ma.getmaskarray(tr.data),
                                          np.ma.getmaskarray(orig.data))
            self.assertEqual(tr.stats, orig.stats)

    def test_gaps_with_options(self):
        """Gaps plus avoid_spans, time_spans, starttimes and remove_eqs"""
        st = self.START
        stream = self._stream(self.GAPS, self.OTHER_GAPS)
        gaps = self.GAPS + self.OTHER_GAPS
        avoid = TimeSpans([[st+170000, st+175000]])
        use = TimeSpans([[st+30000, st+65000], [st+160000, st+190000]])

        def calc(**kwargs):
            return SpectralDensity.from_stream(stream, z_threshold=None,
                                               **kwargs)
        self._assert_good(calc(avoid_spans=avoid), gaps+[(170000, 175000)])
        sd = calc(time_spans=use)
        self._assert_good(sd, gaps)
        self.assertGreaterEqual(min(sd.starttimes), st+40000)
        sd = calc(time_spans=use, avoid_spans=avoid)
        self._assert_good(sd, gaps+[(170000, 175000)])
        self.assertGreaterEqual(min(sd.starttimes), st+40000)
        self._assert_good(calc(avoid_spans=TimeSpans([])), gaps)
        # remove_eqs alone and combined
        eqs = TimeSpans.from_eqs(stream, eq_file=self.eq_file)
        eqs = [(s-st, e-st) for s, e in eqs.spans]
        self._assert_good(calc(remove_eqs=self.eq_file), gaps+eqs)
        self._assert_good(calc(remove_eqs=self.eq_file, avoid_spans=avoid,
                               time_spans=TimeSpans([[st, st+190000]])),
                          gaps+eqs+[(170000, 175000)])
        # starttimes: the one that touches a gap is dropped
        sd = calc(starttimes=[st+1000, st+19500, st+50000])
        self.assertEqual(sd.starttimes, [st+1000, st+50000])
        for kwargs in ({'time_spans': use}, {'avoid_spans': avoid},
                       {'remove_eqs': self.eq_file}):
            with self.assertRaises(RuntimeError):
                calc(starttimes=[st+1000], **kwargs)

    def test_edge_gaps(self):
        """One channel starts late and ends early"""
        stream = self._stream()
        stream[1].trim(self.START+5000, self.START+180000)
        sd = SpectralDensity.from_stream(stream, z_threshold=None)
        self._assert_good(sd, [(0, 5000), (180001, 200000)])
        # Same thing with masked edges
        gaps = [(0, 5000), (180001, 200000)]
        sd_mask = SpectralDensity.from_stream(self._stream((), gaps),
                                              z_threshold=None)
        self.assertEqual(sd.starttimes, sd_mask.starttimes)

    def test_segment_one_window_long(self):
        """Only good data is exactly as long as, or one less than, a window"""
        st = self.START
        stream = self._stream([(0, 5000), (5000+1024, 200000)])
        sd = SpectralDensity.from_stream(stream, z_threshold=None)
        self.assertEqual(sd.starttimes, [st+5000])
        stream = self._stream([(0, 5000), (5000+1023, 200000)])
        with self.assertRaises(ValueError):
            SpectralDensity.from_stream(stream, z_threshold=None)

    def test_sampling_rates(self):
        """Segments start on the right sample at all sampling rates"""
        rng = np.random.default_rng(1)
        for sr in (0.1, 50., 62.5, 100.):
            # Many short gaps, each followed by exactly 2 windows of data
            first = np.cumsum(rng.integers(3, 50, 40) + 2*1024)
            gaps = [(int(x), int(y)-2*1024)
                    for x, y in zip(first[:-1], first[1:])]
            with self.subTest(sampling_rate=sr):
                stream = self._stream(gaps, (), sampling_rate=sr)
                avail = 2*len(gaps) - 2
                sd = SpectralDensity.from_stream(stream, window_s=1024/sr,
                                                 z_threshold=None, overlap=0)
                starts = {round((x-self.START)*sr) for x in sd.starttimes}
                self.assertEqual(self._n_touching(sd, gaps, sr), 0)
                for _, j in gaps:
                    self.assertTrue({j, j+1024} <= starts)
                self.assertGreater(sd.n_windows, avail)
                self.assertAlmostEqual(sd.window_seconds, 1024/sr)

    def test_cutout_and_write(self):
        """Cut-out data are avoided, before and after writing to miniSEED"""
        st = self.START
        cut = TimeSpans([[st+i, st+j-1] for i, j in self.GAPS]
                        ).cutout(self._stream())
        # Only one channel has a gap at the start
        cut[1].data[:3000] = np.ma.masked
        gaps = self.GAPS + [(0, 3000)]
        avoid = TimeSpans([[st+170000, st+175000]])
        buf = io.BytesIO()
        cut.write(buf, format='MSEED')
        buf.seek(0)
        sds = [SpectralDensity.from_stream(x, z_threshold=None,
                                           avoid_spans=avoid)
               for x in (cut, read(buf, format='MSEED'))]
        for sd in sds:
            self._assert_good(sd, gaps + [(170000, 175000)])
        self.assertEqual(sds[0].starttimes, sds[1].starttimes)

    def test_avoid_constant(self):
        """Zero-filled gaps are avoided, on either channel, unless disabled"""
        st = self.START
        for channels in ((0, 1), (0,), (1,)):
            with self.subTest(channels=channels):
                stream = self._stream()
                for k in channels:
                    stream[k].data = stream[k].data.copy()
                    for i, j in self.GAPS:
                        stream[k].data[i:j] = 0
                sd = SpectralDensity.from_stream(stream, z_threshold=None)
                self._assert_good(sd, self.GAPS)
                # Same as for masked data
                sd_mask = SpectralDensity.from_stream(
                    self._stream(*[self.GAPS if k in channels else ()
                                   for k in (0, 1)]), z_threshold=None)
                self.assertEqual(sd.starttimes, sd_mask.starttimes)
                np.testing.assert_array_equal(sd.crossspect('*Z', '*H'),
                                              sd_mask.crossspect('*Z', '*H'))
                sd = SpectralDensity.from_stream(stream, z_threshold=None,
                                                 avoid_constant=None)
                self.assertGreater(self._n_touching(sd, self.GAPS), 0)
        sd = SpectralDensity.from_stream(stream, z_threshold=None,
                                         starttimes=[st+1000, st+25000])
        self.assertEqual(sd.starttimes, [st+1000])
        # One channel is dead
        stream[1].data = np.zeros(len(stream[1]))
        with self.assertRaisesRegex(ValueError, 'XX.STA.00.BDH'):
            SpectralDensity.from_stream(stream)

    def _expected_starts(self, bad, ws, ss):
        """First sample of each window, counting one sample at a time"""
        starts, n_good = [], 0
        for i, is_bad in enumerate(bad):
            n_good = 0 if is_bad else n_good + 1
            if n_good >= ws and (n_good - ws) % ss == 0:
                starts.append(i - ws + 1)
        return starts

    def test_avoid_spans_same_as_gaps(self):
        """Gaps, avoid_spans and a mixture give identical results"""
        st, n, ws = self.START, 3000, 64
        # Includes one-sample, overlapping and edge gaps, and a segment that is
        # one sample too short
        gaps = [(0, 10), (300, 301), (500, 620), (600, 650),
                (650+ws-1, 720), (720+2*ws, 860), (2990, 3000)]
        bad = np.zeros(n, bool)
        for i, j in gaps:
            bad[i:j] = True
        for sr, overlap, ss in ((1., 0, 64), (30., 0, 64), (100., 0, 64),
                                (0.1, None, 22), (30., None, 22),
                                (62.5, 0.5, 32), (100., 0.95, 3)):
            expected = self._expected_starts(bad, ws, ss)

            def stream(z_gaps=(), p_gaps=()):
                return Stream([self._trace(d[:n], c, g, sr) for d, c, g in
                               ((self.Z, 'BHZ', z_gaps),
                                (self.P, 'BDH', p_gaps))])

            def spans(gaps, shift=0.):
                return TimeSpans([[st+(i-shift)/sr, st+(j-1+shift)/sr]
                                  for i, j in gaps])

            def calc(stream, avoid=None):
                return SpectralDensity.from_stream(
                    stream, window_s=ws/sr, z_threshold=None,
                    avoid_spans=avoid, overlap=overlap)
            ref = calc(stream(gaps, gaps))
            mixed = stream(gaps[:2], gaps[2:4])
            # Spans can go beyond the data, and are not modified
            beyond = spans(gaps[:-1] + [(2990, 9000), (-500, 10)])
            beyond_spans = beyond.spans
            for name, sd in {
                    'gaps': ref,
                    'avoid_spans': calc(stream(), spans(gaps)),
                    'between samples': calc(stream(), spans(gaps, 0.4)),
                    'from_gaps': calc(stream(), TimeSpans.from_gaps(
                        stream(gaps[:4], gaps[4:]))),
                    'cutout': calc(spans(gaps).cutout(stream())),
                    'mixed': calc(mixed, spans(gaps[4:])),
                    'mixed, split': calc(mixed.split(), spans(gaps[4:])),
                    'beyond data': calc(stream(), beyond),
                    'avoided_spans': calc(stream(), ref.avoided_spans)
                    }.items():
                with self.subTest(sampling_rate=sr, overlap=overlap,
                                  name=name):
                    self.assertEqual([round((x-st)*sr) for x in sd.starttimes],
                                     expected)
                    np.testing.assert_array_equal(
                        sd.crossspect('*Z', '*H'), ref.crossspect('*Z', '*H'))
            self.assertEqual(beyond.spans, beyond_spans)

    def test_avoided_spans_reuse(self):
        """avoided_spans give the same windows, even if samples are offset"""
        rng = np.random.default_rng(2)
        for sr in (1., 30., 100.):
            stream = self._stream(self.GAPS, self.OTHER_GAPS, sampling_rate=sr)
            starts = sorted(rng.choice(190, 60, replace=False))
            sd = SpectralDensity.from_stream(  # isolated windows
                self._stream(sampling_rate=sr), window_s=1024/sr,
                starttimes=[self.START + int(x)*1024/sr for x in starts])
            sd_gaps = SpectralDensity.from_stream(stream, window_s=1024/sr,
                                                  z_threshold=None)
            sd_reject = SpectralDensity.from_stream(
                stream, window_s=1024/sr, z_threshold=1.5, overlap=0)
            # The isolated windows do not overlap
            for x, overlap in ((sd, 0), (sd_gaps, 0.65), (sd_reject, 0)):
                for offset in (0, 0.3, -0.3):
                    with self.subTest(sampling_rate=sr, offset=offset):
                        other = self._stream(sampling_rate=sr)
                        for tr in other:
                            tr.stats.starttime += offset/sr
                        new = SpectralDensity.from_stream(
                            other, window_s=1024/sr, z_threshold=None,
                            avoid_spans=x.avoided_spans, overlap=overlap)
                        self.assertEqual(new.n_windows, x.n_windows)
                        for a, b in zip(new.starttimes, x.starttimes):
                            self.assertLess(abs(a-b)*sr, 1)

    def test_starttimes_reuse(self):
        """starttimes reproduce overlapping windows left by z_threshold"""
        stream = self._stream(self.GAPS)
        sd = SpectralDensity.from_stream(stream, z_threshold=1.5)
        self.assertLess(sd.n_windows, SpectralDensity.from_stream(
            stream, z_threshold=None).n_windows)
        new = SpectralDensity.from_stream(stream, starttimes=sd.starttimes)
        self.assertEqual(new.starttimes, sd.starttimes)
        np.testing.assert_array_equal(new.crossspect('*Z', '*H'),
                                      sd.crossspect('*Z', '*H'))
        self.assertEqual(new.n_independent_windows, sd.n_independent_windows)

    def test_all_gap(self):
        with self.assertRaises(ValueError):
            SpectralDensity.from_stream(
                self._stream([(0, 100000)], [(100000, 200000)]))


def suite():
    return unittest.makeSuite(TestMethods, "test")


if __name__ == "__main__":
    unittest.main(defaultTest="suite")
