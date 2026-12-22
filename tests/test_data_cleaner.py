#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Functions to test spectral functions
"""
import io
import unittest

import numpy as np
from obspy.core import Stream, Trace, UTCDateTime, read

from tiskitpy import SpectralDensity, DataCleaner
from tiskitpy.util_classes import CleanSequence as CS
from make_test_stream import make_test_stream


class TestMethods(unittest.TestCase):
    """
    Test suite
    """

    def setUp(self):
        # self.path = (Path(inspect.getfile(inspect.currentframe()))
        #              .resolve().parent)
        # self.test_path = self.path / "data" / "data_cleaner"
        self.window_s = 100.0

        self.stream, self.sineparms = make_test_stream()
        self.dc1 = DataCleaner(self.stream, remove_list=["XX.STA.00.BX1"], overlap=0,
                               window_s=self.window_s)
        self.dc12 = DataCleaner(self.stream, remove_list=["*1", "*2"], overlap=0,
                                window_s=self.window_s)

    def test_str(self):
        """Test __str__ function"""
        self.assertEqual(
            self.dc1.__str__(),
            "DataCleaner object:\n"
            " 6 starttimes\n"
            " response_functions = RFList object:\n"
            "   Step | Channel to remove  | Channels to remove from\n"
            "   ==== | ================== | ========================================\n"
            "      1 | XX.STA.00.BX1      | ['XX.STA.00.BX2', 'XX.STA.00.BX3', 'XX.STA.00.BDH']\n"
        )
        self.maxDiff=None
        self.assertEqual(
            self.dc12.__str__(),
            "DataCleaner object:\n"
            " 6 starttimes\n"
            " response_functions = RFList object:\n"
            "   Step | Channel to remove  | Channels to remove from\n"
            "   ==== | ================== | ========================================\n"
            "      1 | XX.STA.00.BX1      | ['XX.STA.00.BX2', 'XX.STA.00.BX3', 'XX.STA.00.BDH']\n"
            "      2 | XX.STA.00-1.BX2    | ['XX.STA.00-1.BX3', 'XX.STA.00-1.BDH']\n"
        )

    def test_apply_to_sdf(self):
        """Test apply_to_sdf function"""
        sdf = SpectralDensity.from_stream(self.stream, window_s=self.window_s)
        seed_ids = ['XX.STA.00.BX1', 'XX.STA.00.BX2', 'XX.STA.00.BX3', 'XX.STA.00.BDH']
        
        # Test dc1 (one channel removed)
        ch_ids = ['XX.STA.00.BX1', 'XX.STA.00-1.BX2', 'XX.STA.00-1.BX3', 'XX.STA.00-1.BDH']
        cleaned = self.dc1.apply_to_sdf(sdf)
        self.assertEqual(cleaned.ids, ch_ids)
        self.assertEqual(cleaned.seed_ids, seed_ids)
        for ch_id, cleaned_ids in {
            'XX.STA.00.BX1': [],
            'XX.STA.00-1.BX2': ['XX.STA.00.BX1'],
            'XX.STA.00-1.BX3': ['XX.STA.00.BX1'],
            'XX.STA.00-1.BDH': ['XX.STA.00.BX1']}.items():
            self.assertEqual(cleaned.clean_sequence(ch_id), cleaned_ids)
        
        # Test dc12 (two channels removed)
        ch_ids = ['XX.STA.00.BX1', 'XX.STA.00-1.BX2', 'XX.STA.00-1-2.BX3',                 'XX.STA.00-1-2.BDH']
        clean_seqs = [[],         ['XX.STA.00.BX1'], ['XX.STA.00.BX1','XX.STA.00-1.BX2'], ['XX.STA.00.BX1','XX.STA.00-1.BX2']]
        cleaned = self.dc12.apply_to_sdf(sdf)
        self.assertEqual(cleaned.seed_ids, seed_ids)
        self.assertEqual(cleaned.ids, ch_ids)
        self.assertEqual([cleaned.clean_sequence(x) for x in ch_ids], clean_seqs)
        for ch_id, cleaned_ids in {
            'XX.STA.00.BX1': [],
            'XX.STA.00-1.BX2': ['XX.STA.00.BX1'],
            'XX.STA.00-1-2.BX3': ['XX.STA.00.BX1','XX.STA.00-1.BX2'],
            'XX.STA.00-1-2.BDH': ['XX.STA.00.BX1','XX.STA.00-1.BX2']}.items():
            self.assertEqual(cleaned.clean_sequence(ch_id), cleaned_ids)

    def test_apply_to_streams_sdf(self):
        """Test apply_to_streams_sdf function"""
        for fast_calc in (False, True):
            # cleaned = self.dc.apply_to_streams_sdf(self.stream)
            cleaned = self.dc1.apply_to_streams_sdf(self.stream,
                                                   window_s=self.window_s)
            # cleaned.plot(overlay=True)

    def test_apply(self):
        """Test apply and SpectralDensity.from_stream() functions"""
        # for itd in (False, True):
        # Time domain too slow for these tests
        clean_tests = [
            {'cleaner': self.dc1,
             'seed_ids':   ['XX.STA.00.BX1', 'XX.STA.00.BX2',   'XX.STA.00.BX3',   'XX.STA.00.BDH' ],
             'clean_seqs': [[],             ['XX.STA.00.BX1'], ['XX.STA.00.BX1'], ['XX.STA.00.BX1']],
             'out_ids':    ['XX.STA.00.BX1', 'XX.STA.00-1.BX2', 'XX.STA.00-1.BX3', 'XX.STA.00-1.BDH'],
             },
             {'cleaner': self.dc12,
              'seed_ids':   ['XX.STA.00.BX1', 'XX.STA.00.BX2',   'XX.STA.00.BX3',                    'XX.STA.00.BDH' ],
              'clean_seqs': [[],              ['XX.STA.00.BX1'], ['XX.STA.00.BX1', 'XX.STA.00.BX2'], ['XX.STA.00.BX1', 'XX.STA.00.BX2']],
              'out_ids':    ['XX.STA.00.BX1', 'XX.STA.00-1.BX2', 'XX.STA.00-1-2.BX3',                'XX.STA.00-1-2.BDH'],
             }]
        for itd in (False,):
            for dc in clean_tests:
                # Create a stream using the data cleaner
                cleaned = dc['cleaner'].apply(self.stream, in_time_domain=itd)
                self.assertEqual([x.id for x in cleaned], dc['seed_ids'])
                self.assertEqual([x.stats.get('clean_sequence', []) for x in cleaned],
                                 dc['clean_seqs'])
                self.assertEqual([x.id for x in CS.seedid_tag(cleaned)], dc['out_ids'])

                # Create a SpectralDensity object using the DataCleaner
                sdf_cleaned = SpectralDensity.from_stream(
                    self.stream, data_cleaner=dc['cleaner'], window_s=self.window_s)
                self.assertEqual(sdf_cleaned.seed_ids, dc['seed_ids'])
                self.assertEqual([sdf_cleaned.clean_sequence(x) for x in sdf_cleaned.ids],
                                 dc['clean_seqs'])
                self.assertEqual(sdf_cleaned.ids, dc['out_ids'])

    def test_apply_values(self):
        """Coherent noise is removed, in the time and frequency domains"""
        npts, sr = 20000, 62.5
        rng = np.random.default_rng(0)
        noise, signal = rng.normal(0, 1, npts), rng.normal(0, 0.1, npts)
        # Noise arrives at different times on the vertical channel
        for lags in ([1., .6, .4], [0., 0., 1.]):
            z = signal + np.convolve(noise, lags)[:npts]
            stream = Stream([
                Trace(x.copy(), dict(sampling_rate=sr, network='XX',
                                     station='STA', channel=c))
                for x, c in ((noise, 'BDH'), (z, 'BHZ'))])
            for power_of_two in (True, False):
                cleaner = DataCleaner(stream, ['*H'], window_s=1000/sr,
                                      power_of_two=power_of_two)
                for itd in (False, True):
                    with self.subTest(lags=lags, power_of_two=power_of_two,
                                      in_time_domain=itd):
                        cleaned = cleaner.apply(stream, in_time_domain=itd)
                        self.assertEqual(
                            cleaned.select(channel='*Z')[0].stats.npts, npts)
                        error = cleaned.select(channel='*Z')[0].data - signal
                        self.assertLess(np.std(error[1000:-1000]), 0.03)
                        self.assertLess(np.std(error), 0.05)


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
    """
    Test that apply() cleans all of the data and keeps the gaps

    Z = 2P + noise (std=100), so that cleaned Z should be the noise
    """
    N = 50000
    Z_GAPS = [(10000, 15000), (30000, 30001)]
    P_GAPS = [(14000, 18000), (40000, 41000)]

    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(0)
        cls.P = rng.normal(0, 1000, cls.N)
        cls.noise = rng.normal(0, 100, cls.N)
        cls.Z = 2*cls.P + cls.noise
        cls.H = rng.normal(0, 1000, cls.N)
        cls.cleaner = DataCleaner(cls._stream(), ['*H'])

    @classmethod
    def _stream(cls, z_gaps=(), p_gaps=()):
        return Stream([_trace(cls.Z, 'BHZ', z_gaps),
                       _trace(cls.P, 'BDH', p_gaps),
                       _trace(cls.H, 'BH1')])

    def _check_z(self, cleaned, mask, start=0):
        """Check the cleaned Z trace"""
        z = cleaned.select(channel='*Z')[0]
        self.assertEqual(z.stats.clean_sequence, ['XX.STA.00.BDH'])
        self.assertEqual(z.stats.starttime, START + start)
        np.testing.assert_array_equal(np.ma.getmaskarray(z.data), mask)
        for i in range(0, self.N - start, 5000):  # everywhere is cleaned
            error = (z.data - self.noise[start:])[i: i+5000]
            if np.ma.count(error) > 0:
                self.assertLess(np.ma.std(error), 50)

    def test_apply(self):
        z_mask = _is_masked(self.N, self.Z_GAPS)
        p_mask = _is_masked(self.N, self.P_GAPS)
        stream = self._stream(self.Z_GAPS, self.P_GAPS)
        original = stream.copy()
        cleaned = self.cleaner.apply(stream)
        self.assertEqual(len(cleaned), 3)
        # Z is masked where either channel has a gap, others only where they do
        self._check_z(cleaned, z_mask | p_mask)
        np.testing.assert_array_equal(
            cleaned.select(channel='*H')[0].data.mask, p_mask)
        np.testing.assert_array_equal(
            np.ma.getmaskarray(cleaned.select(channel='*1')[0].data), p_mask)
        for tr, orig in zip(stream, original):  # Input is not modified
            np.testing.assert_array_equal(np.ma.getmaskarray(tr.data),
                                          np.ma.getmaskarray(orig.data))
            np.testing.assert_array_equal(tr.data, orig.data)

        # Split traces give the same result
        for tr, tr_split in zip(cleaned, self.cleaner.apply(stream.split())):
            self.assertEqual(tr.id, tr_split.id)
            np.testing.assert_array_equal(np.ma.getmaskarray(tr.data),
                                          np.ma.getmaskarray(tr_split.data))
            np.testing.assert_allclose(np.ma.compressed(tr.data),
                                       np.ma.compressed(tr_split.data))

        # The result can be written, and used to calculate spectra
        cleaned.write(io.BytesIO(), format='MSEED')
        sd = SpectralDensity.from_stream(cleaned)
        self.assertLess(np.mean(np.abs(sd.coherence('*Z', '*H'))), 0.2)

    def test_apply_no_gaps(self):
        cleaned = self.cleaner.apply(self._stream())
        for tr in cleaned:
            self.assertNotIsInstance(tr.data, np.ma.MaskedArray)
        self._check_z(cleaned, np.zeros(self.N, bool))

    def test_apply_integers(self):
        stream = self._stream(self.Z_GAPS)
        for tr in stream:
            tr.data = tr.data.astype(np.int32)
        cleaned = self.cleaner.apply(stream)
        self.assertEqual({x.data.dtype for x in cleaned}, {np.dtype('int32')})
        self._check_z(cleaned, _is_masked(self.N, self.Z_GAPS))

    def test_apply_late_start(self):
        """Noise channel starts late, whichever way its name sorts"""
        for code in ('BAH', 'BZH'):
            with self.subTest(channel=code):
                stream = self._stream()
                stream[1].stats.channel = code
                cleaner = DataCleaner(stream, ['*H'])
                stream[1].trim(START + 50)
                cleaned = cleaner.apply(stream)
                self.assertEqual({x.stats.channel for x in cleaned},
                                 {'BHZ', code, 'BH1'})
                z = cleaned.select(channel='*Z')[0]
                self.assertEqual(z.stats.starttime, START + 50)
                self.assertLess(np.std(z.data - self.noise[50:]), 50)


def suite():
    return unittest.makeSuite(TestMethods, "test")


if __name__ == "__main__":
    unittest.main(defaultTest="suite")
