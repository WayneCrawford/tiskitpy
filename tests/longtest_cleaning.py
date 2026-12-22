#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Compare cleaned vertical channel spectra of real data to reference values

The reference values were calculated by tiskitpy: they detect changes, but do
not prove that the values are right.  If a change is intended, update them using
``python longtest_cleaning.py --update``, then update MIN_PSDS
"""
import pickle
import sys
import unittest
from pathlib import Path

from obspy.core.stream import read
from obspy.core.inventory import read_inventory
import numpy as np

from tiskitpy import SpectralDensity, DataCleaner, CleanRotator

DATA_PATH = Path(__file__).resolve().parent / "data" / "cleaning"
REF_FILE = DATA_PATH / 'psds.p'
# Minimum of each PSD, in dB ref 1 (m/s^2)^2/Hz
MIN_PSDS = {'original': -170.5,
            'rotated': -171.0,
            'stream_corr': -175.7,
            'rot + stream_corr': -176.4,
            'psd_corr': -175.3,
            'rot + psd_corr': -175.5}


def calc_psds():
    """
    Calculate vertical channel PSDs, with and without rotation and cleaning

    Returns:
        (tuple):
            freqs (:class:`numpy.ndarray`): frequencies
            psds (dict): PSD in dB for each case in MIN_PSDS.  "stream_corr" is
                cleaned in the time domain, "psd_corr" is cleaned
                while calculating the spectra
    """
    sp_kwargs = {'window_s': 2048, 'windowtype': 'prol1pi'}
    dc_kwargs = {'max_freq': 0.1, 'show_progress': False, **sp_kwargs}
    dc_tforder = ('*1', '*2', '*H')
    rotate_band = (0.003, 0.02)  # freq band in which to calculate rotate angle
    stream = read(str(DATA_PATH / 'XS.S11D.LH.2016.12.11.mseed'), 'MSEED')
    inv = read_inventory(str(DATA_PATH / 'stations_PILAB_S_decimated.xml'),
                         'STATIONXML')
    rotator = CleanRotator(
        stream, filt_band=rotate_band, verbose=False, uselogvar=False,
        remove_eqs=str(DATA_PATH / "test_eqcat.qml"))
    stream_rot = rotator.apply(stream)
    dc = DataCleaner(stream, dc_tforder, **dc_kwargs)
    dc_rot = DataCleaner(stream_rot, dc_tforder, **dc_kwargs)

    psds = {}
    for label, st, cleaner in (
            ('original', stream, None),
            ('rotated', stream_rot, None),
            ('stream_corr', dc.apply(stream, in_time_domain=True), None),
            ('rot + stream_corr',
             dc_rot.apply(stream_rot, in_time_domain=True), None),
            ('psd_corr', stream, dc),
            ('rot + psd_corr', stream_rot, dc_rot)):
        if cleaner is None:
            st = st.select(component='Z')
        sd = SpectralDensity.from_stream(st, inv=inv, window_s=2048,
                                         data_cleaner=cleaner)
        psds[label] = 10 * np.log10(np.abs(sd.autospect('*Z')))
    return sd.freqs, psds


def update_references():
    """Replace the reference values, and the figure showing them"""
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    freqs, psds = calc_psds()
    with open(REF_FILE, 'wb') as f:
        pickle.dump({'freqs': freqs, 'psds': psds}, f)
    fig, ax = plt.subplots()
    for label, psd in psds.items():
        print(f'{label:18s} minimum = {np.min(psd):.2f} dB')
        ax.semilogx(freqs, psd, label=label)
    ax.set_xlabel('Frequency (Hz)')
    ax.set_ylabel('PSD (dB ref 1 (m/s^2)^2/Hz)')
    ax.legend()
    fig.savefig(DATA_PATH / 'longtest_cleaning.png')


class TestMethods(unittest.TestCase):
    """
    Test suite
    """

    def test_clean_stream_values(self):
        """Clean real data, compare to reference values"""
        with open(REF_FILE, 'rb') as f:
            ref = pickle.load(f)
        freqs, psds = calc_psds()
        self.assertEqual(list(psds), list(MIN_PSDS))
        self.assertEqual(list(psds), list(ref['psds']))
        np.testing.assert_allclose(freqs, ref['freqs'])
        for label, psd in psds.items():
            with self.subTest(case=label):
                self.assertAlmostEqual(np.min(psd), MIN_PSDS[label], delta=0.1)
                np.testing.assert_allclose(psd, ref['psds'][label],
                                           rtol=0, atol=0.01)


def suite():
    return unittest.defaultTestLoader.loadTestsFromTestCase(TestMethods)


if __name__ == "__main__":
    if '--update' in sys.argv:
        update_references()
    else:
        unittest.main(defaultTest="suite")
