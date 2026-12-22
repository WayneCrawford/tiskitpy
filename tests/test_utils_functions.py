#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Functions to test spectral functions
"""
import unittest
from unittest.mock import patch
from pathlib import Path
import inspect

from obspy.core.stream import Stream
import numpy as np
from matplotlib import pyplot as plt

from tiskitpy import SpectralDensity, plot_compliance_stack
from tiskitpy.util_functions import (get_full_id, match_one_str,
                            coherence_significance_level)
from make_test_stream import make_test_stream


class TestMethods(unittest.TestCase):
    """
    Test suite
    """

    def setUp(self):
        self.stream, _ = make_test_stream()

    def test_match_one_str(self):
        """Test add_trace()"""
        str_list = ['ABC', 'AFIT', 'DEF', 'GHI']
        self.assertEqual(match_one_str('ABC', str_list, 'str', 'list'), 'ABC')
        self.assertEqual(match_one_str('AB*', str_list, 'str', 'list'), 'ABC')
        self.assertEqual(match_one_str('AF*', str_list, 'str', 'list'), 'AFIT')
        self.assertEqual(match_one_str('*F', str_list, 'str', 'list'), 'DEF')
        self.assertEqual(match_one_str('??F', str_list, 'str', 'list'), 'DEF')
        with self.assertRaises(ValueError):
            match_one_str('A*', str_list, 'str', 'list')
        with self.assertRaises(ValueError):
            match_one_str('?F', str_list, 'str', 'list')
        with self.assertRaises(ValueError):
            match_one_str('B*', str_list, 'str', 'list')
        
    def test_get_full_id(self):
        """Test add_trace()"""
        self.assertEqual(get_full_id('*BX1', self.stream), 'XX.STA.00.BX1')
        self.assertEqual(get_full_id('*1', self.stream), 'XX.STA.00.BX1')
        self.assertEqual(get_full_id('*3', self.stream), 'XX.STA.00.BX3')
        self.assertEqual(get_full_id('*H', self.stream), 'XX.STA.00.BDH')
        with self.assertRaises(ValueError):
            get_full_id('*Z', self.stream)
        with self.assertRaises(ValueError):
            get_full_id('?1', self.stream)
        
    def test_coherence_significance_level(self):
        """Test coherence_significance_level()"""
        self.assertEqual(coherence_significance_level(1), 1)
        # 2 windows: the coherence of incoherent data is uniform from 0 to 1
        self.assertAlmostEqual(coherence_significance_level(2), 0.95)
        self.assertAlmostEqual(coherence_significance_level(2, 0.3), 0.3)
        self.assertAlmostEqual(coherence_significance_level(10), 0.2831288)
        self.assertAlmostEqual(coherence_significance_level(100), 0.0298067)
        with self.assertRaises(ValueError):
            coherence_significance_level(-1)
        
    def test_plot_compliance_stack_level(self):
        """Z and P PSDs are both plotted as 10*log10(PSD)"""
        f = np.arange(1, 101) / 1000.
        z, p = 'XX.STA.00.BHZ', 'XX.STA.00.BDH'
        sd = SpectralDensity(f, [z, p], ['m/s^2', 'Pa'], 100, 'prol1pi',
                             1000., [[], []])
        for inp, outp, value in ((z, z, 1e-12), (p, p, 100.),
                                 (z, p, 5e-6), (p, z, 5e-6)):
            sd.put_crossspect(inp, outp, np.full(f.shape, value + 0j))
        plt.close('all')
        with patch.object(plt, 'show'):
            plot_compliance_stack(sd, z, p, 2000.)
        axs = plt.gcf().axes
        np.testing.assert_allclose(axs[0].lines[0].get_ydata(), -120.)
        np.testing.assert_allclose(axs[1].lines[0].get_ydata(), 20.)
        plt.close('all')


def suite():
    return unittest.makeSuite(TestMethods, "test")


if __name__ == "__main__":
    unittest.main(defaultTest="suite")
