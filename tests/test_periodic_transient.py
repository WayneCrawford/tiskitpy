#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Functions to test the FIRConverter class
"""
import unittest
import inspect
from pathlib import Path
from unittest import mock

from obspy.core.stream import Trace
from obspy import UTCDateTime
import numpy as np

from tiskitpy import PeriodicTransient, TimeSpans
from tiskitpy.periodic_transient import Transients


class TestPTMethods(unittest.TestCase):
    """
    Test suite for PeriodicTransient operations.
    """
    def setUp(self):
        self.path = Path(inspect.getfile(
            inspect.currentframe())).resolve().parent
        # self.testing_path = self.path / "data" / "fir_conv"

    def test_calc_slice_starttime(self, plot=False):
        """
        Test running FIRConverter.
        """
        pt = PeriodicTransient('test', 3600, 1., (-1000, 1000), '2026-10-02')

        trace = Trace(np.ones(40), {'starttime': UTCDateTime('2026-10-02')})        
        self.assertEqual(pt._transient_offset(trace), 0.)
        self.assertEqual(pt._calc_slice_starttime(trace),
                         trace.stats.starttime)

        trace = Trace(np.ones(40),
                      {'starttime': UTCDateTime('2026-10-01T23:30:00')})
        self.assertEqual(pt._transient_offset(trace), 1800)
        self.assertEqual(pt._calc_slice_starttime(trace),
                         UTCDateTime('2026-10-01T23:40:00'))

    def _glitchy_trace(self):
        """Return noise, and a trace with noise plus a glitch every 600 s"""
        start = UTCDateTime('2026-10-02')
        npts = 36000
        noise = np.random.default_rng(0).normal(0, 1, npts)
        t = np.arange(npts) % 600 - 100.
        glitch = np.where(t > 0, 5 * t * np.exp(-t / 30), 0)
        return noise, Trace(noise + glitch, {'starttime': start,
                                             'channel': 'LHZ'})

    def _transient(self, name='test'):
        # The default high-pass filter would remove part of the glitch model
        return PeriodicTransient(name, 600, 1., (-100, 100),
                                 UTCDateTime('2026-10-02') + 95,
                                 freq_HP=False)

    def test_remove_transients(self):
        """Transients are removed, and must be calculated first"""
        noise, trace = self._glitchy_trace()
        no_eqs = TimeSpans([])
        transients = Transients([self._transient('one')])
        transients.calc_transients(trace, no_eqs, prep_filter=False)
        cleaned = transients.remove_transients(trace, match=False)
        inner = slice(1200, -1200)
        self.assertLess(np.std((cleaned.data - noise)[inner]),
                        0.1 * np.std((trace.data - noise)[inner]))
        # At least one transient was not calculated
        for uncalculated in ([self._transient('two')],
                             transients.transients + [self._transient('two')]):
            with self.assertRaisesRegex(RuntimeError, "'two'.*calc_transients"):
                Transients(uncalculated).remove_transients(trace)

    def test_remove_transient_other_trace(self):
        """Trace must have the same timing as the one in calc_transient()"""
        _, trace = self._glitchy_trace()
        pt = self._transient()
        pt.calc_transient(trace, TimeSpans([]))
        start = trace.stats.starttime
        late, short, resampled = trace.copy(), trace.copy(), trace.copy()
        late.stats.starttime += 100
        short.trim(endtime=start + 20000)
        resampled.stats.sampling_rate = 2.
        for tr, name in ((late, 'starttime'), (short, 'npts'),
                         (resampled, 'sampling_rate')):
            with self.subTest(differs=name):
                with self.assertRaisesRegex(ValueError, name + r' \('):
                    pt.remove_transient(tr, match=False)
        # Another channel, or a start time within half a sample, is ok
        same = trace.copy()
        same.stats.channel = 'LH1'
        same.stats.starttime += 0.4
        cleaned = pt.remove_transient(same, match=False)
        self.assertLess(np.std(cleaned.data), 0.5 * np.std(trace.data))
        # Ok after calculating the transient for the new trace
        pt.calc_transient(late, TimeSpans([]))
        pt.remove_transient(late, match=False)

    def test_calc_transient_match(self):
        """The match parameter is deprecated"""
        _, trace = self._glitchy_trace()
        logger = 'tiskitpy.periodic_transient.periodic_transient.logger'
        for kwargs, n_warnings in (({}, 0), ({'match': True}, 1),
                                   ({'match': False}, 1)):
            with self.subTest(kwargs=kwargs), mock.patch(logger) as log:
                self._transient().calc_transient(trace, TimeSpans([]),
                                                 **kwargs)
                self.assertEqual(log.warning.call_count, n_warnings)


def suite():
    return unittest.makeSuite(TestPTMethods, 'test')


if __name__ == '__main__':
    unittest.main(defaultTest='suite')
