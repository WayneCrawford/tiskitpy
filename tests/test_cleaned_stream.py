#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Functions to test CleanedStream class
"""
import io
import unittest

import numpy as np
from obspy.core.stream import Stream, read

from tiskitpy import CleanedStream
from tiskitpy.util_classes import CleanSequence as CS
from make_test_stream import make_test_stream


class TestMethods(unittest.TestCase):
    """
    Test suite
    """

    def setUp(self):
        self.stream, _ = make_test_stream()
        self.stream = CS.tag(self.stream, '...BDH', cleaned_ids=('*BX1', '*BX2', '*BX3'))
        self.stream = CS.tag(self.stream, '...BX1', cleaned_ids=('*BX2', '*BX3'))
        self.stream = CS.tag(self.stream, '...BX2', cleaned_ids=('*BX3',))
        self.maxDiff = None

    def test_str(self):
        """Test __str__ function"""
        str_standard = (
            "4 Trace(s) in Stream:\n"
            "XX.STA.00.BDH | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples\n"
            "XX.STA.00.BX1 | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples\n"
            "XX.STA.00.BX2 | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples\n"
            "XX.STA.00.BX3 | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples"
        )
        str_cleaned = (
            "4 Trace(s) in Stream:\n"
            "XX.STA.00.BDH       | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples\n"
            "XX.STA.00-H.BX1     | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples\n"
            "XX.STA.00-H-1.BX2   | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples\n"
            "XX.STA.00-H-1-2.BX3 | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples"
        )
        self.assertEqual(self.stream.__str__(), str_standard)
        obj = CleanedStream(self.stream)
        assert isinstance(obj, CleanedStream)
        assert isinstance(obj, Stream)
        self.assertEqual(obj.__str__(), str_cleaned)
        # Test lossless back-and-forth
        obj = Stream(obj)
        assert not isinstance(obj, CleanedStream)
        assert isinstance(obj, Stream)
        self.assertEqual(obj.__str__(), str_standard)
        obj = CleanedStream(obj)
        assert isinstance(obj, CleanedStream)
        assert isinstance(obj, Stream)
        self.assertEqual(obj.__str__(), str_cleaned)

    def test_tag(self):
        """Test wrapping of tag() method"""
        obj = CleanedStream(self.stream)
        obj = obj.tag('ROT', cleaned_ids=('*BX3', ))
        self.assertEqual(
            obj.__str__(),
            "4 Trace(s) in Stream:\n"
            "XX.STA.00.BDH           | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples\n"
            "XX.STA.00-H.BX1         | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples\n"
            "XX.STA.00-H-1.BX2       | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples\n"
            "XX.STA.00-H-1-2-ROT.BX3 | 2020-01-01T00:00:00.000000Z - 2020-01-01T00:16:39.990000Z | 100.0 Hz, 100000 samples"
        )

    def test_mask_constant(self):
        """Constant data are masked, only on the channel where they are"""
        obj = CleanedStream(self.stream)
        obj[0].data[:200] = 0
        obj[0].data[5000:5100] = 12
        obj[0].data[7000:7099] = 12  # too short
        obj[1].data[99000:] = 0
        original = obj.copy()
        masked = obj.mask_constant()
        self.assertIsInstance(masked, CleanedStream)
        self.assertEqual([x.id for x in masked.seedid_tag()],
                         [x.id for x in obj.seedid_tag()])
        bad = [np.flatnonzero(np.ma.getmaskarray(x.data)) for x in masked]
        np.testing.assert_array_equal(bad[0], np.r_[0:200, 5000:5100])
        np.testing.assert_array_equal(bad[1], np.r_[99000:100000])
        for tr in masked[2:]:
            self.assertNotIsInstance(tr.data, np.ma.MaskedArray)
        self.assertEqual(obj, original)
        # A channel with only constant data is completely masked
        obj[2].data[:] = 1
        self.assertEqual(np.ma.count(obj.mask_constant()[2].data), 0)

    def test_write(self):
        """Masked data are written as gaps"""
        obj = CleanedStream(self.stream)
        mask = np.zeros(100000, bool)
        mask[:500] = True  # at start
        mask[20000:30000] = True
        data = obj[0].data
        obj[0].data = np.ma.masked_array(data, mask)
        buf = io.BytesIO()
        obj.write(buf, format='MSEED')
        # obj is unchanged
        self.assertEqual(np.ma.count_masked(obj[0].data), 10500)
        buf.seek(0)
        back = read(buf, format='MSEED')
        self.assertEqual(len(back), 5)
        back.merge()
        self.assertEqual(len(back), 4)
        tr = back.select(id=obj[0].id)[0]
        self.assertEqual(tr.stats.starttime, obj[0].stats.starttime + 5)
        np.testing.assert_array_equal(np.ma.getmaskarray(tr.data), mask[500:])
        np.testing.assert_array_equal(tr.data.compressed(), data[~mask])

    # def test_plot(self):
    #     """Just makes sure that nothing blows up"""
    #     obj = CleanedStream(self.stream)
    #     obj.plot()

def suite():
    return unittest.makeSuite(TestMethods, "test")


if __name__ == "__main__":
    unittest.main(defaultTest="suite")
