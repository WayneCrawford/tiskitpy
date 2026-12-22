.. _data_gaps:

**************************************************************
Data gaps
**************************************************************

.. py:currentmodule:: tiskitpy

Missing data are never used to calculate spectra, clean data or calculate
rotation angles.  There is nothing to do beforehand: the
input stream's gaps can be either

- **masked**: one trace per channel, in which the missing samples are masked (what
  you get from ``stream.merge()``), or
- **split**: several traces per channel, with breaks between them (what
  you get from ``read()`` or ``stream.split()``)

Both give the same result.

What each class does
====================================

- :py:meth:`SpectralDensity.from_stream` skips every time at which
  *any* channel has a gap, because all channels must use the same data windows.
  This can be combined with ``avoid_spans``, ``time_spans`` and ``remove_eqs``
  (see :ref:`avoid_eqs`): samples in ``avoid_spans``, including those exactly at a
  span's start or end time, are treated like gaps.  Windows start at the first
  sample of each uninterrupted section, overlap (see :ref:`window_overlap`), and sections shorter than a window are
  not used.  If you provide ``starttimes``,
  windows that include a gap are dropped and a warning is given.
- :py:class:`CleanRotator` ignores the gaps when calculating the
  angles.
- :py:meth:`DataCleaner.apply` and :py:meth:`CleanRotator.apply` return masked
  traces.  A channel is masked wherever it, *or any channel used to
  correct it*, has a gap.

The ``apply()`` methods interpolate the gaps during their calculations.
Cleaned data are therefore less accurate near the edges of a gap,
over about the duration of the response functions' impulse responses (at most the
length of the windows used to calculate them).
If this is important, use :py:meth:`TimeSpans.cutout` to widen the gap.

Zero-filled gaps
====================================

Gaps are sometimes filled with zeros, or with another constant value.  Used as data, these
can strongly change the spectra and coherences, even if they only affect a few
windows.

:py:meth:`SpectralDensity.from_stream` therefore also skips times
when any channel has the same value for at least 100 samples in a row. Use the
``avoid_constant`` parameter to change this number, or set it to ``None`` to use these
data. You may need to do this for quiet or low-frequency
integer data, which can stay at the same value for a long time.

**Constant values can only be found in unprocessed data**: once they have been filtered
or cleaned, they are no longer constant.  If your data have filled gaps, turn them
back into real gaps BEFORE doing anything else:

.. code-block:: python

    from obspy import read
    from tiskitpy import CleanedStream, TimeSpans

    stream = read('mydata.mseed')

    # Mask each channel where that channel is constant
    stream = CleanedStream(stream).mask_constant(min_samples=100)

    # OR mask every channel wherever any channel is constant
    stream = TimeSpans.from_constant(stream, min_samples=100).cutout(stream)

Making, finding and writing gaps
====================================

- :py:meth:`TimeSpans.cutout` masks the data in the given time spans. To replace them
  with values instead, use :py:meth:`TimeSpans.zero` or :py:meth:`TimeSpans.interp`
- :py:meth:`TimeSpans.from_gaps` returns the time spans of a stream's gaps
- :py:meth:`CleanedStream.write` writes masked data to a file, which obspy's
  ``Stream.write()`` refuses to do

.. code-block:: python

    ts = TimeSpans([['2016-12-11T16:50', '2016-12-11T17:10']])
    cut = ts.cutout(stream)                     # a CleanedStream
    cut.write('mydata_cut.mseed', format='MSEED')
    cut = read('mydata_cut.mseed')              # split traces, ready to use

Gaps at the very start or end of a channel are not in the file: that
channel just starts later or ends earlier.

Many obspy methods, such as ``filter()``, refuse masked data.  Use
``stream.split()`` first, or :ref:`stream_unmask <tiskitpy.stream_unmask>` to
interpolate the gaps.
