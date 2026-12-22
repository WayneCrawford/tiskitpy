.. _SpectralDensity:

SpectralDensity
=======================

Calculates auto- and cross-spectral densities for a data stream.
Also outputs coherences as well.  Plots any of the above.   

Constructor
---------------------

- :meth:`SpectralDensity.from_stream <tiskitpy.SpectralDensity.from_stream>`:
    Make a :ref:`tiskitpy.SpectralDensity` object from a an obspy data
    :class:`Stream <obspy.core.stream.Stream>`.  :ref:`Data gaps <data_gaps>`
    are avoided

Properties
---------------------

- ``ids``: a list of the channel ids
- ``seed_ids``: a list of the channel seed_ids
- ``freqs``: the frequencies of the spectral density functions
- ``n_windows``: the number of data windows used to calculate the spectra
- ``n_independent_windows``: the equivalent number of independent windows, see
  :ref:`window_overlap`
- ``overlap``: fraction of each window that overlaps the next one
- ``window_type``: The type of tapering window used when calculating the
  spectral densities
- ``window_seconds``: Length of each window, in seconds
- ``starttimes``: get a list containing the starttimes for each data window
- ``used_times``: time spans used to calculate spectra
- ``avoided_spans``: Time spans avoided during PSD calculation
- ``clean_sequences``: list of clean_sequence lists, for each channel

.. _window_length:

Window length
-----------------------

By default, ``window_s`` is increased until each window has a power of two samples: at 100
samples per second, ``window_s=50`` gives 81.92-second windows.  If the data are too short for this, the window
is the longest power of two that fits.  ``window_seconds`` is the length used.

Set ``power_of_two=False`` in :meth:`SpectralDensity.from_stream <tiskitpy.SpectralDensity.from_stream>`
or :class:`DataCleaner <tiskitpy.DataCleaner>` to use the even number of samples closest to ``window_s``
instead.  This lets you choose the frequencies, which are multiples of ``1/window_seconds``.  The
calculation is as fast as for a power of two if the number of samples only has small prime
factors (such as 5000 = 2\ :sup:`3` x 5\ :sup:`4`), but slower if it has a large one.

.. _window_overlap:

Window overlap
-----------------------

Tapers reduce the weight of the data near the edges of each window. Overlapping the windows
recovers this information, which reduces the scatter of the spectra.  By default, the
overlap depends on the window type:

========================================== =========
Window type                                 Overlap
========================================== =========
``prol1pi``, ``dpss1``, ``kaiser1pi``       35%
``hanning``, ``hamming``, ``bartlett``      50%
``dpss2``, ``kaiser2pi``                    50%
``blackman``                                60%
``prol4pi``, ``dpss4``, ``kaiser4pi``       65%
========================================== =========

These provide at least 90% of the information available using any overlap. Use the
``overlap`` parameter of :meth:`SpectralDensity.from_stream <tiskitpy.SpectralDensity.from_stream>`
to change the value, from 0 (no overlap) to 0.95.

Overlapping windows share data, so they are not independent: ``n_independent_windows`` is the
number of independent windows that would give the same uncertainty.  It is used for coherence
significance levels and response function uncertainties.

Spectral density levels
-----------------------

Spectral densities are one-sided: the area under a channel's
auto-spectral density, from 0 to the Nyquist frequency, is the variance of its data.
They are in units\ :sup:`2`/Hz, and plotted as 10*log10(PSD).

**Before version 2.7.0, all auto- and cross-spectral densities were twice too
high (3.01 dB)**.  To compare older values with new ones, divide them
by 2 or subtract 3.01 dB.  Coherences, frequency response functions and compliances
were not affected.


Methods
---------------------

Get Methods
^^^^^^^^^^^^^^^^^^

- :meth:`autospect <tiskitpy.SpectralDensity.autospect>`: Auto-spectral density function for a channel
- :meth:`coherence <tiskitpy.SpectralDensity.coherence>`: Coherence between two channels
- :meth:`crossspect <tiskitpy.SpectralDensity.crossspect>`: Cross-spectral density function between two channels
- :meth:`channel_id <tiskitpy.SpectralDensity.channel_id>`: Channel id, expanding
  wildcards and verifying that the result is unique
- :meth:`seed_id <tiskitpy.SpectralDensity.seed_id>`: The specified channel's seed_id, expanding
  wildcards and verifying that the result is unique
- :meth:`channel_instrument_response <tiskitpy.SpectralDensity.channel_instrument_response>`: Channel's instrument response
- :meth:`channel_units <tiskitpy.SpectralDensity.channel_units>`: A channel's input (physical) units
- :meth:`units <tiskitpy.SpectralDensity.units>`: Units of a cross- or auto-spectra
- :meth:`coh_signif <tiskitpy.SpectralDensity.coh_signif>`: The coherence significance level
- :meth:`clean_sequence <tiskitpy.SpectralDensity.clean_sequence>`: The clean sequence applied to a channel

Plot Methods
^^^^^^^^^^^^^^^^^^

- :meth:`plot_autospectra <tiskitpy.SpectralDensity.plot_autospectra>`: plot autospectra
- :meth:`plot <tiskitpy.SpectralDensity.plot>`: shortcut for :meth:`plot_autospectra <tiskitpy.SpectralDensity.plot_autospectra>`
- :meth:`plot_cross_spectra <tiskitpy.SpectralDensity.plot_cross_spectra>`: plot cross- (and auto-) spectra
- :meth:`plot_coherences <tiskitpy.SpectralDensity.plot_coherences>`: plot coherences
- :meth:`plot_one_autospectra <tiskitpy.SpectralDensity.plot_one_autospectra>`: plot autospectra for one channel
- :meth:`plot_one_spectra <tiskitpy.SpectralDensity.plot_one_spectra>`: plot cross-spectra
  for the given channels
- :meth:`plot_one_coherence <tiskitpy.SpectralDensity.plot_one_coherence>`: plot coherence
  for the given channels
- :meth:`plots <tiskitpy.SpectralDensity.plots>`: overlay plot different SpectralDensity objects
- :meth:`plots_coherences <tiskitpy.SpectralDensity.plots_coherences>`: overlay plot coherences of different SpectralDensity objects

Set Methods
^^^^^^^^^^^^^^^^^^

You probably won't ever use these (should I put a `_` before?)

- :meth:`put_crossspect <tiskitpy.SpectralDensity.put_crossspect>`: put a cross-spectral
  density in the given slot
- :meth:`put_autospect <tiskitpy.SpectralDensity.put_autospect>`: same as
  :meth:`put_crossspect <tiskitpy.SpectralDensity.put_crossspect>`
- :meth:`put_channel_instrument_response <tiskitpy.SpectralDensity.put_channel_instrument_response>`: put a channel
  response in the given slot
- :meth:`put_clean_sequence <tiskitpy.SpectralDensity.put_clean_sequence>`: put a channel's
  clean_sequence into the object
- :meth:`replace_channel_id <tiskitpy.SpectralDensity.replace_channel_id>`: change a channel id

Example
---------------------

:ref:`tiskitpy.SpectralDensity_example`
