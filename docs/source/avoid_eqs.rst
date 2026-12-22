.. _avoid_eqs:

**************************************************************
Avoiding earthquakes and other noisy data
**************************************************************

.. py:currentmodule:: tiskitpy

All of the class constructors that use time series data can remove unwanted
time spans, including the noisy time after large earthquakes.

The constructors are :py:meth:`SpectralDensity.from_stream`, 
:py:meth:`DataCleaner` and :py:meth:`CleanRotator`.
They share the following input parameters:

- ``avoid_spans`` (:py:class:`TimeSpans`)
- ``remove_eqs`` (``str`` or ``bool``)

and provide the following properties:

- ``avoided_spans``: time spans NOT used in processing

Default behavior
=================

By default, :py:meth:`CleanRotator` has ``remove_eqs=True`` and the others
have ``remove_eqs=False``. If it is ``True``, they
will run :py:meth:`TimeSpans.from_eqs` to generate time spans to avoid based
on the USGS earthquake catalog (online or saved in a local file by a previous call).
The ``z_threshold`` parameter of
:py:meth:`SpectralDensity.from_stream` sets a :py:meth:`scipy.stats.zscore`
threshold for eliminating 
outliers in the calculated spectra: this may add to the time spans that are
"avoided".

Data gaps and constant (for example, zero-filled) data are always avoided, see
:ref:`data_gaps`.

The object property ``avoided_spans`` indicates all of the time spans avoided:
earthquake spans, spans added using ``avoid_spans``, data gaps, and any time
spans rejected because of constant data or the z_threshold
(:py:class:`SpectralDensity` and :py:class:`DataCleaner` only)


Adding/modifying time spans to avoid
====================================

If the user sets ``remove_eqs`` to a string, this must correspond to the name
of a local file in QuakeML format.

The user can specify ``avoid_spans`` for other time spans to avoid.

For :py:meth:`SpectralDensity.from_stream` and :py:meth:`DataCleaner`, the user
can also specify ``time_spans``, to ONLY use data within these time spans.  This
can be combined with ``avoid_spans`` and ``remove_eqs``.

The user can also specify another earthquake catalog to avoid (using the
default input paramters for :py:meth:`TimeSpans.from_eqs`) by setting
``remove_eqs=<filename>``, where ``<filename>`` is the name of a QuakeML file
in the current working directory.


If the user wants to calculate time spans to avoid based on earthquakes, but
using different parameters than the default values, they should run
:py:meth:`TimeSpans.from_eqs` themselves and enter the output to
the ``avoid_spans`` parameter.

If the user wants to calculate time spans to avoid themselves, they need
to convert these spans to :py:class:`TimeSpans` format and enter using
``avoid_spans``

Using the same time spans on different objects
=============================================================================

If you want to avoid exactly the same time spans for each class, you
should: 
1) Retrieve the ``avoided_spans`` parameter from one of them (preferably
:py:meth:`SpectralDensity.from_stream` since it uses the z-score to add time
spans to avoid)
2) Set ``avoid_spans=avoided_spans``, ``remove_eqs=False`` and
3) On ``DataCleaner`` or ``SpectralDensity``, set  ``z_threshold=None`` and use the
same ``window_s``, ``windowtype`` and ``overlap``

If windows overlap, the samples of a window rejected by ``z_threshold`` can also be in
a neighboring window that was kept. They are then not in ``avoided_spans``, and the rejected
window could be used again.  To use exactly the same windows on another ``DataCleaner`` or
``SpectralDensity``, set ``starttimes`` to the first object's ``starttimes`` instead of using
``avoid_spans``, or set ``overlap=0`` on both.
