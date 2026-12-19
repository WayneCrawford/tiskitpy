.. _TimeSpans:

TimeSpans
=======================

A class to cut out "undesired" data.


Constructor
----------------------

- :class:`TimeSpans <tiskitpy.TimeSpans>`: create a TimeSpans object using
  lists of [start_time, end_time]s.
- :meth:`TimeSpans.from_eqs <tiskitpy.TimeSpans.from_eqs>`: create an object
  of TimeSpans to avoid, based on an earthquake catalog.
- :meth:`TimeSpans.from_gaps <tiskitpy.TimeSpans.from_gaps>`: create an object
  covering the data gaps in a stream
- :meth:`TimeSpans.from_constant <tiskitpy.TimeSpans.from_constant>`: create an
  object covering constant data (usually filled gaps) in a stream

Properties
----------------------

- ``start_times``: returns list of span start_times
- ``end_times``: returns list of span end_times
- ``spans``: returns list of spans

Methods
----------------------

Modify a Trace or Stream
^^^^^^^^^^^^^^^^^^^^^^^^^

- :meth:`cutout <tiskitpy.TimeSpans.cutout>`: cut out data in the time spans, leaving
  :ref:`gaps <data_gaps>` (masked samples)
- :meth:`interp <tiskitpy.TimeSpans.interp>`: linearly interpolate values within the time
  spans from their value at the span start to their value at the span end
- :meth:`zero <tiskitpy.TimeSpans.zero>`: set values within the time spans to zero
- :meth:`split <tiskitpy.TimeSpans.split>`: only keep data within the time spans

Other
^^^^^^^^^^^^^^^^^^^^^^^^^

- :meth:`combine <tiskitpy.TimeSpans.combine>`: combines two :class:`TimeSpans <tiskitpy.TimeSpans>` objects
- :meth:`invert <tiskitpy.TimeSpans.invert>`: return inverted time spans
- :meth:`has_zeros <tiskitpy.TimeSpans.has_zeros>`: Returns a bool indicating if the given time
  range intersects any of the TimeSpans.
- :meth:`plot <tiskitpy.TimeSpans.plot>`: Make a stream or trace plot with highlighted time spans.

Example
----------------------

:ref:`tiskitpy.TimeSpans_example`
