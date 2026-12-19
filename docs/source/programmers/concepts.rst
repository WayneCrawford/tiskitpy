*******************************
Concepts
*******************************

.. py:currentmodule:: tiskitpy

Clean sequences
=========================

Clean sequences are lists of the operations that have been performed on a
data stream.
They are mostly handled by the :py:class:`~tiskitpy.util_classes.CleanSequence` class

The ``tiskitpy_id`` is a textual representation of the clean sequence list, with each
element separated by "-" and most of the processing codes shortened to their
first or last unambiguous letters.
The ``tiskitpy_id`` can be stuffed into a Trace's "location" code for
plotting purposes, but it shouldn't be stored there permanently because it can
hinder operations that are based on seed ids, such as finding an instrument
response in an inventory or comparing two channels.
The :py:meth:`~tiskitpy.util_classes.CleanSequence.seedid_tag` and
:py:meth:`~tiskitpy.util_classes.CleanSequence.seedid_untag` methods
are part of a suite of :py:class:`~tiskitpy.util_classes.CleanSequence`
methods to generate and remove ``tiskitpy_id`` from strings, seed_ids, etc.

CleanSequence API
---------------------
.. autoclass:: tiskitpy.util_classes.CleanSequence
   :noindex:
