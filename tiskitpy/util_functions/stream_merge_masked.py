"""
Merge a stream's segments into one, masked, trace per channel
"""
import numpy as np
from obspy.core.stream import Stream


def stream_merge_masked(stream):
    """
    Return a stream with one trace per channel, in which gaps are masked

    Masked and split (several traces per channel) data are two ways of
    representing the same gaps: this converts either to the masked form.
    Traces with the same seed_id but a different ``clean_sequence`` are
    different channels.  Channels stay in their original order and the input
    stream is not modified.

    Args:
        stream (:class:`obspy.core.stream.Stream`): input stream
    Returns:
        :class:`obspy.core.stream.Stream`: output stream, of the same class as
            the input. Traces without gaps have unmasked data
    """
    channels = {}
    for tr in stream:
        key = (tr.id, tuple(tr.stats.get('clean_sequence', [])))
        channels.setdefault(key, []).append(tr)

    out_stream = stream.__class__()
    for traces in channels.values():
        if len(traces) == 1:
            tr = traces[0].copy()
        else:
            merged = Stream([x.copy() for x in traces]).split()
            if len(merged) == 0:  # every sample was masked
                tr = traces[0].copy()
            else:
                merged.merge(fill_value=None)
                tr = merged[0]
        if isinstance(tr.data, np.ma.MaskedArray):
            if np.ma.count_masked(tr.data) == 0:
                tr.data = tr.data.data
        out_stream.append(tr)
    return out_stream
