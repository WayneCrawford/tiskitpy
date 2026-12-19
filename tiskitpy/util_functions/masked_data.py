"""
Helpers to process gappy data with functions that do not accept masked data:
interpolate the gaps, process, then mask them again
"""
import numpy as np


def interpolate_masked(data):
    """
    Return unmasked data, with gaps linearly interpolated

    Gaps at the start or end are filled with the nearest value.  If every
    sample is masked, returns zeros.

    Args:
        data (:class:`numpy.ndarray`): 1-D data
    Returns:
        (:class:`numpy.ndarray`): The same object if data is not masked,
            otherwise a float64 array
    """
    if not isinstance(data, np.ma.MaskedArray):
        return data
    mask = np.ma.getmaskarray(data)
    out = np.ma.getdata(data).astype(np.float64)
    if np.all(mask):
        out[:] = 0
    else:
        out[mask] = np.interp(np.flatnonzero(mask), np.flatnonzero(~mask),
                              out[~mask])
    return out


class GapMask:
    """The masked samples of a trace, with the times that they correspond to"""
    def __init__(self, trace):
        """
        Args:
            trace (:class:`obspy.core.trace.Trace`): trace, masked or not
        """
        self.mask = np.ma.getmaskarray(trace.data).copy()
        self.starttime = trace.stats.starttime
        self.sampling_rate = trace.stats.sampling_rate

    def add(self, other):
        """
        Also mask the samples that are masked in, or not covered by, another

        Args:
            other (:class:`GapMask`): has the same sampling rate
        """
        self.mask = self.mask | other._on_grid(self.starttime, len(self.mask))

    def _on_grid(self, starttime, npts):
        """Return mask on another time range. True outside of own range"""
        out = np.ones(npts, dtype=bool)
        offset = round((starttime - self.starttime) * self.sampling_rate)
        i, j = max(0, -offset), min(npts, len(self.mask) - offset)
        if j > i:
            out[i:j] = self.mask[i+offset: j+offset]
        return out

    def apply(self, trace):
        """
        Mask a trace, in place.  Data stay unmasked if there is nothing to mask

        Args:
            trace (:class:`obspy.core.trace.Trace`): unmasked trace. May start
                and end at different times than the original trace
        """
        mask = self._on_grid(trace.stats.starttime, len(trace.data))
        if np.any(mask):
            trace.data = np.ma.masked_array(trace.data, mask)
