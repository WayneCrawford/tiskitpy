#!env python3
"""
Clean tilt noise from OBS vertical channel using non-deforming rotation

Is there any reason why rotate_clean isn't just rotate_calc + rotate_apply?
"""
import numpy as np
from obspy.core.stream import Stream
from obspy import UTCDateTime

from .time_spans import TimeSpans
from .cleaned_stream import CleanedStream
from .util_classes import SeisRotate, CleanSequence as CS
from .util_functions import (get_stream_dtype, set_stream_dtype,
                             stream_merge_masked)
from .util_functions.masked_data import GapMask, interpolate_masked
from .logger import init_logger

logger = init_logger()
TRANS_CODE = 'ROT'

class CleanRotator:
    """
    Clean tilt noise from OBS vertical channel using non-deforming rotation

    Because earthquakes can swamp the noise-based variance, downloads a list
    of earthquakes from the time period and only uses windows outside of the
    earthquakes’ influence (using .TimeSpans.from_eqs).
    Saves the earthquake file locally to speed up future runs

    Attributes:
        angle (float): angle by which Z (or Z-X-Y) was rotated
        azimuth (float): azimuth by which Z (or Z-X-Y) was rotated
        variance_reduction (float): amount by which variance was reduced during
            calculation (0 to 1)
        avoided_spans (:class:`TimeSpans`): avoided time spans
        H_over_Z (float): Horizontal channel gain over Z gain.
        trans_code (str): code to enter into stats to indicate that data have
            been rotated
    """

    def __init__(self, stream, avoid_spans=None, plot=False, quickTest=False,
                 remove_eqs=True, uselogvar=False, verbose=True,
                 filt_band=(0.001, 0.01), save_eq_file=True, H_over_Z=1.,
                 N_E_comps=('1', '2')):
        """
        Calculate rotation angles needed to minimize noise on vertical channel

        Args:
            stream (Stream): input data, must have a \\*Z, \\*[1|N] and \\*[2|E]
                channel.  Data gaps (masked samples or breaks between traces
                of the same channel) in any of these are avoided
            avoid_spans (:class:`TimeSpans`): timespans to avoid
            plot (bool): Plot comparision of original and rotated vertical
            quickTest (bool): Only run one day's data and do not save results
            remove_eqs (bool, str): Avoid time spans associated with
                earthquakes, using default parameters of
                :class:`TimeSpans.remove_eqs`
                    - If str: filename of QuakeML file containing earthquakes.
                    - If True, download earthquakes from USGS website or
                      appropriately-named local file.
                    - If False, do not remove earthquakes.
            uselogvar(bool): use logarithm of variance as metric
            filt_band (tuple): lower, upper frequency limits of band to filter data
                    before calculating rotation
            save_eq_file (bool): Passed onto :py:meth:`TimeSpans.from_eqs`
            H_over_Z (float): horizontal gain divided by vertical gain.
                Both horizontals must have the same gain. Rotation is
                performed at the horizontal gain and the corrected vertical
                is returned and plotted at its original gain.
            N_E_comps (tuple): the horizontal subsource codes whose relative
                geometry correponds to ("N", "E")
        """
        stream = stream_merge_masked(stream)
        self.avoided_spans = self._make_eq_spans(
            remove_eqs, stream[0].stats, verbose, save_eq_file
        )
        if avoid_spans is not None:
            self.avoided_spans += avoid_spans
        seis_traces = SeisRotate._get_seis_traces(stream, N_E_comps)
        self.avoided_spans += TimeSpans.from_gaps(Stream(list(seis_traces)))
        # Gaps must be interpolated to be able to filter
        for tr in stream:
            tr.data = interpolate_masked(tr.data)
        filtstream = self._filtstream(stream, filt_band)
        srData = SeisRotate(filtstream, H_over_Z=H_over_Z, N_E_comps=N_E_comps)
        (ang, azi, var_red) = srData.calc_zrotate_opt(
            ignore_spans=self.avoided_spans, uselogvar=uselogvar
        )
        self.angle = ang
        self.azimuth = azi
        self.variance_reduction = var_red
        self.H_over_Z = H_over_Z
        if verbose:
            logger.info(self.__str__())
        if plot:
            self._plot_filtered_stream(stream, filt_band)
        if avoid_spans is None:
            self.trans_code = TRANS_CODE
        else:
            self.trans_code = TRANS_CODE + 'AV'

    def __str__(self):
        return "CleanRotator: angle, azimuth, var_red = {:5.2f}, {:6.1f}, {:3.2f}".format(
            self.angle, self.azimuth, self.variance_reduction)

    def _filtstream(self, stream, filt_band):
        """Filter data to tilt noise band for best Angle calc"""
        filtstream = stream.copy()
        filtstream.detrend("demean")
        filtstream.detrend("linear")
        filtstream.filter(
            "lowpass", freq=filt_band[1], corners=4, zerophase=True
        )
        filtstream.filter(
            "highpass", freq=filt_band[0], corners=4, zerophase=True
        )
        return filtstream

    def _make_eq_spans(self, remove_eqs, stats, verbose, save_eq_file):
        if isinstance(remove_eqs, str):
            return TimeSpans.from_eqs(
                (stats.starttime, stats.endtime),
                eq_file=remove_eqs, save_eq_file=save_eq_file)
        elif remove_eqs is True:
            return TimeSpans.from_eqs(
                (stats.starttime, stats.endtime), save_eq_file=save_eq_file)
        return TimeSpans([])

    def _plot_filtered_stream(self, stream, filt_band):
        viewstream = stream.copy()
        viewstream.filter(
            "lowpass", freq=filt_band[1], corners=4, zerophase=True
        )
        viewstream.filter(
            "highpass", freq=filt_band[0], corners=4, zerophase=True
        )
        viewData = SeisRotate(viewstream, H_over_Z=self.H_over_Z)
        viewData.zrotate(self.angle, self.azimuth)
        view_rot = viewData.stream()
        # PLOT RESULTS (Z channels)
        trace_view_Z = viewstream.select(component="Z")[0]
        trace_view_rot_Z = view_rot.select(component="Z")[0]
        # Match apply(): compare both verticals in the input Z units.
        trace_view_rot_Z.data = np.divide(trace_view_rot_Z.data, self.H_over_Z)
        compare_stream = Stream([trace_view_Z, trace_view_rot_Z])
        compare_stream.plot(equal_scale=True, method="full")

    def apply(self, stream, horiz_too=False, rot_limit=20., set_dtype=True):
        """
        Rotates vertical channel to minimize noise

        Gaps (masked samples, or breaks between traces of the same channel)
        are masked in the output.  The vertical channel is masked wherever
        any of the 3 seismometer channels has a gap, as are the horizontals if
        ``horiz_too`` is True.

        Arguments:
            stream (Stream): data, must have \\*Z, \\*[1|N] and \\*[2|E]
                channels
            horiz_too: (bool) rotate horizontals also (use if you believe
                channels are truly orthogonal, probably a bad idea anyway
                as long as we use a 2-value rotation)
            rot_limit (float): Raise ValueError if self.angle is greater
                than this value
           set_dtype (bool or :class:`numpy.dtype`): Set the output dtype to be
              True: the same as the input dtype
              :class:`numpy.dtype`: the given dtype
              False: Don't change the dtype
        Returns:
            strm_rot (:class:`CleanedStream`): rotated stream, one trace per
                channel.  Use its ``write()`` method if there are gaps
        """
        # One trace per channel. Also protects the input stream
        stream = stream_merge_masked(stream)

        if set_dtype is True:
            dtype = get_stream_dtype (stream)
        elif isinstance(set_dtype, np.dtype):
            dtype = set_dtype
        elif set_dtype is not False:
            raise TypeError(f'{type(set_dtype)=} is neither bool nor numpy.dtype')

        # Interpolate the gaps, to be masked again at the end
        original = stream
        stream = original.copy()
        for tr in stream:
            tr.data = interpolate_masked(tr.data)
        seis_stream, other_stream = SeisRotate.separate_streams(stream)
        seis_ids = [tr.id for tr in seis_stream]
        own_gaps = {tr.id: GapMask(tr) for tr in original
                    if tr.id in seis_ids}
        all_gaps = GapMask(seis_stream[0])
        for gap in own_gaps.values():
            all_gaps.add(gap)
        if other_stream is not None:
            other_stream = Stream([tr for tr in original
                                   if tr.id not in seis_ids])
        if self.angle > rot_limit:
            # Choose error over warning to avoid problems downstream
            # (the user can always use a "try" to bypass the error)
            raise ValueError(f'{self.angle=} > {rot_limit=}!')
        srData = SeisRotate(stream, H_over_Z=self.H_over_Z)
        srData.zrotate(self.angle, self.azimuth, horiz_too)
        srData.Z.data = np.divide(srData.Z.data, self.H_over_Z)
        srData.Z = CS.tag(srData.Z, self.trans_code)
        all_gaps.apply(srData.Z)
        for tr in (srData.N, srData.E):
            (all_gaps if horiz_too else own_gaps[tr.id]).apply(tr)

        if other_stream is None:
            return_stream = srData.stream()
        else:
            return_stream = srData.stream() + other_stream
            
        if set_dtype is not False:
            return_stream = set_stream_dtype(return_stream, dtype)
                    
        return CleanedStream(return_stream)

    def tfs(self):
        """
        Return the Z-1 and Z-2 transfer functions equal to the given rotation

        Designed to be used with the output of rotate_clean()
        I DID THIS ON THE FLY, HAVE NOT VERIFIED THE VALUES

        Returns:
            (tuple): 2-tuple containing:
                (float): Z-1 ratio
                (float): Z-2 ration
        """
        # Calculate the horizontal to vertical ratio for the given angle
        hratio = np.sin(np.radians(self.angle))
        Z1_ratio = np.abs(hratio * np.cos(np.radians(self.azimuth)))
        Z2_ratio = np.abs(hratio * np.sin(np.radians(self.azimuth)))
        return Z1_ratio, Z2_ratio


def rotate_clean(stream, avoid_spans=None, horiz_too=False, plot=False,
                 quickTest=False, remove_eqs=True, uselogvar=False,
                 verbose=True, filt_band=(0.001, 0.01), H_over_Z=1.):
    """
    Rotates vertical channel to minimize noise

    See CleanRotator.__init__() for arguments

    Returns:
        (tuple): 3-tuple containing:
            (Stream): rotated stream
            (float): angle by which Z (or Z-X-Y) was rotated
            (float): azimuth by which Z (or Z-X-Y) was rotated
    """
    obj = CleanRotator(stream, avoid_spans, plot, quickTest, remove_eqs,
                       uselogvar, verbose, filt_band, H_over_Z=H_over_Z)
    return obj.apply(stream, horiz_too=horiz_too), obj.angle, obj.azimuth

