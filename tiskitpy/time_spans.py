#!env python3
"""Class of time spans to remove, keep, zero, etc. in Trace or Stream data"""
from pathlib import Path
from copy import deepcopy

from obspy.clients.fdsn import Client
from obspy.core.event import Catalog, read_events
from obspy.core import UTCDateTime
from obspy.core.stream import Stream, Trace
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.dates import date2num

from .util_classes import CleanSequence
from .cleaned_stream import CleanedStream
from .util_functions.constant_runs import constant_runs
from .util_functions.stream_merge_masked import stream_merge_masked
from .logger import init_logger

logger = init_logger()
ZERO_TAG = 'ZEROS'

class TimeSpans:
    """
    A class specifying time spans, to be removed, kept, zeroed, etc.
    
    Times are obspy UTCDateTimes
    
    You can initialize using either:

    - A list of (start_time, end_time) pairs (start_time and end_time can
      be any input to UTCDateTime, including UTCDateTime)
    - A list of UTCDateTime start_times and a list of UTCDateTime end_times
      (the lists must be the same length)
    """
    def __init__(self, spans: list=None, start_times: list=None, end_times: list=None):
        if spans is not None:
            if start_times is not None or end_times is not None:
                raise ValueError('You provided spans AND start_times '
                                 'and/or end_times')
            try:
                self._start_times = [UTCDateTime(x[0]) for x in spans]
                self._end_times = [UTCDateTime(x[1]) for x in spans]
            except Exception as err:
                raise TypeError('Could not convert at least one of the span '
                                f'input values to UTCDateTime: {err}')
        elif start_times is not None and end_times is not None:
            if not len(start_times) == len(end_times):
                raise ValueError(
                    f'{len(start_times)=} != {len(end_times)=}')
            try:
                self._start_times = [UTCDateTime(x) for x in start_times]
            except Exception as err:
                raise TypeError('Could not convert at least one of the '
                                f'start_times to UTCDateTime(): {err}')
            try:
                self._end_times = [UTCDateTime(x) for x in end_times]
            except Exception as err:
                raise TypeError('Could not convert at least one of the '
                                f'end_times to UTCDateTime(): {err}')
        else:
                self._start_times = []
                self._end_times = []
        self._organize()

    @property
    def start_times(self):
        """list of span start times"""
        return self._start_times.copy()

    @property
    def end_times(self):
        """list of span start times"""
        return self._end_times.copy()

    @property
    def spans(self):
        """list of spans [start_time, end_time]"""
        return [[x, y] for x, y in zip(self._start_times, self._end_times)]

    @classmethod
    def from_eqs(cls, time_bounds, minmag=5.85, days_per_magnitude=1.5,
                 eq_file=None, save_eq_file=True):
        """
        Generate timespans to avoid because of earthquakes.

        Will read earthquakes from the USGS online catalog the first time,
        saving the information to a file that can be subsequently used

        Args:
            time_bounds (tuple, :class:`obspy.stream.Stream` or :class:`obspy.stream.Trace`):
                time bounds to use.  Bounds are forced to be beginning (startime)
                and end (endtime) of a day:

                - if tuple: (starttime, endtime) as :class:`UTCDateTime`
                  or ISO8601-compatible string
                - if :class:`obspy.stream.Trace`: the trace's starttime and
                  endtime
                - if :class:`obspy.stream.Stream`: earliest trace starttime
                  and latest trace endtime

            minmag (float): EQ Magnitude above which to cut out times
            days_per_magnitude (float): days to cut per magnitude above
                min_magnitude
            eq_file (str): the eq filename (otherwise, generates it)
            save_eq_file (bool): save the catalog file for future use
        Returns:
            eq_spans (:class:`TimeSpans`): time spans covering EQ signal
        """
        starttime, endtime = _get_time_bounds(time_bounds)
        if isinstance(time_bounds, tuple):
            starttime, endtime = time_bounds[0], time_bounds[1]
            if isinstance(starttime, str):
                try:
                    starttime = UTCDateTime(starttime)
                except Exception:
                    raise ValueError(f"UTCDateTime() could not read {starttime=}")
            if isinstance(endtime, str):
                try:
                    endtime = UTCDateTime(endtime)
                except Exception:
                    raise ValueError(f"UTCDateTime() could not read {endtime=}")
        elif isinstance(time_bounds, Trace):
            starttime = time_bounds.stats.starttime
            endtime = time_bounds.stats.endtime
        elif isinstance(time_bounds, Stream):
            starttime = min([x.stats.starttime for x in time_bounds])
            endtime = max([x.stats.endtime for x in time_bounds])
        else:
            raise TypeError(f'{type(time_bounds)=}, not tuple, Trace or Stream')
        starttime = starttime.replace(hour=0, minute=0, second=0, microsecond=0)
        endtime = endtime.replace(hour=23, minute=59, second=59, microsecond=999999)
        if eq_file is None:
            eq_file = _eq_filename(starttime, endtime, minmag)
        if Path(eq_file).is_file():
            cat = read_events(eq_file, format="quakeml")
        else:
            logger.info(f"Didn't find local EQ file '{eq_file}', reading from USGS online catalog...")
            try:
                cat = Client("USGS").get_events(
                    starttime=starttime
                    - _calc_eq_cut(9, minmag, days_per_magnitude),
                    endtime=endtime,
                    minmagnitude=minmag,
                    orderby="time-asc",
                )
                logger.info("Done")
                logger.info(f'writing catalog to "{eq_file}"')
                if save_eq_file:
                    cat.write(eq_file, format="quakeml")
            except Exception as e:  # except FDSNNoServiceException as e:
                logger.warning(e)
                logger.warning('!!!Continuing without removing EQs!!!')
                return cls([])
            

        new_cat = Catalog(
            events=[x for x in cat if x.preferred_magnitude().mag >= minmag]
        )
        spans = [[x.preferred_origin().time,
                  x.preferred_origin().time
                  + _calc_eq_cut(x.preferred_magnitude().mag,
                                 minmag, days_per_magnitude)]
                  for x in new_cat if _calc_eq_cut(x.preferred_magnitude().mag,
                                                   minmag, days_per_magnitude)
                                   > 0]
        return cls(spans)

    @classmethod
    def from_gaps(cls, stream):
        """
        Generate time spans covering the data gaps in a stream

        A time is in a gap if ANY channel has no data there, including before
        a channel's first sample or after its last sample, if other channels
        have data at that time.

        Args:
            stream (:class:`obspy.core.stream.Stream`): the data.  Gaps can be
                masked samples or breaks between traces of the same channel
        Returns:
            (:class:`TimeSpans`): spans from the first to the last missing
                sample of each gap (the same time if only one is missing)
        """
        stream = stream_merge_masked(stream)
        if len(stream) == 0:
            return cls([])
        first, last = _get_time_bounds(stream)
        spans = []
        for tr in stream:
            st, dt, npts = tr.stats.starttime, tr.stats.delta, tr.stats.npts
            spans.extend([st + i*dt, st + (j-1)*dt]
                         for i, j in _true_runs(np.ma.getmaskarray(tr.data)))
            # Missing samples at the edges, ignoring sub-sample misalignments
            if (n := round((st - first) / dt)) > 0:
                spans.append([st - n*dt, st - dt])
            if (n := round((last - tr.stats.endtime) / dt)) > 0:
                spans.append([st + npts*dt, st + (npts-1+n)*dt])
        return cls(spans)

    @classmethod
    def from_constant(cls, stream, min_samples=100):
        """
        Generate time spans covering constant data, such as zero-filled gaps

        A time is in a span if ANY channel has the same value for at least
        ``min_samples`` samples in a row.  Only finds exactly equal values:
        constant data that were subsequently filtered or cleaned are missed.

        ``TimeSpans.from_constant(stream).cutout(stream)`` makes these times
        data gaps on every channel.  To do so only on the channels
        that are constant, use :meth:`CleanedStream.mask_constant`

        Args:
            stream (:class:`obspy.core.stream.Stream`): the data
            min_samples (int): shortest run of identical values to include.
                Quiet or low-frequency integer data can have natural runs.
        Returns:
            (:class:`TimeSpans`): spans from the first to the last sample of
                each constant run
        Raises:
            ValueError: if a channel is constant over its whole length
        """
        spans = []
        for tr in stream_merge_masked(stream):
            runs = constant_runs(tr.data, min_samples)
            if sum(j-i for i, j in runs) == np.ma.count(tr.data) > 0:
                raise ValueError(f'{tr.id} has only constant data')
            st, dt = tr.stats.starttime, tr.stats.delta
            spans.extend([st + i*dt, st + (j-1)*dt] for i, j in runs)
        return cls(spans)

    # INFORMATION METHODS
    def __len__(self):
        return len(self.start_times)

    def __eq__(self, other):
        if not len(self.start_times) == len(other.start_times):
            return False
        for sta, eta, stb, etb in zip(
            self.start_times,
            self.end_times,
            other.start_times,
            other.end_times,
        ):
            if not sta == stb:
                return False
            if not eta == etb:
                return False
        return True

    def __repr__(self):
        return f"TimeSpans({len(self._start_times):d} spans)"

    def __str__(self):
        s =  "TimeSpans: start              |            end\n"
        s += "==============================+===============================\n"
        for st, et in zip(self.start_times, self.end_times):
            s += f" {str(st):28} | {str(et):28}\n"
        return s

    def __add__(self, other):
        """
        Appends TimeSpan object to self

        Args:
            other (~class `TimeSpans`): time spans to append
        """
        if not isinstance(other, TimeSpans):
            raise TypeError(f"Tried to add a {type(other)} to a TimeSpans")
        return TimeSpans(start_times=self.start_times + other.start_times,
                         end_times=self.end_times + other.end_times)

    def __radd__(self, other):  # Allows us to use sum()
        if other == 0:
            return self
        else:
            return self.__add__(other)

    def __and__(self, other):
        """
        Combine two TimeSpans, eliminating everything not in both
        """
        if not isinstance(other, TimeSpans):
            raise TypeError(f"Tried to and a {type(other)} to a TimeSpans")
        # Make sure both are ordered and have non-overlapping elements
        self._organize()
        other._organize()
        
        overlaps = [_span_overlap(x, y) for x in self.spans for y in other.spans]
        # Ignore spans that only touch
        return TimeSpans([x for x in overlaps if x is not None and x[0] < x[1]])

    def __or__(self, other):
        """
        Combine two TimeSpans, keeping everything in eaither
        """
        new = deepcopy(self)
        new._organize()
        other._organize()
        
        new._start_times.extend(other.start_times)
        new._end_times.extend(other.end_times)
        new._organize()

        return new

    @staticmethod
    def _get_addrs(starttime, endtime, trace_stats):
        """
        Return Trace addresses corresponding to a given time span
        
        Special cases:
          - returns 0, end_addr if span starts before the Trace
          - returns start_addr, trace-stats.npts if span ends after the Trace
          - returns 0, trace_stats.npts if span covers the entire Trace
          - returns None, None if span is not in the trace
        
        Args:
            starttime: span start time
            endtime: span end time
            trace_stats: Trace statistics
        """
        if not isinstance(starttime, UTCDateTime):
            raise TypeError(f"starttime is {type(starttime)}, not UTCDateTime")
        if not isinstance(endtime, UTCDateTime):
            raise TypeError(f"endtime is {type(endtime)}, not UTCDateTime")
        if endtime < trace_stats.starttime or starttime > trace_stats.endtime:
            return None, None
        # Keeps rounding errors from adding a sample to either end
        tolerance = 1e-3
        start_addr = max(
            np.floor((starttime - trace_stats.starttime)
                     * trace_stats.sampling_rate + tolerance), 0
        )
        end_addr = min(
            np.ceil((endtime - trace_stats.starttime)
                    * trace_stats.sampling_rate - tolerance),
            trace_stats.npts,
        )
        return int(start_addr), int(end_addr)

    def _contains_samples(self, trace_stats):
        """
        Return which of a trace's samples are in the time spans

        A sample is in a span if start_time <= sample time <= end_time.
        The TimeSpans object is not modified, and its spans can extend beyond
        the trace.

        Unlike :meth:`cutout`, does not include the nearest sample outside of
        the span if a start or end time is between samples.

        Args:
            trace_stats (:class:`obspy.core.trace.Stats`): Trace statistics
        Returns:
            (:class:`numpy.ndarray`): True for each sample in a span
        """
        st, sr = trace_stats.starttime, trace_stats.sampling_rate
        tolerance = 1e-3  # in samples, for rounding errors
        inside = np.zeros(trace_stats.npts, dtype=bool)
        for s, e in zip(self.start_times, self.end_times):
            first = int(np.ceil((s - st) * sr - tolerance))
            last = int(np.floor((e - st) * sr + tolerance))
            inside[max(first, 0): max(last + 1, 0)] = True
        return inside

    def _validate(self):
        """
        Raises error if there is a problem, returns false if not organized

        Raises:
            (ValueError): if
                - len(start_times) ~= len(end_times)
                - not every object in start_times and end_times is a UTCDateTime
                - start_times[i] > end_times[i]
        Returns:
            (bool): False if start times are not ordered, or there are overlaps
                 between time spans.  True otherwise
        """
        # Look for errors
        if not len(self.start_times) == len(self.end_times):
            raise ValueError(
                f"{len(self.start_times)=} != {len(self.end_times)=}")
        for x in self.start_times:
            if not isinstance(x, UTCDateTime):
                raise ValueError("There is a non-UTCDateTime starttime value")
        for x in self.end_times:
            if not isinstance(x, UTCDateTime):
                raise ValueError("There is a non-UTCDateTime endtime value")
        for (s, e) in self.spans:
            if s > e:
                raise ValueError(f"start_time > end_time ({s}, {e})")
        
        # Look for unorganized data
        # start_times not sorted
        if not sorted(self.start_times) == self.start_times:
            return False
        # overlapping windows
        for startafter, endbefore in zip(self.start_times[1:],
                                         self.end_times[:-1]):
            if startafter <= endbefore:
                return False
        return True

    # METHODS OPERATING ON THE TIMESPANS OBJECT
    def invert(self, ts_starttime, ts_endtime):
        """
        Return inverted time spans

        If input TimeSpan had spans from A->A'', B->B'and C->C'', output
        TimeSpan will have spans from ts_starttime->A, A'->B, B'->C and
        C'->ts_endtime  if ts_starttime < A and ts_endtime > B.
        If ts_start_time -> ts_endtime, is outside of the time spans, will
        simply use them for the time span

        Args:
            ts_startime (:class:`obspy.core.UTCDateTime`): timeseries start
                time.  If None, inverted TimeSpans will start at the first
                end_time
            ts_startime (:class:`obspy.core.UTCDateTime`): timeseries end time.
                If None, inverted TimeSpans will end at the last start_time
        Returns:
            (:class:`TimeSpans`)
        """
        self._organize()
        
        if isinstance(ts_starttime, str):
            try:
                ts_starttime = UTCDateTime(ts_starttime)
            except Exception:
                raise RunTimeError(f'Could not convert  {ts_starttime=} to UTCDateTime')
        elif not isinstance(ts_starttime, (UTCDateTime, type(None))):
            raise TypeError('ts_starttime is not a UTCDateTime, str or None')
        if isinstance(ts_endtime, str):
            try:
                ts_endtime = UTCDateTime(ts_endtime)
            except Exception:
                raise RunTimeError(f'Could not convert {ts_endtime=} to UTCDateTime')
        if not isinstance(ts_endtime, (UTCDateTime, type(None))):
            raise TypeError('ts_endtime is not a UTCDateTime, str or None')
        
        if len(self) == 0 and (ts_starttime is None or ts_endtime is None):
            raise ValueError('cannot invert an empty TimeSpans without '
                             'ts_starttime and ts_endtime')
        if ts_starttime is None:
            ts_starttime = self.end_times[0]
        if ts_endtime is None:
            ts_endtime = self.start_times[-1]
        if ts_starttime >= ts_endtime:
            raise ValueError('ts_starttime > ts_endtime')
        new_spans = [x for x in self.spans if x[1] > ts_starttime and x[0] < ts_endtime]
        if len(new_spans) == 0:
            if len(self) == 0:
                pass
            elif ts_starttime > self.end_times[-1]:
                logger.info(f'{ts_starttime=} after end of TimeSpans')
            elif ts_endtime < self.start_times[0]:
                logger.info(f'{ts_endtime=} before start of TimeSpans')
            return TimeSpans([[ts_starttime, ts_endtime]])
        if ts_starttime < new_spans[0][0]:
            new_spans = [[ts_starttime, ts_starttime]] + new_spans
        if ts_endtime > new_spans[-1][1]:
            new_spans.append([ts_endtime, ts_endtime])
        new_st = [x[1] for x in new_spans[:-1]]
        new_et = [x[0] for x in new_spans[1:]]

        return TimeSpans(start_times=new_st, end_times=new_et)

    def append(self, new_time_spans):
        """
        Combines two TimeSpans objects (REPLACED BY COMBINE)

        Args:
            new_time_spans (:class:`TimeSpans`): object to combine with self
        """
        logger.warning('TimeSpans.append() has been renamed '
                       'TimeSpans.combine(), change your code before append()'
                       ' is deleted!')
        self.combine(new_time_spans)

    def combine(self, new_time_spans):
        """
        Combines two TimeSpan objects, keeping everything in either

        Args:
            new_time_spans (:class:`TimeSpans`): object to combine with self
        """
        new_time_spans._validate()
        self._validate()
        self._start_times.extend(new_time_spans.start_times)
        self._end_times.extend(new_time_spans.end_times)
        self._organize()

#     def or(self, or_time_spans):
#         """
#         Combines two TimeSpan objects, keeping everything in eaither
# 
#         Args:
#             new_time_spans (:class:`TimeSpans`): object to combine with self
#             
#         Returns:
#             TimeSpans
#         """
#         # Make sure both are ordered and have non-overlapping elements
#         or_time_spans._organize()
#         self._organize()
#         
#         out_time_spans = self.copy()
#         return out_time_spans.combine(or_time_spans)
# 
#     def and(self, and_time_spans):
#         """
#         Combines two TimeSpan objects, eliminating everything not in both
#         
#         Returns in place
# 
#         Args:
#             new_time_spans (:class:`TimeSpans`): object to combine with self
#             
#         Returns:
#             TimeSpans
#         """
#         # Make sure both are ordered and have non-overlapping elements
#         and_time_spans._organize()
#         self._organize()
#         
#         out_time_spans = TimeSpans()
#         for span in self.spans:
#             for and_span in and_time_spans:
#                 if (overlap := _span_overlap (span, and_span) is not None):
#                     out_time_spans += overlap           
#         
#         return out_time_spans

    def _organize(self):
        """
        Order starttimes and endtimes by increasing starttime, and combine
        overlapping time spans
        """
        if self._validate() is True:
            # Already ordered and non-overlapping
            return

        # sort by start_times
        self._end_times = [
            x for _, x in sorted(zip(self.start_times, self.end_times))
        ]
        self._start_times = sorted(self.start_times)

        # combine any overlaps
        start_times = [self.start_times[0]]
        end_times = [self.end_times[0]]
        for st, et in zip(self.start_times[1:], self.end_times[1:]):
            if st > end_times[-1]:
                start_times.append(st)
                end_times.append(et)
            # otherwise extend the previous entry
            else:
                end_times[-1] = max(end_times[-1], et)
        self._start_times = start_times
        self._end_times = end_times

    # METHODS OPERATING ON OUTSIDE OBJECTS
    def zero(self, inp, plot=False):
        """
        Zero out data in the time spans

        Arguments:
            inp (:class:`obspy.core.Trace` or :class:`obspy.core.Stream`): seismological data
            plot: plot data with spans cut out

        Returns:
            :class:`obspy.core.Trace` or :class:`obspy.core.Stream`
        """
        if isinstance(inp, Trace):
            tr = inp.copy()  # Do not destroy original
            for st, et in zip(self.start_times, self.end_times):
                start_addr, end_addr = self._get_addrs(st, et, tr.stats)
                if start_addr is not None:
                    tr.data[start_addr: end_addr + 1] = 0.0
                    tr = CleanSequence.tag(tr, ZERO_TAG)
            if plot:
                Stream([tr, inp]).plot(color="blue", equal_scale=False)
            return tr
        elif isinstance(inp, Stream):
            stream = CleanedStream(inp)
            for tr in stream:
                new_tr = self.zero(tr)
                stream.remove(tr)
                stream.append(new_tr)
            if plot:
                (stream + inp).plot(color="blue", equal_scale=False)
            return stream
        else:
            raise TypeError("inp is not an obspy Trace or Stream")

    def split(self, in_stream, merge=True, plot=False):
        """
        Returns a Stream containing only the specified time spans

        Arguments:
            inp (:class:`obspy.core.Trace` or :class:`obspy.core.Stream`): seismological data
            merge (bool): Merge traces with the same seed_id into masked arrays.
            plot: plot result

        Returns:
            :class:`obspy.core.Stream`
        """
        if isinstance(in_stream, Trace):
            in_stream = Stream([in_stream])
        if isinstance(in_stream, Stream):
            new_stream = Stream()
            for tr in in_stream:
                new_stream += self._split_trace(tr)
            if merge is True:
                new_stream.merge(fill_value=None)
            if plot:
               new_stream.plot(color="blue", equal_scale=False)
            return new_stream
        else:
            raise TypeError("inp is not an obspy Trace or Stream")

    def _split_trace(self, in_trace):
        stream = Stream()
        for st, et in zip(self.start_times, self.end_times):
            start_addr, end_addr = self._get_addrs(st, et, in_trace.stats)
            if start_addr is not None:
                stream.append(in_trace.copy().trim(st, et))
        return stream


    def has_zeros(self, starttime, endtime):
        """
        Does the given time span intersect any of the TimeSpans?

        Arguments:
            starttime (UTCDateTime): start time
            endtime (UTCDateTime): end time

        Returns:
            (bool):
        """
        for st, et in zip(self.start_times, self.end_times):
            if st < starttime and et > starttime:
                return True
            elif st >= starttime and st < endtime:
                return True
        return False

    def interp(self, inp, plot=False):
        """
        Interpolate data from the start to end values in each time span

        Arguments:
            inp (Trace or :class:`obspy.core.Stream`): seismological data
            plot: plot traces with spans cut out

        Returns:
            trace with interpolated data in each time span
        """
        if isinstance(inp, Trace):
            stream = Stream([inp.copy()])  # Do not modify original
        elif isinstance(inp, Stream):
            stream = inp.copy()
        else:
            raise TypeError("inp is not an obspy Trace or Stream")
        for tr in stream:
            tr.stats.channel = "XX" + tr.stats.channel[2]

            for st, et in zip(self.start_times, self.end_times):
                start_addr, end_addr = self._get_addrs(st, et, tr.stats)
                if start_addr is None:
                    continue
                end_addr = min(end_addr, tr.stats.npts - 1)
                tr.data[start_addr: end_addr + 1] = np.linspace(
                    tr.data[start_addr],
                    tr.data[end_addr],
                    end_addr - start_addr + 1,
                )
        if plot:
            (stream + inp).plot(color="blue", equal_scale=False)
        if isinstance(inp, Trace):
            return stream[0]
        return stream

    def cutout(self, inp, plot=False):
        """
        Cut out data in the indicated time spans

        The cut-out samples are masked: traces keep their start times and
        lengths, and the samples are treated as data gaps.  Use
        :meth:`zero` or :meth:`interp` to replace the samples instead, and
        :meth:`CleanedStream.write` to write the result to a file.

        Arguments:
            inp (:class:`obspy.core.Trace` or :class:`obspy.core.Stream`): seismological data
            plot: plot data with spans cut out

        Returns:
            :class:`obspy.core.Trace` or :class:`CleanedStream`
        """
        if isinstance(inp, Trace):
            outp = self._cutout_trace(inp)
        elif isinstance(inp, Stream):
            outp = CleanedStream([self._cutout_trace(tr) for tr in inp])
        else:
            raise TypeError("inp is not an obspy Trace or Stream")
        if plot:
            (Stream() + outp + inp).plot(color="blue", equal_scale=False)
        return outp

    def _cutout_trace(self, trace):
        trace = trace.copy()
        mask = np.ma.getmaskarray(trace.data).copy()
        for st, et in zip(self.start_times, self.end_times):
            start_addr, end_addr = self._get_addrs(st, et, trace.stats)
            if start_addr is not None:
                mask[start_addr: end_addr + 1] = True
        if np.any(mask):
            trace.data = np.ma.masked_array(np.ma.getdata(trace.data), mask)
        return trace

    def plot(self, stream=None, color="red", alpha=0.25, title=None, **kwargs):
        """
        Make a stream or trace plot with highlighted time spans

        Args:
            stream (:class:`obspy.core.trace.Stream` or :class:`obspy.core.trace.Trace`):
                obspy stream/trace to plot
            color (str): highlight color
            alpha (float): highlight transparency alpha (1=opaque, 0 =
                invisible)
            title (str): figure title
            kwargs (dict): arguments to stream/trace plot program
        Returns:
            (tuple):
                fig (matplotlib Figure):
                ax (list): list of axes
        """
        if alpha < 0:
            raise ValueError("alpha < 0")
        elif alpha > 1:
            raise ValueError("alpha > 1")
        # Delay plotting or saving until after we decorate the graph
        outfile = kwargs.pop('outfile', None)
        show = kwargs.pop('show', True)
        block = kwargs.pop('block', True)
        kwargs['handle'] = True

        if stream is not None:
            # Plot the stream or trace
            fig = stream.plot(**kwargs)
        else:
            fig, ax = plt.subplots()
            ax.xaxis.axis_date()

        # Add colors for time spans
        for ax in fig.get_axes():
            for st, et in zip(self.start_times, self.end_times):
                xmin = date2num(st)
                xmax = date2num(et)
                ax.axvspan(xmin, xmax, facecolor=color, alpha=0.25)
        
        if title is not None:
            fig.suptitle(title)

        # Plot to screen or save to file
        if outfile:
            fig.savefig(outfile)
        elif show is True:
            try:
                plt.show(block=block)
            except Exception:
                plt.show()
        return fig, fig.get_axes()


def _true_runs(values):
    """
    Return the runs of True in a boolean array

    Args:
        values (:class:`numpy.ndarray`): 1-D boolean array
    Returns:
        (list of tuple): (first index, last index + 1) of each run
    """
    edges = np.flatnonzero(np.diff(np.concatenate(([0], values, [0]))))
    return [(int(i), int(j)) for i, j in zip(edges[::2], edges[1::2])]


def _calc_eq_cut(mag, minmag, days_per_magnitude):
    if mag < minmag:
        return None
    return (mag - minmag) * 86400 * days_per_magnitude


def _eq_filename(starttime, endtime, minmag):
    """
    Create earthquake file filename

    Args:
        starttime (UTCDateTime): start time
        endtime (UTCDateTime): end time
        min_magmitude (float): minimum magnitude saved
    Returns:
        filename (string): includes startday to endday information
    """
    ts_dir = Path('.time_spans')
    ts_dir.mkdir(exist_ok=True)
    tfmt = "%Y%m%d"
    return str(ts_dir /
        f"{starttime.strftime(tfmt)}-{endtime.strftime(tfmt)}_MM{minmag:g}_eqcat.qml")


def _span_overlap(span_1, span_2):
    """
    Return the overlap between two time spans
    
    Args:
        span_1 (tuple): (start_time_1, end_time_1)
        span_2 (tuple): (start_time_2, end_time_2)
        
    Returns:
        tuple: start_time_overlapped, end_time_overlapped (None if no overlap)
    """
    if span_1[0] > span_2[1] or (span_2[0] > span_1[1]):
        return None
    else:
        return (max([span_1[0], span_2[0]]), min([span_1[1], span_2[1]]))


def _get_time_bounds(time_bounds):
    """
    Return startime and endtime from input time_bounds object
    
    
    Args:
        time_bounds (tuple, :class:`obspy.stream.Stream` or :class:`obspy.stream.Trace`):
            time bounds to use.  Bounds are forced to be beginning (startime)
            and end (endtime) of a day:
                - if tuple: (starttime, endtime) as :class:`UTCDateTime`
                  or ISO8601-compatible string
                - if :class:`obspy.stream.Trace`: the trace's starttime and
                  endtime
                 - if :class:`obspy.stream.Stream`: earliest trace starttime
                   and latest trace endtime
    """
    if isinstance(time_bounds, tuple):
        starttime, endtime = time_bounds[0], time_bounds[1]
        if isinstance(starttime, str):
            try:
                starttime = UTCDateTime(starttime)
            except Exception:
                raise ValueError(f"UTCDateTime() could not read {starttime=}")
        if isinstance(endtime, str):
            try:
                endtime = UTCDateTime(endtime)
            except Exception:
                raise ValueError(f"UTCDateTime() could not read {endtime=}")
    elif isinstance(time_bounds, Trace):
        starttime = time_bounds.stats.starttime
        endtime = time_bounds.stats.endtime
    elif isinstance(time_bounds, Stream):
        starttime = min([x.stats.starttime for x in time_bounds])
        endtime = max([x.stats.endtime for x in time_bounds])
    else:
        raise TypeError(f'{type(time_bounds)=}, not tuple, Trace or Stream')
    return starttime, endtime