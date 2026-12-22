import numpy as np
from obspy.core import Stream

from .logger import init_logger
import tiskitpy.util_classes as baseutils
from .util_functions.constant_runs import constant_runs

logger = init_logger()


class CleanedStream(Stream):
    """
    Stream subclass with added tag() & modified __str__(), plot() and write()
    methods

    Simply injects Trace.stats.clean_sequence info into seed_id location codes
    before handing off to Stream's __str__() and plot() methods
    """
    def __str__(self, **kwargs):
        inp = Stream(baseutils.CleanSequence.seedid_tag(self))
        return inp.__str__(**kwargs)

    def plot(self, **kwargs):
        """
        Plot the waveforms, labeled with each channel's tiskitpy_id

        Same as :meth:`obspy.core.stream.Stream.plot`, except that the location
        codes show how each channel was cleaned

        Args:
            **kwargs: arguments for :meth:`obspy.core.stream.Stream.plot`
        """
        inp = Stream(baseutils.CleanSequence.seedid_tag(self))
        return inp.plot(**kwargs)

    def mask_constant(self, min_samples=100):
        """
        Return a copy in which constant data are masked (= data gaps)

        Use this on data whose gaps were filled with zeros or any other
        constant, BEFORE cleaning or filtering them.  Each channel is only
        masked where that channel is constant.  To mask every channel wherever
        any one is constant, use
        ``TimeSpans.from_constant(stream).cutout(stream)``

        For an obspy Stream, use ``CleanedStream(stream).mask_constant()``

        Args:
            min_samples (int): mask runs of at least this many identical
                values.  Quiet or low-frequency integer data can have natural
                runs.
        Returns:
            (:class:`CleanedStream`):
        """
        out = self.copy()
        for tr in out:
            runs = constant_runs(tr.data, min_samples)
            if len(runs) == 0:
                continue
            mask = np.ma.getmaskarray(tr.data).copy()
            for i, j in runs:
                mask[i:j] = True
            tr.data = np.ma.masked_array(np.ma.getdata(tr.data), mask)
            if np.all(mask):
                logger.warning(f'{tr.id}: masked every sample, has only '
                               'constant data')
        return out

    def write(self, filename, format=None, **kwargs):
        """
        Write to a file, with masked data written as gaps

        Same as :meth:`obspy.core.stream.Stream.write`, except that masked
        traces are first split into their unmasked segments, because obspy
        does not write masked data.  Use :func:`obspy.read` and then
        :meth:`obspy.core.stream.Stream.merge` to get masked traces back.
        Gaps at the start or end of a trace are not in the file: the trace
        read back starts (ends) at its first (last) unmasked sample.

        Args:
            filename (str): name of the file to write
            format (str): file format (e.g. "MSEED")
            kwargs: arguments to pass on to obspy
        """
        out = Stream()
        for tr in self:
            if isinstance(tr.data, np.ma.MaskedArray):
                if np.all(np.ma.getmaskarray(tr.data)):
                    logger.warning(f'{tr.id}: not written, has no unmasked '
                                   'data')
                    continue
                out += tr.split()
            else:
                out.append(tr)
        out.write(filename, format=format, **kwargs)

    def seedid_tag(self, **kwargs):
        """Add tiskitpy tags to seed_id"""
        return baseutils.CleanSequence.seedid_tag(self)

    def seedid_untag(self, **kwargs):
        """Remove tiskitpy tags from seed_id"""
        return baseutils.CleanSequence.seedid_untag(self)

    def tag(self, the_tag, **kwargs):
        """Return object with tag added to clean_sequence
        
        Haven't figured out how to do it in place
        
        Args:
            the_tag (str): tag to apply
        '"""
        return baseutils.CleanSequence.tag(self, the_tag, **kwargs)

    def select(self, **kwargs):
        """
        Adds selection by tiskitpy_id
        """
        out_stream =  super().select(**kwargs)
        if len(out_stream) == 0:
            logger.debug(f'Stream.select(**{kwargs}) returned no traces, '
                        f'tag with tiskitpy_ids and retry...')
            tagged = Stream(baseutils.CleanSequence.seedid_tag(self))
            out_stream =  tagged.select(**kwargs)
            out_stream = baseutils.CleanSequence.seedid_untag(out_stream)
        if len(out_stream) == 0:
            logger.debug(f'tagging with tiskit_py_ids returned no traces, '
                        f'try stripping tags from search terms')
            for key in kwargs.keys():
                if key == 'id':
                    subs = kwargs[key].split('.')  # individual id elements
                    kwargs[key] = '.'.join([x.split('-')[0] for x in subs])
                else:
                    kwargs[key] = kwargs[key].split('-')[0]
            out_stream =  super().select(**kwargs)
        return out_stream