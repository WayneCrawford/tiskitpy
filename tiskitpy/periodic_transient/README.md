# periodic_transient

Removes periodic transients (glitches that repeat at a nearly constant interval) from
seismological data.  Based on Matlab code by E. Wielandt, used in Deen et al., 2017.

This is part of [tiskitpy](https://tiskitpy.readthedocs.io), and is installed with it. It used
to be a separate package, called `rptransient`.

- `PeriodicTransient`: calculates and removes one periodic transient
- `Transients`: does the same for a list of `PeriodicTransient`s, one after the other

The [PeriodicTransient example](https://tiskitpy.readthedocs.io/en/latest/examples/12_periodic_transient.html)
in the documentation shows each step, with figures.  The script is
`_examples/12_PeriodicTransient.py`.

## Prepare the data

Decimate broadband data first, because transients are long and the calculation is
slow at high sampling rates.  If you also remove tilt noise by rotating the vertical channel, do that
before calculating the transient:

```python
from obspy.core import read
from tiskitpy import Decimator, CleanRotator

stream = read('my_data.mseed', 'MSEED')     # 100 samples per second, channels Z, 1 and 2
decimated = Decimator([5, 5, 4]).decimate(stream)
rotator = CleanRotator(decimated, remove_eqs=True)
rotated = rotator.apply(decimated)
rotated.write('my_data_dec_rot.mseed', 'MSEED')
```

## Calculate and remove one transient

This uses data from the `_examples/` directory:

```python
from obspy.core import read
from tiskitpy import PeriodicTransient, TimeSpans

stream = read('data/LSVSB.Z.sample.mseed', 'MSEED')
trace = stream.select(channel='*Z')[0]
eq_spans = TimeSpans.from_eqs(trace)    # Times to ignore because of earthquakes

pt = PeriodicTransient('hourly', period=3620, dp=1, clips=(-150, 150),
                       transient_starttime='2009-01-23T09:03:20')
pt.calc_timing(trace, eq_spans)         # Interactive
pt.calc_transient(trace, eq_spans, plots=True)
cleaned = pt.remove_transient(trace, plots=True)
```

`PeriodicTransient` parameters:

- `name`: any name
- `period`: seconds between transients
- `dp`: how far to look on either side of `period` for a better value, in seconds.  Should be at
  least as big as the uncertainty of `period`
- `clips`: (low, high) values just outside the transient's range.  Data beyond them are clipped
- `transient_starttime`: start of the first transient.  It can be a few seconds early, but must
  not be late
- `freq_HP`, `freq_LP`: frequency band used to calculate and match the transient. By default,
  from `1/period` to 0.05 Hz, to avoid microseisms.  The transient is removed from
  the unfiltered data, so any part of it outside of this band remains.  Lowering `freq_HP` to
  `1/(2*period)` can remove more of the lowest frequencies.  Avoid `freq_HP=False` unless the data have
  very little long-period noise (such as tides), which otherwise distorts the calculated transient

The steps:

1. `calc_timing()` shows plots and asks you to validate or change three values in the terminal.
   Press RETURN to accept the current value.  Skip this step if you already know the values.
    - **Clip levels**: should just contain the stacked transients. Enter two values separated by a comma
    - **Period**: the transients should line up horizontally. If they slope up, increase
      the period
    - **Start time**: the dashed line should be just below the start of the transients.  Enter an
      offset in seconds, which is positive if the line is too low

   Put the final values in your script, so that you don't have to enter them again
2. `calc_transient()` finds the best period within `dp` of the one given, then
   stacks the data to calculate the transient.  It does not use slices that include earthquakes or have
   unusually high variance.  With `plots=True`, close each plot to continue
3. `remove_transient()` returns a cleaned copy of the trace, which must have the same start time,
   sampling rate and length as the one used in `calc_transient()`.  By default (`match=True`), it adjusts the
   timing of each transient individually, which is useful if the transients dominate the (filtered)
   data. Use `match=False` if they are subtle.  With `plots=True`, it shows the original data, the cleaned
   data (channel `CLN`) and the synthetic transients (channel `SYN`)

`calc_timing()` and `calc_transient()` call `TimeSpans.from_eqs()` themselves if you do not provide
`eq_spans`. This downloads an earthquake catalog from the USGS the first time, then uses a saved copy.

## Several transients

Use `Transients` if the data have more than one periodic transient.  You must provide the earthquake
time spans:

```python
from obspy.core import read
from tiskitpy import PeriodicTransient, TimeSpans
from tiskitpy.periodic_transient import Transients

stream = read('data/LSVSB.Z.sample.mseed', 'MSEED')
trace = stream.select(channel='*Z')[0]
eq_spans = TimeSpans.from_eqs(trace)

transients = Transients([
    PeriodicTransient('hourly', 3620, 1, (-150, 150), '2009-01-23T09:03:20'),
    # Add other transients here
])
transients.calc_timing(trace, eq_spans, prep_filter=False)
transients.calc_transients(trace, eq_spans, plot=True, prep_filter=False)
cleaned = transients.remove_transients(trace, plot=True)
```

`prep_filter` applies Wielandt's band-pass filter (about 0.002 to 0.03 Hz) before each step, in
addition to each transient's own filter.  It is on by default for `calc_timing()` and
`calc_transients()`, and off for `remove_transients()`, which otherwise would return filtered data.
