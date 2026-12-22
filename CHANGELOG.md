## 2.8.0

- New features
    - ``power_of_two`` parameter for ``SpectralDensity.from_stream()`` (and therefore
      ``DataCleaner()``).  If False, the window length is the even number of samples
      closest to ``window_s``, instead of being increased to a power of two.  The
      default (True) gives the same windows as before
- BUGFIXES that could change results
    - ``DataCleaner.apply()`` with ``in_time_domain=True`` subtracted the coherent noise
      one sample late, so most high-frequency noise was not removed.  The default
      (frequency domain) was not affected
- Other bugfixes
    - The installed package did not include the built-in FIR conversion coefficients, so
      ``FIRConverter.from_builtin()`` and ``FIR_convert_SDS`` could not find any
    - ``Transients.remove_transients()`` gives a clear error (``RuntimeError``) if you did not
      run ``calc_transients()`` first
    - ``PeriodicTransient.calc_transient()``: ``match`` never had any effect. It is now
      deprecated and logs a warning.  Use ``match`` in ``remove_transient()``
    - ``PeriodicTransient.remove_transient()`` raises a ``ValueError`` if the trace's start time,
      sampling rate or length is not the same as in ``calc_transient()``.  Before,
      it could subtract the transients at the wrong times
- Maintenance
    - ``tests/longtest_cleaning.py`` works again, with new reference values and a
      new case: cleaned spectra without rotation
    - Fixed the ``12_PeriodicTransient.py`` and ``example_impulse.py`` examples, which
      used a module and a file that no longer exist
    - Updated the ``periodic_transient`` README
    - Fixed a documentation build error (``CleanedStream.plot()`` docstring)

## 2.7.1

- **Changes that could affect existing scripts**
    - ``SpectralDensity.from_stream()`` overlaps windows by default, by an amount that
      depends on the window type (65% for the default, ``prol4pi``). Spectra
      have less scatter, but ``n_windows``, and which windows ``z_threshold``
      rejects, change.  Set ``overlap=0`` for the previous behavior
- New features
    - ``overlap`` parameter for ``SpectralDensity()`` and
      ``SpectralDensity.from_stream()`` (and therefore ``DataCleaner()``)
    - ``SpectralDensity.overlap`` property
    - ``n_independent_windows`` property for ``SpectralDensity`` and
      ``ResponseFunctions``.  Coherence significance levels and response function
      uncertainties use it, because overlapping windows are not independent
- BUGFIXES that could change results
    - ``coh_signif()`` and ``coherence_significance_level()`` were much too high (for
      example, 0.24 instead of 0.03 for 100 windows).  ``DataCleaner`` and
      ``ResponseFunctions`` now use more frequencies: those whose coherence is between
      the new and old levels. To use fewer, increase ``n_to_reject`` or set
      ``min_freq`` and ``max_freq``
    - ``SpectralDensity.from_stream()``: windows could include the last sample
      of a span in ``avoid_spans`` or ``remove_eqs``, and single-sample spans
      were ignored. These spans now give the same windows as a data
      gap covering the same samples.  Windows after a span
      can start one sample later than before
    - ``SpectralDensity.avoided_spans``:
        - Spans end at the last unused sample (was the first used sample), so
          that using them as ``avoid_spans`` still selects the same windows
        - Failed if the object had no data end time
    - ``ResponseFunctions`` and ``DataCleaner`` crashed if ``n_to_reject`` was an even
      number greater than zero
    - ``ResponseFunctions`` and ``DataCleaner``: if ``n_to_reject`` was 3 or more, the
      lowest frequencies were rejected if the highest ones were incoherent, and vice
      versa
- Maintenance
    - Updated the documentation's example outputs and figures. The compliance example now
      uses ``avoid_constant=None``, because its noise-free horizontal channels are
      nearly constant

## 2.7.0

**PSD levels are 3 dB lower than in all previous versions**, which were twice too
high. To compare with values calculated using an earlier version, divide
those values by 2, or subtract 3.01 dB.  Remove any 3 dB correction from your own
scripts.

Coherences, frequency response functions, compliances, cleaned data and
rotation angles do not change.

- BUGFIXES that change results
    - ``SpectralDensity.from_stream()``: auto- and cross-spectral densities were
      twice too high (the one-sided factor of 2 was applied twice)
    - ``PSDVals.as_trace()``, also used by ``SeafloorSynthetic.streams()``:
        - Trace amplitudes were too low by a factor of sqrt(2) (3 dB) at 1 sample
          per second, and wrong by much more at other sampling rates.  The
          1 sps error was hidden because ``SpectralDensity`` had the
          opposite one
        - The trace had the wrong length if ``ref_trace`` was a
          dict and the sampling rate was not 1 sps
    - ``plot_compliance_stack()``: the Z PSD's dB values were doubled
- Maintenance
    - Added tests of absolute PSD levels
    - Updated the example figures whose levels changed. Example 8 now uses
      ``z_threshold=2``, to reject noisy windows

## 2.6.0

Handles data gaps consistently: missing data are never used, whichever channel
they are on.  See the new "Data gaps" documentation page.

- **Changes that could affect existing scripts**
    - ``TimeSpans.cutout()`` returns masked data (= data gaps). It used to
      set the data to zero, and spectra calculated from these
      data used the zeros. obspy refuses to filter masked
      data: use ``TimeSpans.zero()`` if you need zeros
    - ``DataCleaner.apply()`` and ``CleanRotator.apply()`` return masked data if
      there are gaps in the input (``DataCleaner.apply()`` used to
      interpolate them). Use ``CleanedStream.write()`` to write them to a file
    - ``SpectralDensity.from_stream()``:
        - Avoids constant data (at least 100 identical samples in a row). Set
          ``avoid_constant=None`` for the previous behavior
        - No longer adds ``-SPANS`` to the channel ids, or changes the channel
          order, because the data have gaps
        - Does not truncate tapered integer data to integers.  Levels change
          significantly only for data of a few counts, but
          ``z_threshold`` may reject different windows
        - Raises a ``ValueError`` if there are no usable windows
- BUGFIXES that could change results
    - ``SpectralDensity.from_stream()``: if gaps were not the same on all
      channels, interpolated data were used in the spectra
    - ``TimeSpans``: a span that contained or overlapped another could be
      shortened.  This could make ``remove_eqs`` stop avoiding a large earthquake
      too early, if a smaller one came after it
    - ``DataCleaner.apply()``:
        - Only cleaned the first segment of each channel if the stream was split
          into segments
        - Could clean the wrong channel, or crash, if the channels did
          not start at the same time
    - ``SpectralDensity.window_seconds`` was in samples, so ``used_spans`` and
      ``avoided_spans`` were wrong if the sampling rate was not 1 Hz
    - ``TimeSpans.cutout()`` cut out the wrong samples if the sampling rate was not
      1 Hz
    - Some windows and spans started one sample early or ended one sample late,
      because of rounding errors
- Other BUGFIXES
    - ``SpectralDensity.from_stream()`` accepts streams with several traces per
      channel, and any combination of gaps, ``avoid_spans``, ``time_spans`` and
      ``remove_eqs``. It accepts gaps with ``starttimes``, dropping windows
      that include a gap
    - ``CleanRotator`` accepts data with gaps, and ``avoid_spans`` with
      ``remove_eqs=False``
    - ``TimeSpans``:
        - ``split()`` and ``cutout()`` accept a Trace
        - ``interp()`` does not modify an input Trace, and accepts spans that go
          past the end of the data
        - Empty objects can be inverted and used for ``avoid_spans``
    - ``rotate_clean()`` works (it always crashed) and uses its ``horiz_too``
      argument
    - ``stream_synchronize()`` does not change the order of the traces
- Minor
    - New ``TimeSpans.from_gaps()`` and ``TimeSpans.from_constant()``
    - New ``CleanedStream.mask_constant()``: turns constant data, such as
      zero-filled gaps, into real gaps
    - New ``CleanedStream.write()``: writes masked data as gaps
- Maintenance
    - The ``ignore_gaps`` argument of ``SpectralDensity.from_stream()`` is
      deprecated (it never had any effect)

## 2.5.0
- BUGFIXES
    - ``SpectralDensity.plots()`` handles ``dpi`` argument correctly
- Minor
    - New ``tiskitpy compare_SDS_XML`` subcommand: lists the NSLCs that are
      in both an SDS directory and a StationXML file, only in the StationXML
      file and only in the SDS directory
    - ``FIR_convert_SDS``:
        - copies, by default, the channels that are not converted (no
          FIR stage matches the converter, not in the StationXML file, or
          several StationXML channel epochs) to the ``--out_dir`` directory.
        - Refuses an existing ``--out_dir`` directory,  unless ``--out_dir_exists_ok`` is given
        - Never overwrites an existing channel (NSLC) in the output SDS directory
        - Prints a summary of the action for each SDS channel at the end of the run
    - ``FIRConverter.apply_SDS()`` only refuses an existing output directory
      if it already contains one of the output channels (it used to refuse
      any channel with the output location code, or no location code)
- Maintenance
    - ``decimate_SDS`` and ``FIR_convert_SDS`` use the same comparison
      (``sds_tools.sds_inventory_comparison()``) to select channels, and list
      the skipped SDS channels that are not in the StationXML file in one
      warning
    - ``FIRConverter.apply_SDS()`` takes an optional ``sds_channels`` (the
      output of ``sds_channel_files()``), so ``FIR_convert_SDS`` scans the
      SDS directory only once

## 2.4.0
- Minor
    - ``FIRConverter`` now handles consecutive data in separate files
        - ``apply()`` takes preceding and following data (``prev_stream``,
          ``next_stream``) and interpolates small gaps or accepts edge
          effects (``gap_handling``)
        - Neighbours offset from the sample grid by up to ``max_misalignment``
          samples (default 0.5, e.g. clock-corrected day files) are treated
          as consecutive
        - ``pad_lengths()`` returns the number of neighbouring samples needed
        - ``output_stage_values()`` and ``convert_response_stage()`` give the
          FIR stage for the converted channels' metadata (minimum phase
          coefficients, no symmetry, zero delay and correction)
        - ``apply_SDS()`` fixed and tested: uses neighbouring day files
          (including across years), writes output files with the new
          location code and skips non-waveform files (e.g. ASCII logs)
        - ``sps`` is now optional in ``from_zeros_file()`` (it is only
          informational), which fixes ``tiskitpy FIR_convert_SDS --zeros_file``
        - ``update_inventory()`` and ``convert_channel()`` add the converted
          channels to an inventory
    - New ``tiskitpy FIR_convert_SDS`` subcommand, with the same interface as
      ``tiskitpy decimate_SDS``: takes both an SDS directory and a StationXML
      file, converts only the channels whose response contains the converter
      FIR, and writes an SDS and StationXML file with the new channels
    - ``FIRConverter.builtin_names()`` lists the built-in conversions; they are
      shown by ``tiskitpy FIR_convert_SDS --help`` and when an unknown
      ``--builtin`` is given
    - ``Decimator.decimate()`` takes neighbouring data (``prev_stream``,
      ``next_stream``) and a decimation ``phase``, so that data decimated in
      separate pieces are identical to data decimated in one piece
    - ``decimate_SDS`` output is continuous across day files (including
      across years)
- Maintenance
    - Fixed a bug in the comment text in compliance output CSV files
    - ``decimate_SDS``: fixed ``tiskitpy decimate_SDS`` subcommand (crashed),
      re-runs into an existing output directory, and decimated channels
      that only change location code being rejected from the inventory
    - Shared SDS and inventory tools in ``util_functions/sds_tools.py`` and
      ``util_functions/inventory_tools.py``

### 2.3.1

No change, just to avoid pip install conflict

## 2.3.0

- Minor
    - Added ``Pressure_Noise_Model()`` function
    - Added ``FIRConverter`` class: converts zero-phase filtered output to its
      equivalent minimum phase form
    - Improvements to ``PeriodicTransient()``, including:
    	    - Automatic filtering of data for the modeling and matching part
    	    - Default calculation of EQ times (using ``TimeSpans.from_eqs``)
    	    - Using filtered data to improve alignment of diracs
    	- `TimeSpans.from_eqs()` now saves QML files in `.time_spans/` directory
- Maintenance
    - Added documentation on ``PeriodicTransient`` class
    - ``Decimator`` verifies that decimates contains only valid integers
    - Added (not uniformly) some plotting parameters:
	    - ``title`` to ``SpectralDensity.plot_coherences()`` and
	      ``ResponseFunctions.plot()``
	    - ``grid`` to `ResponseFunctions.plot()` and ``SpectralDensity.plot()``
    - Normalized order and names of the first three arguments to the
     ``SpectralDensity`` ``.plots()`` and ``.plots_coherences()`` methods 
    - Corrected legend line colors in ``plots_coherences()``

## 2.2.0

- Minor
    - ``ResponseFunctions`` class:
        - Added ``coherence`` property
    - ``Compliance`` class:
        - Added ``coherence`` property 
        - Added  ``coherence`` column to CSV file written by ``write()`` method
- Maintenance
    - ``TimeSpans`` class:
        - Added ``split()``, ``__and__()`` and ``__or__()`` methods
        - Grandfathered ``used_times()`` method, now named ``used_spans()``
    - ``SpectralDensity`` class:
        - Modified ``from_stream()`` to handle streams with data gaps
          (masked arrays or separate Traces with the same seed_id)
    - ``CleanRotator`` and ``DataCleaner`` classes:
        - ``apply()`` methods now return, by default, the same data dtype as
          the input

**post1 and post2**
Debugging of script paths, and debug documentation

### 2.1.2

- Fix error in SpectralDensity class when specifying time_spans (namespace conflict)

### 2.1.1

- Allow ``compliance.write_out()`` to accept ``None`` for p_response and z_response,
  in which case the compliance is assumed to already have been in counts/counts
- SeafloorSynthetic.streams() now puts `-self.water_depth` into the output inventory's
  station and channel elevations
  
## 2.1
- General
	- Closes figures that are not shown
	- Added ``plot_compliance_stack()`` function
- ``CleanRotator`` and ``SeisRotate`` classes:
	- Added optional ``H_over_Z`` parameter to account for inequal Horizontal and Z sensitivites
- ``SpectralDensity`` class:
	- Changed default windowtype from ``prol1pi`` to ``prol4pi``
- ``ResponseFunctions`` class:
	- removed ``to_norm_compliance()`` method (replaced by ``Compliance.from_response_functions()``
	- Added response function units to plots
- ``SeafloorSynthetic`` class:
	- Change default tilt noise parameters to more typical/reasonable values
- ``Compliance`` class:
	- Fixed Path bug
	- Added ``from_seafloor_synthetic`` class method
	- Added ``max_freq()`` static method and use it to limit frequencies by default
	- Added '_compliance' to ``write()`` method output filename
	- Added ``write_counts()`` method
	- Removed ``frf_to_compliance()`` (replaced by ``Compliance.from_from_response_functions()``)

# 2.0

Renamed ``ComplianceNoise`` to ``SeafloorSynthetic``

--------

## 1.1
- Fixed bug in ``ResponseFunctions`` plotting
- Added ``Compliance`` class
- ``ComplianceNoise`` now gives expected outputs
- ``SpectralDensity``: ``plots()`` and ``plot_coherences()`` methods now accept objects without identical seed_ids
- ``EarthModel1D``: Added ``plot()`` and ``calc_ncomp()`` methods

# 1.0

#### Added
-  ``ComplianceNoise`` class and documentation

#### Fixed
    - ``SpectralDensity`` plot overwriting axis labels
    - ``SpectralDensity`` ``remove_eqs=True`` now works

#### Renamed
    - ``DataCleaner.clean_stream()`` to ``DataCleaner.apply()``
    - ``DataCleaner.clean_sdf()`` to ``DataCleaner.apply_to_sdf()``

#### Other major changes
    - TimeSpans.from_eqs() now takes ``time_bounds`` input instead of ``starttime`` and ``endtime``
    - ``SpectralDensity``, ``DataCleaner`` and ``CleanRotate`` classes take ``remove_eqs``
      and ``avoid_spans`` as input and provide an ``avoided_spans`` property.

--------

## 0.1:

combined time series codes that I had in different projects:

- `crawtools`
    - `decimate` 
    - `spectral`

- `rptransient`: All except:
    - `decimate` (used one from `crawtools`)
    - `read_mseed` (changed to independent function

- `wayne_obstools`
    - `fir_corr` => `timeseries`?
    - `Peterson_model`, `plot_PPSD`, `plot_response`, `plot_sensitivity`

## 0.2:

Made sure that all of the equations correspond to equations in Bendat&Piersol
(2010).  Verified that we now get as good of results as the old Matlab code.
Set up testing for the different sub-modules.  Probably changed some
method call parameters.  Created a readthedocs page.

## 0.3:

#### MAJOR

- `SpectralDensity`:
    - Added required argument `window_s` to creator
- Renamed `TransferFunction` properties:
    - `values` to `frf` (frequency response function)
    - `uncert` to `uncertainty`
    - `channels` to `channel_names`
- `TimeSpans`:
    - Now created using `spans` by default
- `DataCleaner`
    - always renames cleaned channels, putting information in the
      location code slot (second from last element in string separated by '.'s)
    - Removed unused `fast_calc` parameter from `clean_sdf()`

#### BUGFIXES

- Changed `SpectralDensity.from_stream()` z_threshold to apply to log10(spectra)
  rather than (spectra) (otherwise, "standard" zthreshold=3 rejects more than
  half of typical data)
- `TransferFunction()`
    - now provides a "frequency response function" (`frf`)
      and a `corrector` (for data cleaning): the two are the same only if
      all noise is on the output channel (see Bendat and Piersol chapter 6)
    - fixed (and simplified) calculation of uncertainty
- `DataCleaner` uses `TransferFunction`'s `corrector` property.
  
#### MINOR

- `SpectralDensity`:
    - Added arguments `ts_starttime` and `ts_endtime` to creator
    - Added ``used()`, `unused()` methods and `window_seconds` property
    - `autospect()` and `.crossspect()` now accept wildcards in channel names
    - Added `channel_name()` method
    - Added `**fig_kw` to `plot_*()` methods
- `TimeSpans`:
    - Added `spans` property
    - Added `invert()` method
    -  `plot()` can include a trace or stream
- Updated documentation
- `DataCleaner`:
    - Created `CleanerString` class to help with channel names

### 0.3.1

Fix `TransferFunction` errorbar plotting bug
    
### 0.3.2
Change `MANIFEST.in` to recursively include subfiles/directories of `decimate/`

### 0.3.3

- `Decimator.decimate()` now returns same data.dtype by default
- `TransferFunction` now accepts wildcards for out_chan names
- Added 'outfile' parameter to `TransferFunction.plot()`
- Added `TransferFunction.put_response()`
    
## 0.4

- Renamed TransferFunction to ResponseFunction, changed internal and method
  names to correspond:

    - .response -> instrument_response
    - .frf -> .value
    - .frf_wrt_counts -> .value_wrt_counts
    - SpectralDensity.channel_response -> SpectralDensity.channel_instrument_response
    - SpectralDensity.put_channel_response -> SpectralDensity.put_channel_instrument_response
    - SpectralDensity.__init__(response=) -> SpectralDensity.__init__(instrument_response)
- Internally renamed `tiskit` to `tiskitpy` 


## 0.4.1
    Rewrote tracking of cleaning steps, a lot of internal work, including
    new classes, but should be invisible when using the command-line codes
    and mostly invisible when using the API.

## 0.5

- Added channel identification by ``tiskitpy_id``, which includes cleaning
  information.
  The ``tiskitpy_id`` for uncleaned data is the ``seed_id``.
- Added class CleanedStream and revised the guts of several classes, including
  renaming ``SpectralDensity.channel_names`` to ``SpectralDensity.ids``.
- CleanRotator class now has a property `variance_reduction` which gives the
  variance reduction obtained during __init__()
- Added `SpectralDensity.plots()` and `.plots_coherences()`, to compare
  multiple `SpectralDensity` objects
  
## 0.5.2

- Fixed bug creating matrix of subplots for autospect
- Fixed bug overwriting axis labels for most plots
- Added ``remove_eqs`` option to SpectralDensity.from_stream()
- Plots of ResponseFunctions only show selected frequencies

## 0.5.3

- Fixed overwriting axis labels for plots_coherences()

