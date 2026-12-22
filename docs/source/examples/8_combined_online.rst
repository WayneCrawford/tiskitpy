.. _tiskitpy.combined_online_example:

======================================
Combining classes, online data example
======================================

.. code-block:: python

    from pathlib import Path
    import fnmatch

    import numpy as np
    from obspy.clients.fdsn import Client
    from obspy.core import UTCDateTime
    from obspy.core.stream import read
    from obspy.core.inventory import read_inventory
    from matplotlib import pyplot as plt

    from tiskitpy import Decimator, CleanRotator, SpectralDensity, DataCleaner

    client_address = 'IRIS'
    net = 'Z5'
    sta = 'BB650'  # Trillium T240. 100 sps
    loc = '*'
    cha = 'HH*,HDH'
    starttime = UTCDateTime('2014-01-01T') 
    endtime = UTCDateTime('2014-01-02T')

    # READ WAVEFORM DATA ONLINE
    fname=f'data/{net}.{sta}.{starttime.strftime("%Y%m%d")}'
    client = Client(client_address)
    if Path(fname).is_file():   # IF YOU'VE ALREADY DOWNLOADED, DON'T DOWNLOAD AGAIN
        print(f'reading data from file "{fname}"')
        stream = read(fname, "MSEED")
    else:
        print('reading data from FDSN server (should take a long time...)')
        stream = client.get_waveforms(network=net, station=sta, channel=cha,
                                      location=loc, starttime=starttime,
                                      endtime=endtime)
        Path(fname).parent.mkdir(exist_ok=True)
        stream.write(fname, "MSEED")  # COMMENT OUT ONCE YOU'VE READ FROM FDSN!!!!!

    # READ INVENTORY ONLINE
    fname=f'data/{net}.{sta}.{starttime.strftime("%Y%m%d")}.station.xml'    
    if Path(fname).is_file():  # IF YOU'VE ALREADY DOWNLOADED, DON'T DOWNLOAD AGAIN
        print(f'reading inventory from file "{fname}"')
        inv = read_inventory(fname, "STATIONXML")
    else:
        print('reading inventory from FDSN server (could take a long time...)')
        inv = client.get_stations(starttime=starttime, endtime=endtime,
                              network=net, station=sta, channel='*', location='*',
                              level='response')
        Path(fname).parent.mkdir(exist_ok=True)
        inv.write(fname, "STATIONXML")

    # DECIMATE DATA DOWN TO 1 Hz
    decim = Decimator([5, 5, 4])
    stream_decim = decim.decimate(stream)
    inv_decim = decim.update_inventory(inv, stream)
  
.. code-block:: console

    [INFO] Decimating data from 100 to 1 Hz (100x)... 
    [INFO] Took 0.6 seconds
    [INFO] Decimating data from 100 to 1 Hz (100x)... 
    [INFO] Took 0.5 seconds
    [INFO] Decimating data from 100 to 1 Hz (100x)... 
    [INFO] Took 0.5 seconds
    [INFO] Decimating data from 100 to 1 Hz (100x)... 
    [INFO] Took 0.5 seconds
    [INFO] New data has [86401, 86401, 86401, 86401] samples
     WARNING: FIR normalized: sum[coef]=9.767192E-01;     
    [INFO] channel modified from Z5.BB650..HDH (100 sps) to Z5.BB650..LDH (1 sps)
     WARNING: FIR normalized: sum[coef]=9.767192E-01;     
    [INFO] channel modified from Z5.BB650..HH1 (100 sps) to Z5.BB650..LH1 (1 sps)
     WARNING: FIR normalized: sum[coef]=9.767192E-01;     
    [INFO] channel modified from Z5.BB650..HH2 (100 sps) to Z5.BB650..LH2 (1 sps)
     WARNING: FIR normalized: sum[coef]=9.767192E-01;     
    [INFO] channel modified from Z5.BB650..HHZ (100 sps) to Z5.BB650..LHZ (1 sps)

This one-day dataset has a few noisy windows that the default ``z_threshold=3``
does not reject. They hide the effect of the cleaning between about 0.01 and
0.05 Hz, so we use ``z_threshold=2`` for all of the spectra and for the data
cleaner.

.. code-block:: python

    # CALCULATE THE ORIGINAL SPECTRAL DENSITY
    # z_threshold=2 rejects noisy windows that the default (3) keeps for this data
    sd_orig = SpectralDensity.from_stream(stream_decim, inv=inv_decim,
                                          z_threshold=2)

.. code-block:: console

    [INFO] z_threshold=2, rejected 59% of windows (140/239)

.. code-block:: python

    # USE SIMPLE ROTATION TO REDUCE VERTICAL CHANNEL NOISE
    rotator = CleanRotator(stream_decim)
    rot_stream = rotator.apply(stream_decim)
    sd_rot = SpectralDensity.from_stream(rot_stream, inv=inv_decim, z_threshold=2)

.. code-block:: console

    [INFO] Didn't find local EQ file '.time_spans/20140101-20140102_MM5.85_eqcat.qml', reading from USGS online catalog...
    [INFO] Done
    [INFO] writing catalog to ".time_spans/20140101-20140102_MM5.85_eqcat.qml"
    [INFO] CleanRotator: angle, azimuth, var_red =  0.12,  241.5, 0.97
    [INFO] z_threshold=2, rejected 11% of windows (26/239)

.. code-block:: python

    # USE TRANSFER FUNCTION BASED DATA CLEANER TO REDUCE VERTICAL CHANNEL NOISE
    dc = DataCleaner(rot_stream, ['*1', '*2', '*H'], z_threshold=2)
    # first clean the stream, then calculate the spectral density
    rot_stream_dc = dc.apply(rot_stream)
    sd_rot_dc = SpectralDensity.from_stream(rot_stream_dc, inv=inv_decim,
                                            z_threshold=2)
    # directly calculate the spectral density, with the datacleaner as input
    sd_rot_sddc = dc.apply_to_streams_sdf(rot_stream, inv=inv_decim, z_threshold=2)

.. code-block:: console

     WARNING: FIR normalized: sum[coef]=9.767192E-01;
     .
     .
     .
    [INFO] z_threshold=2, rejected 11% of windows (26/239)

.. code-block:: python

    # PLOT THE RESULTS
    SpectralDensity.plots(
        (sd_orig, sd_rot, sd_rot_dc, sd_rot_sddc),
        channel='LHZ')

.. image:: images/8_Combined_Online.png
   :width: 564

.. code-block:: python

    # PLOT THE RESULTS WITH CUSTOM LABELS
    SpectralDensity.plots(
        (sd_orig, sd_rot, sd_rot_dc, sd_rot_sddc),
        labels=('original', 'rotated', 'rot + clean', 'rot+clean(sd)'),
        channel='LHZ')

.. image:: images/8_Combined_Online_labels.png
   :width: 564
   