Scripts directory
-----------------

Store here the scripts that your plugin will provide. Consider to use the ``chimera-(nameofscript)`` standard.

Don't forget to put your script on ``setup.py`` by adding it on the ``scripts`` context. E. g.:

::

    setup(
        ...
        scripts = ['scripts/chimera-template']
        ...
        )



Pointing-model run (TPoint)
---------------------------

TheSkyX has no scripting API to add TPoint samples (checked against TheSkyX
10.5.0: no TPoint object exists in the script engine, and
``TheSkyXAction.execute("AddPointingSample")`` takes no coordinates), so the
model is built outside and imported. Three stages:

1. ``pmodel_acquire.py`` -- on the observatory machine, against the running
   chimera server (no config change, no restart). Walks an alt/az grid:
   slew, track, expose with ``OBJECT = "pointing model"``, and log chimera's
   position, the RAW TheSkyX ``dRa/dDec`` + beyond-the-pole flag, and the
   LST per frame::

       python pmodel_acquire.py \
           --telescope /TheSkyXTelescope/paramount --camera /QHY600/qhy600m \
           --wheel /FLIFilterWheel/fli --filter R --exptime 5 --n-points 40

   Points sweep the azimuth monotonically to minimise dome travel. An
   interrupted run resumes with ``--resume <its CSV>`` plus the SAME grid
   options: successful points are skipped, failed and unreached ones are
   retaken, new rows append to the same CSV. After stage 2, add
   ``--redo-unsolved solved.csv`` to also retake the points whose frame was
   acquired but did not solve (missing from ``solved.csv``).

2. ``pmodel.py <images_dir> --site lna40 --output solved.csv`` -- offline,
   solves the frames with astrometry.net (needs solve-field + sextractor).

3. ``pmodel_tpoint.py acquire.csv solved.csv -o run.dat`` -- merges both into
   a TPoint observation file (format copied from a TheSkyX export). Import
   in TheSkyX: TPoint Add On > Import Pointing Data, then fit and apply.

``pmodel_fit.py`` fits the same data standalone if you want the terms
without TheSkyX.
