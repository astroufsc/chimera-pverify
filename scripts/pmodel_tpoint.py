#!/usr/bin/env python
# SPDX-License-Identifier: MIT
# SPDX-FileCopyrightText: 2006-present William Schoenell <wschoenell@gmail.com>
"""Merge a pmodel acquisition log with pmodel.py's astrometry results into a
TPoint observation file TheSkyX can import.

Format copied from a TheSkyX-exported run:

    !TheSky Version 10.5.0 Build 14036 (64 bit)
    Paramount ME
    :NODA
    :EQUAT
    -22 32 04 2025 8 22 10.00 1000.00 1864.00  0.50 0.5500 0.0065
    00 44 53.5200 -17 50 33.300 12 45 07.4300 -162 09 56.600  23 33.550

Header line: latitude (d m s), UT date (y m d), temperature (C), pressure
(mb), elevation (m), relative humidity, wavelength (um), lapse rate (K/m) --
TPoint uses the met data for REFRACTION only.

Data columns: star RA/Dec in the APPARENT PLACE OF DATE (true equator and
equinox at the moment of the exposure), then the RAW mount RA/Dec (epoch of
date, through-the-pole encoded as TheSkyX reports it), then LST as
"HH MM.MMM". Both position columns must be in the same of-date frame -- star
columns written in J2000 bias the fit by the epoch offset, which varies
across the sky, so samples get rejected as outliers.

The astrometry.net solve is ICRS (~J2000); it is converted here with astropy
to TETE at each frame's DATE-OBS. TETE matches TheSkyX's own of-date frame to
~0.1"; pyephem does not (no nutation or aberration).
"""

import argparse
import csv
import math
import os
import sys
from datetime import datetime

import astropy.units as u
from astropy.coordinates import TETE, SkyCoord
from astropy.time import Time
from astropy.utils.iers import conf as iers_conf

# never stall or fail a merge on IERS earth-rotation data availability;
# stale tables cost well under 0.1" here
iers_conf.auto_download = False
iers_conf.auto_max_age = None


def hms(hours):
    hours = hours % 24.0
    h = int(hours)
    m = int((hours - h) * 60)
    s = (hours - h - m / 60.0) * 3600.0
    if s >= 59.99995:  # carry so we never print "60.0000"
        s = 0.0
        m += 1
        if m == 60:
            m = 0
            h = (h + 1) % 24
    return f"{h:02d} {m:02d} {s:07.4f}"


def dms(deg):
    sign = "-" if deg < 0 else "+"
    deg = abs(deg)
    d = int(deg)
    m = int((deg - d) * 60)
    s = (deg - d - m / 60.0) * 3600.0
    if s >= 59.9995:
        s = 0.0
        m += 1
        if m == 60:
            m = 0
            d += 1
    return f"{sign}{d:02d} {m:02d} {s:06.3f}"


def lst_col(hours):
    hours = hours % 24.0
    h = int(hours)
    m = (hours - h) * 60.0
    if m >= 59.9995:
        m = 0.0
        h = (h + 1) % 24
    return f"{h:02d} {m:06.3f}"


def parse_coord(text):
    """pmodel.py writes Coord strings like +12:34:56.789 or -45:06:07.8."""
    text = text.strip()
    sign = -1.0 if text.startswith("-") else 1.0
    parts = text.lstrip("+-").split(":")
    value = abs(float(parts[0])) + float(parts[1]) / 60.0 + float(parts[2]) / 3600.0
    return sign * value


def main():
    parser = argparse.ArgumentParser(
        description="Build a TPoint .dat from acquisition + astrometry CSVs"
    )
    parser.add_argument("acquire_csv", help="CSV written by pmodel_acquire.py")
    parser.add_argument("astrometry_csv", help="CSV written by pmodel.py")
    parser.add_argument("-o", "--output", default="pmodel_tpoint.dat")
    parser.add_argument("--mount", default="Paramount ME")
    parser.add_argument("--latitude", default="-22 32 04", help='"d m s"')
    parser.add_argument("--elevation", type=float, default=1864.0, help="m")
    parser.add_argument("--temperature", type=float, default=10.0, help="C")
    parser.add_argument("--pressure", type=float, default=1000.0, help="mb")
    parser.add_argument("--humidity", type=float, default=0.50)
    parser.add_argument("--wavelength", type=float, default=0.5500, help="um")
    parser.add_argument("--lapse-rate", type=float, default=0.0065, help="K/m")
    args = parser.parse_args()

    # Acquisition rows keyed by image basename; only rows that exposed and
    # carry a raw TheSkyX read are usable.
    acquire = {}
    date_first = None
    with open(args.acquire_csv) as f:
        for row in csv.DictReader(f):
            if not row.get("image") or not row.get("skyx_ra_raw"):
                continue
            # expose() may hand back several URLs for one frame (file:// and
            # http://, comma-joined in the CSV); key on the .fits one.
            candidates = [u for u in row["image"].split(",") if ".fits" in u]
            if not candidates:
                continue
            key = os.path.splitext(os.path.basename(candidates[0]))[0]
            acquire[key] = row
            if date_first is None and row.get("date_obs_utc"):
                date_first = datetime.fromisoformat(row["date_obs_utc"])

    if not acquire:
        sys.exit("no usable rows (image + skyx raw read) in the acquisition CSV")

    lines = []
    n_unmatched = 0
    with open(args.astrometry_csv) as f:
        for row in csv.DictReader(f):
            filename = row.get("Filename", "")
            if not filename:
                continue
            key = os.path.splitext(os.path.basename(filename))[0]
            acq = acquire.get(key)
            if acq is None:
                n_unmatched += 1
                continue
            star_ra_h = parse_coord(row["Star RA"])
            star_dec_d = parse_coord(row["Star Dec"])
            # solved position is ICRS/J2000; TPoint wants apparent of date
            date_obs = datetime.fromisoformat(acq["date_obs_utc"])
            apparent = SkyCoord(
                ra=star_ra_h * 15 * u.deg, dec=star_dec_d * u.deg, frame="icrs"
            ).transform_to(TETE(obstime=Time(date_obs.replace(tzinfo=None))))
            star_ra_h = apparent.ra.deg / 15.0
            star_dec_d = apparent.dec.deg
            scope_ra_h = float(acq["skyx_ra_raw"])
            scope_dec_d = float(acq["skyx_dec_raw"])
            # TheSkyX's dRa/dDec is always in the normal range; TPoint wants
            # beyond-the-pole samples through-the-pole encoded (RA + 12h,
            # dec reflected past the pole), as in the example.dat rows with
            # |dec| > 90.
            if int(acq.get("skyx_beyond_pole") or 0):
                scope_ra_h = (scope_ra_h + 12.0) % 24.0
                scope_dec_d = math.copysign(180.0 - abs(scope_dec_d), scope_dec_d)
            lst_h = float(acq["lst_h"])
            lines.append(
                f"{hms(star_ra_h)} {dms(star_dec_d)} "
                f"{hms(scope_ra_h)} {dms(scope_dec_d)}  {lst_col(lst_h)} "
            )

    if not lines:
        sys.exit("no solved frames matched the acquisition log")

    date_first = date_first or datetime.utcnow()
    with open(args.output, "w") as f:
        f.write("!chimera-pverify pmodel_tpoint.py\n")
        f.write(f"{args.mount}\n")
        f.write(":NODA\n")
        f.write(":EQUAT\n")
        f.write(
            f"{args.latitude} {date_first.year} {date_first.month} "
            f"{date_first.day} {args.temperature:.2f} {args.pressure:.2f} "
            f"{args.elevation:.2f}  {args.humidity:.2f} "
            f"{args.wavelength:.4f} {args.lapse_rate:.4f}\n"
        )
        f.write("\n".join(lines) + "\n")

    print(f"{len(lines)} samples -> {args.output}")
    if n_unmatched:
        print(f"({n_unmatched} solved frames had no acquisition row; skipped)")
    print("Import in TheSkyX: TPoint Add On > (gear) > Import Pointing Data.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
