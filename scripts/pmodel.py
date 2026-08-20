import argparse
import datetime
import os
import signal
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS
from chimera.core.site import Site
from chimera.util.position import Coord, Position

from chimera_pverify.util.astrometrynet import (
    AstrometryNet,
    NoSolutionAstrometryNetException,
)

SOLVE_TIMEOUT = 240  # seconds — skip files that take longer than this
MAX_SOLVE_ATTEMPTS = 2  # bounded tries per frame across watch-loop passes


class SolveTimeoutException(Exception):
    pass


def _timeout_handler(signum, frame):
    raise SolveTimeoutException("Astrometry solve timed out")


SITES = {
    "swope": {
        "name": "Swope",
        "latitude": "-29:00:43",
        "longitude": "-70:42:01",
        "altitude": 2187,
    },
    "lna40": {
        "name": "LNA",
        "latitude": "-22:32:04",
        "longitude": "-45:34:57",
        "altitude": 1864,
    },
}

# arcsec/pixel bounds passed to solve-field; a known plate scale turns a
# minutes-long blind scale search into a sub-second solve.
SITE_SCALES = {
    "lna40": (0.24, 0.29),  # measured 0.265"/px
}

parser = argparse.ArgumentParser(description="Solve astrometry for pmhelper FITS files")
parser.add_argument("data_folder")
parser.add_argument(
    "--crop-y",
    nargs=2,
    type=int,
    metavar=("START", "LENGTH"),
    default=None,
    help="Crop image to y in [START, START+LENGTH] before solving (e.g. --crop-y 904 240)",
)
parser.add_argument(
    "--site",
    choices=sorted(SITES),
    default="swope",
    help="observatory the frames came from (sets lat/long/alt for the LST)",
)
parser.add_argument(
    "--output",
    default="pmodel_astrometry_results.csv",
    help="output CSV path",
)
parser.add_argument(
    "--astrometry-config",
    default=None,
    help="astrometry.net config file with the index paths (solve-field "
    "--config); also honoured via the ASTROMETRY_CONFIG environment variable",
)
parser.add_argument(
    "--scale",
    nargs=2,
    type=float,
    metavar=("LOW", "HIGH"),
    default=None,
    help="plate scale bounds in arcsec/pixel (default: per-site value)",
)
parser.add_argument(
    "--cpu-limit",
    type=float,
    default=60.0,
    help="solve-field --cpulimit per frame, seconds",
)
args = parser.parse_args()

scale = args.scale or SITE_SCALES.get(args.site)

data_folder = args.data_folder
crop_y = args.crop_y
output_fname = args.output
update_header_crval = True

data_path = Path(data_folder)
fits_files = list(data_path.glob("*.fits")) + list(data_path.glob("*.fit"))

site = Site()
for key, value in SITES[args.site].items():
    site[key] = value

pmhelper_files = []
for fits_file in fits_files:
    try:
        with fits.open(fits_file) as hdul:
            header = hdul[0].header
    except Exception:
        # the camera may still be writing this one; next pass gets it
        print(f"Skipping unreadable (in progress?) file: {fits_file}")
        continue
    if (
        "OBJECT" in header
        and header["OBJECT"] is not None
        and (
            header["OBJECT"].endswith("_pmhelper")
            or "pointing model" in header["OBJECT"]
        )
    ):
        pmhelper_files.append(fits_file)
pmhelper_files.sort()

print(f"Found {len(pmhelper_files)} files with '_pmhelper' in OBJECT keyword")

# write to a temp file and rename at the end, so a watch loop never exposes a
# half-written CSV; the pid suffix keeps concurrent runs off each other's inode
tmp_fname = f"{output_fname}.tmp.{os.getpid()}"
fout = open(tmp_fname, "w")
fout.write("Star RA,Star Dec,Scope RA,Scope Dec,LST,Date_Obs,Filename\n")
for f in pmhelper_files:
    print(f"Solving astrometry for file: {f}")
    try:
        # original image — telescope coordinates (CRVAL is the pointing direction,
        # no CRPIX/CD matrix in telescope headers so CRVAL == image center)
        h = fits.getheader(f)
        cx, cy = h["NAXIS1"] / 2.0, h["NAXIS2"] / 2.0
        if "CRVAL1" in h:
            initial_image_center = Position.from_ra_dec(
                Coord.from_d(h["CRVAL1"]), Coord.from_d(h["CRVAL2"])
            )
        else:
            initial_image_center = Position.from_ra_dec(
                Coord.from_d(h["RA-D"]), Coord.from_d(h["DEC-D"])
            )
            if update_header_crval:
                h["CRVAL1"] = h["RA-D"]
                h["CRVAL2"] = h["DEC-D"]
                with fits.open(f, mode="update") as hdul:
                    hdul[0].header = h
        kw = "DATE-OBS" if "DATE-OBS" in h else "DATE"
        if "." in h[kw]:
            date_obs = datetime.datetime.strptime(h[kw], "%Y-%m-%dT%H:%M:%S.%f")
        else:
            date_obs = datetime.datetime.strptime(h[kw], "%Y-%m-%dT%H:%M:%S")
        lst = site.lst(date_obs)
        print(f"Site {site['latitude']}, {site['longitude']}, LST: {lst}")
        # st = h["ST"]  # in seconds

        # solved image — astrometry.net WCS at image center
        # Skip re-solving if .solved and .wcs files already exist
        pathname = str(f.parent) + "/"
        basefilename = f.stem
        if crop_y is not None:
            y_start, y_length = crop_y
            solve_basename = f"{basefilename}-cropy{y_start}-{y_length}"
            solve_input = pathname + solve_basename + ".fits"
            with fits.open(f) as hdul_orig:
                data_crop = hdul_orig[0].data[y_start : y_start + y_length, :]
                hdr_crop = hdul_orig[0].header.copy()
                if "CRPIX2" in hdr_crop:
                    hdr_crop["CRPIX2"] = hdr_crop["CRPIX2"] - y_start
                fits.writeto(solve_input, data_crop, hdr_crop, overwrite=True)
            cy_for_wcs = cy - y_start
        else:
            solve_basename = basefilename
            solve_input = str(f)
            cy_for_wcs = cy
        outfilename = solve_basename + "-out"
        solved_file = pathname + outfilename + ".solved"
        wcs_name = pathname + outfilename + ".wcs"

        failed_marker = pathname + outfilename + ".failed"

        if os.path.exists(solved_file) and os.path.exists(wcs_name):
            print(f"  Using existing solution: {wcs_name}")
        else:
            # bound the retries so a watch loop stops burning a full cpu_limit
            # per pass on an unsolvable field (delete the .failed marker to retry)
            attempts = 0
            if os.path.exists(failed_marker):
                with open(failed_marker) as fm:
                    attempts = int(fm.read().strip() or 0)
            if attempts >= MAX_SOLVE_ATTEMPTS:
                print(f"  Skipping after {attempts} failed attempts: {f}")
                fout.write(f"# {f}: unsolved after {attempts} attempts\n")
                continue
            old_handler = signal.signal(signal.SIGALRM, _timeout_handler)
            signal.alarm(SOLVE_TIMEOUT)
            try:
                wcs_name = AstrometryNet.solve_field(
                    solve_input,
                    find_star_method="sex",
                    config=args.astrometry_config,
                    scale_low=scale[0] if scale else None,
                    scale_high=scale[1] if scale else None,
                    cpu_limit=args.cpu_limit,
                )
            except NoSolutionAstrometryNetException:
                with open(failed_marker, "w") as fm:
                    fm.write(str(attempts + 1))
                raise
            finally:
                signal.alarm(0)
                signal.signal(signal.SIGALRM, old_handler)
        h_solved = fits.getheader(wcs_name)
        w_solved = WCS(h_solved)
        ra_star, dec_star = w_solved.all_pix2world(cx, cy_for_wcs, 1)
        solved_image_center = Position.from_ra_dec(
            Coord.from_d(float(ra_star)), Coord.from_d(float(dec_star))
        )
        print(
            f"Pointing model: {initial_image_center}, Solved center: {solved_image_center}"
        )
        fout.write(
            f"{str(solved_image_center).replace(' ', ',')},{str(initial_image_center).replace(' ', ',')},{lst},{date_obs},{f}\n"
        )
        # print(f"st: {lst}, {Coord.from_h(st/3600).to_hms()}")
        fout.flush()
        print(f"Successfully solved astrometry for {f}")
    except NoSolutionAstrometryNetException:
        print(f"No solution found for {f}")
        fout.write(f"# {f}: No solution found\n")
    except SolveTimeoutException:
        print(f"Solve timed out after {SOLVE_TIMEOUT}s for {f}, skipping")
        fout.write(f"# {f}: Solve timed out\n")
    except Exception as e:
        print(f"Error solving astrometry for {f}: {e}")
    # break  # --- REMOVE THIS LINE TO PROCESS ALL FILES ---

fout.close()
os.replace(tmp_fname, output_fname)
print(f"Wrote {output_fname}")
