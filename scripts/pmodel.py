import datetime
import os
import signal
import sys
from chimera_pverify.util.astrometrynet import AstrometryNet, NoSolutionAstrometryNetException
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
from chimera.util.position import Position, Coord
from chimera.core.site import Site

SOLVE_TIMEOUT = 60  # seconds — skip files that take longer than this


class SolveTimeoutException(Exception):
    pass


def _timeout_handler(signum, frame):
    raise SolveTimeoutException("Astrometry solve timed out")

data_folder = sys.argv[1]
output_fname = "pmodel_astrometry_results.csv"

data_path = Path(data_folder)
fits_files = list(data_path.glob("*.fits")) + list(data_path.glob("*.fit"))

site = Site()
site["name"] = "Swope"
site["latitude"] = "-29:00:43"
site["longitude"] = "-70:42:01"
site["altitude"] = 2187

pmhelper_files = []
for fits_file in fits_files:
    with fits.open(fits_file) as hdul:
        header = hdul[0].header
        if "OBJECT" in header and header["OBJECT"] is not None and header["OBJECT"].endswith("_pmhelper"):
            pmhelper_files.append(fits_file)
pmhelper_files.sort()

print(f"Found {len(pmhelper_files)} files with '_pmhelper' in OBJECT keyword")

fout = open(output_fname, "w")
fout.write("Star RA,Star Dec,Scope RA,Scope Dec,LST,Date_Obs,Filename\n")
for f in pmhelper_files:
    print(f"Solving astrometry for file: {f}")
    try:
        # original image — telescope coordinates (CRVAL is the pointing direction,
        # no CRPIX/CD matrix in telescope headers so CRVAL == image center)
        h = fits.getheader(f)
        cx, cy = h["NAXIS1"] / 2.0, h["NAXIS2"] / 2.0
        initial_image_center = Position.from_ra_dec(Coord.from_d(h["CRVAL1"]), Coord.from_d(h["CRVAL2"]))
        date_obs = datetime.datetime.strptime(h["DATE-OBS"], "%Y-%m-%dT%H:%M:%S.%f")
        lst = site.lst(date_obs)
        print(f"Site {site['latitude']}, {site['longitude']}, LST: {lst}")
        st = h["ST"]  # in seconds

        # solved image — astrometry.net WCS at image center
        # Skip re-solving if .solved and .wcs files already exist
        pathname = str(f.parent) + "/"
        basefilename = f.stem
        outfilename = basefilename + "-out"
        solved_file = pathname + outfilename + ".solved"
        wcs_name = pathname + outfilename + ".wcs"

        if os.path.exists(solved_file) and os.path.exists(wcs_name):
            print(f"  Using existing solution: {wcs_name}")
        else:
            old_handler = signal.signal(signal.SIGALRM, _timeout_handler)
            signal.alarm(SOLVE_TIMEOUT)
            try:
                wcs_name = AstrometryNet.solve_field(str(f), find_star_method="sex")
            finally:
                signal.alarm(0)
                signal.signal(signal.SIGALRM, old_handler)
        h_solved = fits.getheader(wcs_name)
        w_solved = WCS(h_solved)
        ra_star, dec_star = w_solved.all_pix2world(cx, cy, 1)
        solved_image_center = Position.from_ra_dec(Coord.from_d(float(ra_star)), Coord.from_d(float(dec_star)))
        print(f"Pointing model: {initial_image_center}, Solved center: {solved_image_center}")
        fout.write(
            f"{str(solved_image_center).replace(' ', ',')},{str(initial_image_center).replace(' ', ',')},{lst},{date_obs},{f}\n"
        )
        print(f"st: {lst}, {Coord.from_h(st/3600).to_hms()}")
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
