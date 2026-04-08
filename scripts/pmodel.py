import datetime
import os
import signal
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

data_folder = "/Users/william/Downloads/swope_data/20251208/"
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

# ============================================================
# Pointing Model Fitting
# ============================================================
import numpy as np

RAD2ARCSEC = 206264.806  # radians to arcseconds
ARCSEC2RAD = 1.0 / RAD2ARCSEC

# Site latitude in radians
lat_dms = site["latitude"]  # "-29:00:43"
lat_parts = lat_dms.split(":")
lat_deg = float(lat_parts[0]) + float(lat_parts[1]) / 60.0 + float(lat_parts[2]) / 3600.0
if lat_parts[0].startswith("-"):
    lat_deg = float(lat_parts[0]) - float(lat_parts[1]) / 60.0 - float(lat_parts[2]) / 3600.0
lat_rad = np.radians(lat_deg)
coslat = np.cos(lat_rad)
sinlat = np.sin(lat_rad)


def hms_to_rad(hms_str):
    """Convert HH:MM:SS.sss string to radians."""
    parts = hms_str.split(":")
    sign = -1.0 if hms_str.startswith("-") else 1.0
    h = abs(float(parts[0]))
    m = float(parts[1])
    s = float(parts[2])
    hours = h + m / 60.0 + s / 3600.0
    return sign * hours * np.pi / 12.0


def dms_to_rad(dms_str):
    """Convert +/-DD:MM:SS.sss string to radians."""
    parts = dms_str.split(":")
    sign = -1.0 if dms_str.startswith("-") else 1.0
    d = abs(float(parts[0]))
    m = float(parts[1])
    s = float(parts[2])
    deg = d + m / 60.0 + s / 3600.0
    return sign * np.radians(deg)


# Parse CSV
star_ra_list = []
star_dec_list = []
scope_ra_list = []
scope_dec_list = []
lst_list = []

with open(output_fname, "r") as f:
    for line in f:
        line = line.strip()
        if line.startswith("#") or line.startswith("Star"):
            continue
        cols = line.split(",")
        if len(cols) < 6:
            continue
        star_ra_list.append(hms_to_rad(cols[0]))
        star_dec_list.append(dms_to_rad(cols[1]))
        scope_ra_list.append(hms_to_rad(cols[2]))
        scope_dec_list.append(dms_to_rad(cols[3]))
        lst_list.append(hms_to_rad(cols[4]))

star_ra = np.array(star_ra_list)
star_dec = np.array(star_dec_list)
scope_ra = np.array(scope_ra_list)
scope_dec = np.array(scope_dec_list)
lst = np.array(lst_list)

# Compute hour angles
star_ha = lst - star_ra
scope_ha = lst - scope_ra

# Pointing errors (scope - star)
delta_ha = scope_ha - star_ha
delta_dec = scope_dec - star_dec

N = len(star_ra)
print(f"\nPointing model: {N} observations loaded")

# Use star positions as the reference for building design matrix
ha = star_ha
dec = star_dec

# Model terms (ordered): IH, ID, NP, CH, ME, MA, FO, TF, HCES, HCEC, DCES, DCEC, DAF
TERM_NAMES = ["IH", "ID", "NP", "CH", "ME", "MA", "FO", "TF", "HCES", "HCEC", "DCES", "DCEC", "DAF"]
N_TERMS = len(TERM_NAMES)

# Build design matrix: 2N rows (N for HA, N for Dec), N_TERMS columns
#   Rows 0..N-1:   HA equations
#   Rows N..2N-1:  Dec equations
A = np.zeros((2 * N, N_TERMS))

# HA equations (from TPScalc.cpp TPoint method)
#  IH:   1
A[:N, 0] = 1.0
#  NP:   tan(dec)
A[:N, 2] = np.tan(dec)
#  CH:   1/cos(dec)
A[:N, 3] = 1.0 / np.cos(dec)
#  ME:   sin(ha)*tan(dec)
A[:N, 4] = np.sin(ha) * np.tan(dec)
#  MA:   -cos(ha)*tan(dec)
A[:N, 5] = -np.cos(ha) * np.tan(dec)
#  TF:   coslat*sin(ha)/cos(dec)
A[:N, 7] = coslat * np.sin(ha) / np.cos(dec)
#  HCES: sin(ha)
A[:N, 8] = np.sin(ha)
#  HCEC: cos(ha)
A[:N, 9] = np.cos(ha)
#  DAF:  -(coslat*cos(ha) + sinlat*tan(dec))
A[:N, 12] = -(coslat * np.cos(ha) + sinlat * np.tan(dec))

# Dec equations (from TPScalc.cpp TPoint method)
#  ID:   1
A[N:, 1] = 1.0
#  ME:   cos(ha)
A[N:, 4] = np.cos(ha)
#  MA:   sin(ha)
A[N:, 5] = np.sin(ha)
#  FO:   cos(ha)
A[N:, 6] = np.cos(ha)
#  TF:   coslat*cos(ha)*sin(dec) - sinlat*cos(dec)
A[N:, 7] = coslat * np.cos(ha) * np.sin(dec) - sinlat * np.cos(dec)
#  DCES: sin(dec)
A[N:, 10] = np.sin(dec)
#  DCEC: cos(dec)
A[N:, 11] = np.cos(dec)

# Observation vector: delta_ha (first N), delta_dec (last N)
b = np.concatenate([delta_ha, delta_dec])

print(f"Design matrix: {A.shape[0]} equations, {A.shape[1]} unknowns")

# Iterative least-squares with sigma-clipping
SIGMA_CLIP = 3.0
MAX_ITER = 10
mask = np.ones(N, dtype=bool)  # True = included

for iteration in range(MAX_ITER):
    idx = np.where(mask)[0]
    n_used = len(idx)

    # Build masked system: select rows for included stars
    A_masked = np.vstack([A[idx, :], A[N + idx, :]])
    b_masked = np.concatenate([delta_ha[idx], delta_dec[idx]])

    coeffs, _, rank, _ = np.linalg.lstsq(A_masked, b_masked, rcond=None)

    # Compute residuals for ALL stars
    fitted = A @ coeffs
    res_ha = (delta_ha - fitted[:N]) * RAD2ARCSEC
    res_dec = (delta_dec - fitted[N:]) * RAD2ARCSEC
    res_total = np.sqrt(res_ha**2 + res_dec**2)

    # RMS from included stars only
    rms_ha = np.sqrt(np.mean(res_ha[mask]**2))
    rms_dec = np.sqrt(np.mean(res_dec[mask]**2))
    rms_total = np.sqrt(np.mean(res_total[mask]**2))

    # Reject outliers exceeding SIGMA_CLIP * RMS
    new_mask = res_total < SIGMA_CLIP * rms_total
    n_rejected = np.sum(mask & ~new_mask)

    print(f"  Iteration {iteration + 1}: {n_used} stars, RMS={rms_total:.2f}\", rejected {n_rejected}")

    if n_rejected == 0:
        break
    mask = mask & new_mask

n_final = np.sum(mask)
print(f"\nFinal fit: {n_final}/{N} stars used, {N - n_final} rejected")

# Print fitted coefficients in arcseconds
print("\n--- Fitted Pointing Model Coefficients ---")
for name, val in zip(TERM_NAMES, coeffs):
    print(f"  {name:5s} = {val * RAD2ARCSEC:+.4f} arcsec")

print(f"\n--- Residuals (included stars) ---")
print(f"  RMS HA:    {rms_ha:.2f} arcsec")
print(f"  RMS Dec:   {rms_dec:.2f} arcsec")
print(f"  RMS Total: {rms_total:.2f} arcsec")

# Write INI output file matching Swope TCS FlexModel format
# All values in arcseconds (TCS converts to radians on load: val / 3600.0 * DD2R)
ini_fname = "pmodel_flexmodel.ini"

# Map fitted terms to arcsec values
coeffs_arcsec = {name: val * RAD2ARCSEC for name, val in zip(TERM_NAMES, coeffs)}

# INI key order matching Swope.ini
INI_KEYS = ["IH", "ID", "NP", "CH", "ME", "MA", "FO", "TF", "HCES", "HCEC", "DCES", "DCEC", "DAF", "DNP"]

with open(ini_fname, "w") as fini:
    fini.write("[FlexModel]\n")
    for key in INI_KEYS:
        val = coeffs_arcsec.get(key, 0.0)
        if val == 0.0:
            fini.write(f"{key}=0\n")
        else:
            fini.write(f"{key}={val:+.4f}\n")

print(f"\nINI file written to: {ini_fname}")

# Per-star residuals
print(f"\n--- Per-star residuals (arcsec) ---")
print(f"{'#':>3s}  {'res_HA':>10s}  {'res_Dec':>10s}  {'total':>10s}  {'status':>8s}")
for i in range(N):
    total = np.sqrt(res_ha[i]**2 + res_dec[i]**2)
    status = "  " if mask[i] else "REJECTED"
    print(f"{i+1:3d}  {res_ha[i]:+10.2f}  {res_dec[i]:+10.2f}  {total:10.2f}  {status}")
