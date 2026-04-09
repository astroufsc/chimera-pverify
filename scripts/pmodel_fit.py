#!/usr/bin/env python
"""
Telescope pointing model fitter.

Reads pointing data from either:
  - TPoint DOS text file (.dat) — TheSkyX export format
  - CSV file — output from pmodel.py astrometry solver

Fits a TPoint-compatible model (IH, ID, NP, CH, ME, MA, FO, TF, HCES, HCEC,
DCES, DCEC, DAF, DNP) via iterative least-squares with sigma-clipping.

Outputs a [FlexModel] INI file compatible with Swope TCS.

Usage:
    python pmodel_fit.py <input_file> [--lat DEG] [--output FILE]
"""
import argparse
import numpy as np

RAD2ARCSEC = 206264.806
ARCSEC2RAD = 1.0 / RAD2ARCSEC

# Model terms matching TPScalc.cpp / pterms.f
TERM_NAMES = ["IH", "ID", "NP", "CH", "ME", "MA", "FO", "TF", "TX",
              "HCES", "HCEC", "DCES", "DCEC", "DAF", "DNP"]
N_TERMS = len(TERM_NAMES)

# INI key order matching Swope.ini
INI_KEYS = ["IH", "ID", "NP", "CH", "ME", "MA", "FO", "TF", "TX",
            "HCES", "HCEC", "DCES", "DCEC", "DAF", "DNP"]


# ── Coordinate conversions ──────────────────────────────────────────

def hms_to_rad(hms_str):
    """Convert HH:MM:SS.sss string (colon-separated) to radians."""
    parts = hms_str.split(":")
    sign = -1.0 if hms_str.startswith("-") else 1.0
    h = abs(float(parts[0]))
    m = float(parts[1])
    s = float(parts[2])
    hours = h + m / 60.0 + s / 3600.0
    return sign * hours * np.pi / 12.0


def dms_to_rad(dms_str):
    """Convert +/-DD:MM:SS.sss string (colon-separated) to radians."""
    parts = dms_str.split(":")
    sign = -1.0 if dms_str.startswith("-") else 1.0
    d = abs(float(parts[0]))
    m = float(parts[1])
    s = float(parts[2])
    deg = d + m / 60.0 + s / 3600.0
    return sign * np.radians(deg)


def sexagesimal_to_val(d, m, s):
    """Convert space-separated sexagesimal (d/h, m, s) to decimal value.
    Handles sign propagation from the first component."""
    sign = -1.0 if d < 0 else 1.0
    return sign * (abs(d) + m / 60.0 + s / 3600.0)


# ── File parsers ─────────────────────────────────────────────────────

def parse_tpoint_dat(filename):
    """Parse TPoint DOS text file format (.dat from TheSkyX).

    Format:
        Line 1: comment (starts with !)
        Line 2: telescope name
        Lines 3-5: directives (:NODA, :EQUAT, :SYNC ...)
        Line 6: site/conditions (lat_d lat_m lat_s year month day ...)
        Lines 7+: star_RA star_Dec scope_RA scope_Dec LST
            - RA in hours (HH MM SS.ssss)
            - Dec in degrees (±DD MM SS.sss)
            - LST in hours (HH MM.mmm)
            - German equatorial mounts encode pier flip as:
              RA += 12h, Dec = sign(Dec)*(180 - |Dec|)

    Returns: star_ra, star_dec, scope_ra, scope_dec, lst (all in radians),
             lat_deg (site latitude in degrees)
    """
    star_ra_list = []
    star_dec_list = []
    scope_ra_list = []
    scope_dec_list = []
    lst_list = []
    lat_deg = None

    with open(filename, "r") as f:
        lines = [line.strip().replace("\r", "") for line in f if line.strip()]

    # Find the site/conditions line (first line that starts with a number or sign)
    data_start = 0
    for i, line in enumerate(lines):
        if line.startswith("!") or line.startswith(":"):
            continue
        # Try to detect if this is the site line or a data line
        # Site line has many fields (lat, date, conditions); data lines have 14-15 fields
        parts = line.split()
        if len(parts) >= 10 and not any(c == ":" for c in line):
            # This is the site/conditions line
            lat_d = float(parts[0])
            lat_m = float(parts[1])
            lat_s = float(parts[2])
            lat_deg = sexagesimal_to_val(lat_d, lat_m, lat_s)
            data_start = i + 1
            break
        elif i > 0 and not line.startswith(":"):
            # Telescope name line — skip
            continue

    # Parse data lines
    for line in lines[data_start:]:
        if line.startswith("!") or line.startswith("#") or line.startswith(":"):
            continue
        parts = line.split()
        if len(parts) < 14:
            continue

        # Star RA (hours) and Dec (degrees)
        star_ra_h = sexagesimal_to_val(float(parts[0]), float(parts[1]), float(parts[2]))
        star_dec_d = sexagesimal_to_val(float(parts[3]), float(parts[4]), float(parts[5]))

        # Scope RA (hours) and Dec (degrees)
        scope_ra_h = sexagesimal_to_val(float(parts[6]), float(parts[7]), float(parts[8]))
        scope_dec_d = sexagesimal_to_val(float(parts[9]), float(parts[10]), float(parts[11]))

        # LST (hours)
        lst_h = float(parts[12]) + float(parts[13]) / 60.0

        # Handle German equatorial pier flip: |Dec| > 90 means flipped
        if abs(scope_dec_d) > 90.0:
            scope_ra_h -= 12.0
            if scope_ra_h < 0:
                scope_ra_h += 24.0
            if scope_dec_d > 0:
                scope_dec_d = 180.0 - scope_dec_d
            else:
                scope_dec_d = -180.0 - scope_dec_d

        star_ra_list.append(star_ra_h * np.pi / 12.0)
        star_dec_list.append(np.radians(star_dec_d))
        scope_ra_list.append(scope_ra_h * np.pi / 12.0)
        scope_dec_list.append(np.radians(scope_dec_d))
        lst_list.append(lst_h * np.pi / 12.0)

    return (np.array(star_ra_list), np.array(star_dec_list),
            np.array(scope_ra_list), np.array(scope_dec_list),
            np.array(lst_list), lat_deg)


def parse_csv(filename):
    """Parse CSV from pmodel.py astrometry solver.

    Format: Star RA,Star Dec,Scope RA,Scope Dec,LST,Date_Obs,Filename
    RA in HH:MM:SS.sss, Dec in ±DD:MM:SS.sss, LST in HH:MM:SS.sss
    Lines starting with # are comments/failures.

    Returns: star_ra, star_dec, scope_ra, scope_dec, lst (all in radians),
             lat_deg (None — must be supplied separately)
    """
    star_ra_list = []
    star_dec_list = []
    scope_ra_list = []
    scope_dec_list = []
    lst_list = []

    with open(filename, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith("#") or line.startswith("Star"):
                continue
            cols = line.split(",")
            if len(cols) < 5:
                continue
            star_ra_list.append(hms_to_rad(cols[0]))
            star_dec_list.append(dms_to_rad(cols[1]))
            scope_ra_list.append(hms_to_rad(cols[2]))
            scope_dec_list.append(dms_to_rad(cols[3]))
            lst_list.append(hms_to_rad(cols[4]))

    return (np.array(star_ra_list), np.array(star_dec_list),
            np.array(scope_ra_list), np.array(scope_dec_list),
            np.array(lst_list), None)


# ── Model fitting ────────────────────────────────────────────────────

def build_design_matrix(ha, dec, coslat, sinlat):
    """Build the TPoint design matrix for N observations.

    Returns A with shape (2N, N_TERMS):
      Rows 0..N-1:   HA equations
      Rows N..2N-1:  Dec equations

    Term definitions from pterms.f / TPScalc.cpp:
      HA:  IH=1, NP=tan(d), CH=1/cos(d), ME=sin(h)tan(d), MA=-cos(h)tan(d),
           TF=cosφ·sin(h)/cos(d), TX=cosφ·sin(h)/(sinEl·cos(d)),
           HCES=sin(h), HCEC=cos(h),
           DAF=-(cosφ·cos(h)+sinφ·tan(d)), DNP=sin(h)·tan(d)
      Dec: ID=1, ME=cos(h), MA=sin(h), FO=cos(h),
           TF=cosφ·cos(h)sin(d)-sinφ·cos(d),
           TX=(cosφ·cos(h)sin(d)-sinφ·cos(d))/sinEl,
           DCES=sin(d), DCEC=cos(d)
      where sinEl = sin(d)sinφ + cos(d)cos(h)cosφ
    """
    N = len(ha)
    A = np.zeros((2 * N, N_TERMS))

    # sin(elevation) for TX term
    sin_el = np.sin(dec) * sinlat + np.cos(dec) * np.cos(ha) * coslat

    # HA equations
    A[:N, 0] = 1.0                                             # IH
    A[:N, 2] = np.tan(dec)                                     # NP
    A[:N, 3] = 1.0 / np.cos(dec)                               # CH
    A[:N, 4] = np.sin(ha) * np.tan(dec)                        # ME
    A[:N, 5] = -np.cos(ha) * np.tan(dec)                       # MA
    A[:N, 7] = coslat * np.sin(ha) / np.cos(dec)               # TF
    A[:N, 8] = coslat * np.sin(ha) / (sin_el * np.cos(dec))    # TX
    A[:N, 9] = np.sin(ha)                                      # HCES
    A[:N, 10] = np.cos(ha)                                     # HCEC
    A[:N, 13] = -(coslat * np.cos(ha) + sinlat * np.tan(dec))  # DAF
    A[:N, 14] = np.sin(ha) * np.tan(dec)                       # DNP

    # Dec equations
    tf_dec = coslat * np.cos(ha) * np.sin(dec) - sinlat * np.cos(dec)
    A[N:, 1] = 1.0                                                        # ID
    A[N:, 4] = np.cos(ha)                                                 # ME
    A[N:, 5] = np.sin(ha)                                                 # MA
    A[N:, 6] = np.cos(ha)                                                 # FO
    A[N:, 7] = tf_dec                                                     # TF
    A[N:, 8] = tf_dec / sin_el                                            # TX
    A[N:, 11] = np.sin(dec)                                               # DCES
    A[N:, 12] = np.cos(dec)                                               # DCEC

    return A


def fit_pointing_model(star_ra, star_dec, scope_ra, scope_dec, lst, lat_rad,
                       sigma_clip=3.0, max_iter=10, terms=None):
    """Fit pointing model via iterative least-squares with sigma-clipping.

    Args:
        terms: list of term names to fit (e.g. ["IH","ID","CH","ME","MA","TX"]).
               If None, all terms in TERM_NAMES are fitted.

    Returns: coeffs (radians, full N_TERMS array with zeros for unfitted terms),
             mask, rms_ha, rms_dec, rms_total, res_ha, res_dec, rank
    """
    coslat = np.cos(lat_rad)
    sinlat = np.sin(lat_rad)

    # Hour angles and pointing errors (TPoint convention: star - scope)
    star_ha = lst - star_ra
    scope_ha = lst - scope_ra
    delta_ha = star_ha - scope_ha
    delta_dec = star_dec - scope_dec

    N = len(star_ra)
    ha = star_ha
    dec = star_dec

    A_full = build_design_matrix(ha, dec, coslat, sinlat)

    # Select columns for requested terms
    if terms is not None:
        term_indices = []
        for t in terms:
            t_upper = t.upper()
            if t_upper not in TERM_NAMES:
                print(f"  WARNING: unknown term '{t_upper}', skipping")
                continue
            term_indices.append(TERM_NAMES.index(t_upper))
        A = A_full[:, term_indices]
        fitted_terms = [TERM_NAMES[i] for i in term_indices]
        print(f"  Fitting {len(fitted_terms)} terms: {', '.join(fitted_terms)}")
    else:
        A = A_full
        term_indices = list(range(N_TERMS))

    # Iterative sigma-clipping
    mask = np.ones(N, dtype=bool)
    coeffs_subset = None
    rank = 0

    for iteration in range(max_iter):
        idx = np.where(mask)[0]
        n_used = len(idx)

        A_masked = np.vstack([A[idx, :], A[N + idx, :]])
        b_masked = np.concatenate([delta_ha[idx], delta_dec[idx]])

        coeffs_subset, _, rank, _ = np.linalg.lstsq(A_masked, b_masked, rcond=None)

        # Residuals for all stars
        fitted = A @ coeffs_subset
        res_ha = (delta_ha - fitted[:N]) * RAD2ARCSEC
        res_dec = (delta_dec - fitted[N:]) * RAD2ARCSEC
        res_total = np.sqrt(res_ha**2 + res_dec**2)

        # RMS from included stars
        rms_ha = np.sqrt(np.mean(res_ha[mask]**2))
        rms_dec = np.sqrt(np.mean(res_dec[mask]**2))
        rms_total = np.sqrt(np.mean(res_total[mask]**2))

        # Reject outliers
        new_mask = res_total < sigma_clip * rms_total
        n_rejected = np.sum(mask & ~new_mask)

        print(f"  Iteration {iteration + 1}: {n_used} stars, RMS={rms_total:.2f}\", rejected {n_rejected}")

        if n_rejected == 0:
            break
        mask = mask & new_mask

    # Expand subset coefficients back into full-size array
    coeffs = np.zeros(N_TERMS)
    for i, idx in enumerate(term_indices):
        coeffs[idx] = coeffs_subset[i]

    return coeffs, mask, rms_ha, rms_dec, rms_total, res_ha, res_dec, rank


def write_ini(coeffs, filename="pmodel_flexmodel.ini"):
    """Write [FlexModel] INI file with coefficients in arcseconds."""
    coeffs_arcsec = {name: val * RAD2ARCSEC for name, val in zip(TERM_NAMES, coeffs)}

    with open(filename, "w") as fini:
        fini.write("[FlexModel]\n")
        for key in INI_KEYS:
            val = coeffs_arcsec.get(key, 0.0)
            if val == 0.0:
                fini.write(f"{key}=0\n")
            else:
                fini.write(f"{key}={val:+.4f}\n")

    print(f"\nINI file written to: {filename}")


def print_results(coeffs, mask, rms_ha, rms_dec, rms_total, res_ha, res_dec, rank):
    """Print fitted coefficients and per-star residuals."""
    N = len(mask)
    n_final = np.sum(mask)

    print(f"\nFinal fit: {n_final}/{N} stars used, {N - n_final} rejected (rank={rank})")

    print("\n--- Fitted Pointing Model Coefficients ---")
    for name, val in zip(TERM_NAMES, coeffs):
        print(f"  {name:5s} = {val * RAD2ARCSEC:+.4f} arcsec")

    print(f"\n--- Residuals (included stars) ---")
    print(f"  RMS HA:    {rms_ha:.2f} arcsec")
    print(f"  RMS Dec:   {rms_dec:.2f} arcsec")
    print(f"  RMS Total: {rms_total:.2f} arcsec")

    print(f"\n--- Per-star residuals (arcsec) ---")
    print(f"{'#':>3s}  {'res_HA':>10s}  {'res_Dec':>10s}  {'total':>10s}  {'status':>8s}")
    for i in range(N):
        total = np.sqrt(res_ha[i]**2 + res_dec[i]**2)
        status = "  " if mask[i] else "REJECTED"
        print(f"{i+1:3d}  {res_ha[i]:+10.2f}  {res_dec[i]:+10.2f}  {total:10.2f}  {status}")


# ── Main ─────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Fit telescope pointing model")
    parser.add_argument("input_file", help="TPoint .dat file or pmodel CSV file")
    parser.add_argument("--lat", type=float, default=None,
                        help="Site latitude in degrees (overrides value from file)")
    parser.add_argument("--output", default="pmodel_flexmodel.ini",
                        help="Output INI filename (default: pmodel_flexmodel.ini)")
    parser.add_argument("--sigma", type=float, default=3.0,
                        help="Sigma-clipping threshold (default: 3.0)")
    parser.add_argument("--terms", type=str, default=None,
                        help="Comma-separated list of terms to fit (e.g. IH,ID,CH,ME,MA,TX)")
    args = parser.parse_args()

    # Detect file format and parse
    fname = args.input_file
    if fname.endswith(".dat"):
        print(f"Reading TPoint file: {fname}")
        star_ra, star_dec, scope_ra, scope_dec, lst, file_lat = parse_tpoint_dat(fname)
    elif fname.endswith(".csv"):
        print(f"Reading CSV file: {fname}")
        star_ra, star_dec, scope_ra, scope_dec, lst, file_lat = parse_csv(fname)
    else:
        # Try TPoint format first, fall back to CSV
        try:
            star_ra, star_dec, scope_ra, scope_dec, lst, file_lat = parse_tpoint_dat(fname)
            print(f"Reading as TPoint file: {fname}")
        except Exception:
            star_ra, star_dec, scope_ra, scope_dec, lst, file_lat = parse_csv(fname)
            print(f"Reading as CSV file: {fname}")

    # Determine latitude
    lat_deg = args.lat if args.lat is not None else file_lat
    if lat_deg is None:
        parser.error("Site latitude required: use --lat or provide a TPoint .dat file with site info")
    lat_rad = np.radians(lat_deg)
    print(f"Site latitude: {lat_deg:.4f}° ({np.degrees(lat_rad):.4f}°)")

    N = len(star_ra)
    print(f"Pointing model: {N} observations loaded")

    # Parse terms list
    terms = None
    if args.terms:
        terms = [t.strip() for t in args.terms.split(",")]

    # Fit
    coeffs, mask, rms_ha, rms_dec, rms_total, res_ha, res_dec, rank = \
        fit_pointing_model(star_ra, star_dec, scope_ra, scope_dec, lst, lat_rad,
                           sigma_clip=args.sigma, terms=terms)

    # Output
    print_results(coeffs, mask, rms_ha, rms_dec, rms_total, res_ha, res_dec, rank)
    write_ini(coeffs, args.output)


if __name__ == "__main__":
    main()
