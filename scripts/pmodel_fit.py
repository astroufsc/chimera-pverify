#!/usr/bin/env python
"""
Telescope pointing model fitter.

Reads pointing data from a CSV file (output from pmodel.py astrometry solver).

Fits a pointing model (IH, ID, NP, CH, ME, MA, FO, TF, HCES, HCEC,
DCES, DCEC, DAF, DNP) via iterative least-squares with sigma-clipping.

Outputs a [FlexModel] INI file compatible with Swope TCS.

Usage:
    python pmodel_fit.py <input_file> [--lat DEG] [--output FILE]
"""
import argparse

import numpy as np

RAD2ARCSEC = 206264.806
ARCSEC2RAD = 1.0 / RAD2ARCSEC

# Model terms
TERM_NAMES = ["IH", "ID", "NP", "CH", "ME", "MA", "FO", "TF", "TX",
              "HCES", "HCEC", "DCES", "DCEC", "DAF", "DNP"]
N_TERMS = len(TERM_NAMES)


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


# ── File parsers ─────────────────────────────────────────────────────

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

    with open(filename) as f:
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
    """Build the pointing model design matrix for N observations.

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
                       sigma_clip=3.0, max_iter=10, terms=None, sequential=False):
    """Fit pointing model via iterative least-squares with sigma-clipping.

    When sequential=True, terms are added one at a time using greedy forward
    selection: at each step the candidate term that most reduces
    the RMS is accepted into the model.  Iteration stops when no remaining term
    produces any improvement.  This avoids the parameter-correlation artefacts
    that arise when all terms are solved simultaneously.

    Args:
        terms: list of term names to fit (e.g. ["IH","ID","CH","ME","MA","TX"]).
               If None, all terms in TERM_NAMES are fitted.

    Returns: coeffs (radians, full N_TERMS array with zeros for unfitted terms),
             mask, rms_ha, rms_dec, rms_total, res_ha, res_dec, rank
    """
    coslat = np.cos(lat_rad)
    sinlat = np.sin(lat_rad)

    # Hour angles and pointing errors (star - scope)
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

    if sequential:
        return _fit_sequential(A_full, delta_ha, delta_dec, term_indices,
                               N, sigma_clip, max_iter)

    # ── Parallel fit: all terms solved simultaneously ─────────────────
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


def _sigma_clip_fit(A_cols, delta_ha, delta_dec, N, mask, sigma_clip, max_iter):
    """Run iterative sigma-clipping least-squares on the given column subset.

    Returns (coeffs_subset, mask, rms_total, res_ha_arcsec, res_dec_arcsec, rank).
    """
    for _ in range(max_iter):
        idx = np.where(mask)[0]
        A_m = np.vstack([A_cols[idx, :], A_cols[N + idx, :]])
        b_m = np.concatenate([delta_ha[idx], delta_dec[idx]])
        c, _, rank, _ = np.linalg.lstsq(A_m, b_m, rcond=None)
        fitted = A_cols @ c
        res_ha = (delta_ha - fitted[:N]) * RAD2ARCSEC
        res_dec = (delta_dec - fitted[N:]) * RAD2ARCSEC
        res_tot = np.sqrt(res_ha**2 + res_dec**2)
        rms = np.sqrt(np.mean(res_tot[mask]**2))
        new_mask = res_tot < sigma_clip * rms
        if not np.any(mask & ~new_mask):
            break
        mask = mask & new_mask
    return c, mask, rms, res_ha, res_dec, rank


def _fit_sequential(A_full, delta_ha, delta_dec, term_indices, N, sigma_clip, max_iter):
    """Greedy forward selection: add the term that most reduces RMS at each step.

    Returns the same tuple as fit_pointing_model.
    """
    mask = np.ones(N, dtype=bool)
    selected = []          # positions within term_indices that have been accepted
    remaining = list(range(len(term_indices)))

    # Baseline RMS with no model
    res_tot0 = np.sqrt(delta_ha**2 + delta_dec**2) * RAD2ARCSEC
    current_rms = np.sqrt(np.mean(res_tot0[mask]**2))
    print(f"  Initial RMS (no model): {current_rms:.2f}\"")

    coeffs_subset = None
    final_res_ha = delta_ha * RAD2ARCSEC
    final_res_dec = delta_dec * RAD2ARCSEC
    rank = 0

    while remaining:
        best_rms = current_rms
        best_k = None
        best_state = None

        for k in remaining:
            trial = selected + [k]
            A_trial = A_full[:, [term_indices[i] for i in trial]]
            c, trial_mask, rms_trial, res_ha_t, res_dec_t, r = _sigma_clip_fit(
                A_trial, delta_ha, delta_dec, N, mask.copy(), sigma_clip, max_iter
            )
            if rms_trial < best_rms:
                best_rms = rms_trial
                best_k = k
                best_state = (c, trial_mask, res_ha_t, res_dec_t, r)

        if best_k is None:
            print(f"  No further improvement; stopping at {len(selected)} term(s)")
            break

        selected.append(best_k)
        remaining.remove(best_k)
        coeffs_subset, mask, final_res_ha, final_res_dec, rank = best_state
        current_rms = best_rms
        name = TERM_NAMES[term_indices[best_k]]
        n_used = int(np.sum(mask))
        print(f"  Step {len(selected):2d}: added {name:5s}, RMS={current_rms:.2f}\", "
              f"{n_used} stars used")

    if not selected:
        # No terms improved the fit — return a zero model
        res_ha = delta_ha * RAD2ARCSEC
        res_dec = delta_dec * RAD2ARCSEC
        rms_ha = np.sqrt(np.mean(res_ha[mask]**2))
        rms_dec = np.sqrt(np.mean(res_dec[mask]**2))
        rms_total = np.sqrt(np.mean(np.sqrt(res_ha**2 + res_dec**2)[mask]**2))
        return np.zeros(N_TERMS), mask, rms_ha, rms_dec, rms_total, res_ha, res_dec, 0

    rms_ha = np.sqrt(np.mean(final_res_ha[mask]**2))
    rms_dec = np.sqrt(np.mean(final_res_dec[mask]**2))
    rms_total = np.sqrt(np.mean(np.sqrt(final_res_ha**2 + final_res_dec**2)[mask]**2))

    coeffs = np.zeros(N_TERMS)
    for i, k in enumerate(selected):
        coeffs[term_indices[k]] = coeffs_subset[i]

    return coeffs, mask, rms_ha, rms_dec, rms_total, final_res_ha, final_res_dec, rank


def write_ini(coeffs, filename="pmodel_flexmodel.ini"):
    """Write [FlexModel] INI file with coefficients in arcseconds."""
    coeffs_arcsec = {name: val * RAD2ARCSEC for name, val in zip(TERM_NAMES, coeffs)}

    with open(filename, "w") as fini:
        fini.write("[FlexModel]\n")
        for key in TERM_NAMES:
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

    print("\n--- Residuals (included stars) ---")
    print(f"  RMS HA:    {rms_ha:.2f} arcsec")
    print(f"  RMS Dec:   {rms_dec:.2f} arcsec")
    print(f"  RMS Total: {rms_total:.2f} arcsec")

    print("\n--- Per-star residuals (arcsec) ---")
    print(f"{'#':>3s}  {'res_HA':>10s}  {'res_Dec':>10s}  {'total':>10s}  {'status':>8s}")
    for i in range(N):
        total = np.sqrt(res_ha[i]**2 + res_dec[i]**2)
        status = "  " if mask[i] else "REJECTED"
        print(f"{i+1:3d}  {res_ha[i]:+10.2f}  {res_dec[i]:+10.2f}  {total:10.2f}  {status}")


# ── Main ─────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Fit telescope pointing model")
    parser.add_argument("input_file", help="Pointing data CSV file")
    parser.add_argument("--lat", type=float, default=None,
                        help="Site latitude in degrees (overrides value from file)")
    parser.add_argument("--output", default="pmodel_flexmodel.ini",
                        help="Output INI filename (default: pmodel_flexmodel.ini)")
    parser.add_argument("--sigma", type=float, default=3.0,
                        help="Sigma-clipping threshold (default: 3.0)")
    parser.add_argument("--terms", type=str, default=None,
                        help="Comma-separated list of terms to fit (e.g. IH,ID,CH,ME,MA,TX)")
    parser.add_argument("--sequential", action="store_true", default=False,
                        help="Fit terms sequentially via greedy forward selection")
    args = parser.parse_args()

    # Parse input file
    fname = args.input_file
    print(f"Reading CSV file: {fname}")
    star_ra, star_dec, scope_ra, scope_dec, lst, file_lat = parse_csv(fname)

    # Determine latitude
    lat_deg = args.lat if args.lat is not None else file_lat
    if lat_deg is None:
        parser.error("Site latitude required: use --lat")
    lat_rad = np.radians(lat_deg)
    print(f"Site latitude: {lat_deg:.4f}° ({np.degrees(lat_rad):.4f}°)")

    N = len(star_ra)
    print(f"Pointing model: {N} observations loaded")

    # Parse terms list
    terms = None
    if args.terms:
        terms = [t.strip() for t in args.terms.split(",")]

    # Fit
    if args.sequential:
        print("Fitting mode: sequential (greedy forward selection)")
    else:
        print("Fitting mode: parallel (all terms simultaneously)")

    coeffs, mask, rms_ha, rms_dec, rms_total, res_ha, res_dec, rank = \
        fit_pointing_model(star_ra, star_dec, scope_ra, scope_dec, lst, lat_rad,
                           sigma_clip=args.sigma, terms=terms, sequential=args.sequential)

    # Output
    print_results(coeffs, mask, rms_ha, rms_dec, rms_total, res_ha, res_dec, rank)
    write_ini(coeffs, args.output)


if __name__ == "__main__":
    main()
