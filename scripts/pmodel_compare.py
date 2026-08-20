#!/usr/bin/env python
"""
Compare pmodel_fit.py results against the current Swope.ini pointing model.

Runs pmodel_fit on the Swope astrometry CSV and compares the fitted
coefficients against the operational model in Swope.ini.

Usage:
    python pmodel_compare.py
"""

import configparser
import os
import subprocess
import sys
import tempfile

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
PMODEL_FIT = os.path.join(SCRIPTS_DIR, "pmodel_fit.py")

# Terms available in pmodel_fit.py
TERM_NAMES_SET = {
    "IH",
    "ID",
    "NP",
    "CH",
    "ME",
    "MA",
    "FO",
    "TF",
    "TX",
    "HCES",
    "HCEC",
    "DCES",
    "DCEC",
    "DAF",
    "DNP",
}

# ── Reference data ───────────────────────────────────────────────────

# Swope astrometry CSV and reference INI
SWOPE_CSV = os.path.join(SCRIPTS_DIR, "pmodel_astrometry_results.csv")
SWOPE_INI = "/Users/william/workspace/lco-software/Swope-TCS/Swope.ini"
SWOPE_LAT = -29.01194  # Swope telescope latitude in degrees


def parse_ini_flexmodel(ini_path):
    """Read [FlexModel] section from an INI file into a dict of floats."""
    config = configparser.ConfigParser()
    config.read(ini_path)
    coeffs = {}
    if "FlexModel" in config:
        for key, val in config["FlexModel"].items():
            coeffs[key.upper()] = float(val)
    return coeffs


def run_pmodel_fit(input_file, lat=None, terms=None):
    """Run pmodel_fit.py and return parsed coefficients from the output INI."""
    with tempfile.NamedTemporaryFile(suffix=".ini", delete=False) as tmp:
        tmp_ini = tmp.name

    cmd = [sys.executable, PMODEL_FIT, input_file, "--output", tmp_ini]
    if lat is not None:
        cmd += ["--lat", str(lat)]
    if terms is not None:
        cmd += ["--terms", ",".join(terms)]

    # cmd += ["--sequential"]

    result = subprocess.run(cmd, capture_output=True, text=True)

    # Extract RMS from stdout
    rms_total = None
    n_stars = None
    n_used = None
    for line in result.stdout.splitlines():
        if "RMS Total:" in line:
            rms_total = float(line.split("RMS Total:")[1].strip().split()[0])
        if "Final fit:" in line:
            parts = line.split("Final fit:")[1].strip()
            n_used = int(parts.split("/")[0])
            n_stars = int(parts.split("/")[1].split()[0])

    coeffs = parse_ini_flexmodel(tmp_ini)
    os.unlink(tmp_ini)

    return coeffs, rms_total, n_used, n_stars, result.stdout


def print_comparison(title, fit_coeffs, ref_coeffs, ref_label="Reference"):
    """Print a side-by-side comparison table."""
    all_terms = []
    seen = set()
    for k in list(ref_coeffs.keys()) + list(fit_coeffs.keys()):
        if k not in seen:
            all_terms.append(k)
            seen.add(k)

    print(f"\n{'=' * 70}")
    print(f"  {title}")
    print(f"{'=' * 70}")
    print(
        f"  {'Term':>6s}  {ref_label:>12s}  {'pmodel_fit':>12s}  {'Diff':>12s}  {'Notes'}"
    )
    print(f"  {'─' * 6}  {'─' * 12}  {'─' * 12}  {'─' * 12}  {'─' * 15}")

    for term in all_terms:
        ref_val = ref_coeffs.get(term, None)
        fit_val = fit_coeffs.get(term, None)

        ref_str = f"{ref_val:+.2f}" if ref_val is not None else "—"
        fit_str = f"{fit_val:+.2f}" if fit_val is not None else "—"

        if ref_val is not None and fit_val is not None:
            diff = fit_val - ref_val
            diff_str = f"{diff:+.2f}"
            # Annotate large differences
            if abs(ref_val) > 1 and abs(diff) > abs(ref_val):
                note = "LARGE"
            elif abs(diff) < 30:
                note = "ok"
            elif abs(diff) < 100:
                note = "~"
            else:
                note = "LARGE"
        elif ref_val is not None and fit_val is None:
            diff_str = "—"
            note = "not fitted"
        elif fit_val is not None and ref_val is None:
            diff_str = "—"
            note = "extra term"
        else:
            diff_str = "—"
            note = ""

        # Skip terms that are zero in both
        if (ref_val is None or ref_val == 0) and (fit_val is None or fit_val == 0):
            continue

        print(f"  {term:>6s}  {ref_str:>12s}  {fit_str:>12s}  {diff_str:>12s}  {note}")


def main():
    print("\n" + "█" * 70)
    print("  Swope astrometry CSV vs Swope.ini")
    print("█" * 70)

    if not os.path.exists(SWOPE_CSV):
        print(f"  WARNING: Swope CSV not found: {SWOPE_CSV}")
    elif not os.path.exists(SWOPE_INI):
        print(f"  WARNING: Swope.ini not found: {SWOPE_INI}")
    else:
        print(f"  Input: {os.path.basename(SWOPE_CSV)}")
        print(f"  Reference: {SWOPE_INI}")
        ref_coeffs = parse_ini_flexmodel(SWOPE_INI)
        # Only fit terms that are non-zero in Swope.ini
        active_terms = [
            t for t, v in ref_coeffs.items() if v != 0 and t in TERM_NAMES_SET
        ]
        fit_coeffs, rms, n_used, n_stars, stdout = run_pmodel_fit(
            SWOPE_CSV, lat=SWOPE_LAT, terms=active_terms
        )
        print(f'  pmodel_fit: {n_used}/{n_stars} stars, RMS={rms:.2f}"')
        print("  Swope.ini:  current operational model")
        print_comparison(
            "Swope.ini vs pmodel_fit (active terms only)",
            fit_coeffs,
            ref_coeffs,
            ref_label="Swope.ini",
        )

        # ── Comparison 2: All available terms ───────────────────────────
        print("\n\n" + "█" * 70)
        print("  Swope astrometry CSV vs Swope.ini (all terms)")
        print("█" * 70)

        fit_coeffs_all, rms_all, n_used_all, n_stars_all, stdout_all = run_pmodel_fit(
            SWOPE_CSV, lat=SWOPE_LAT
        )
        print(f'  pmodel_fit: {n_used_all}/{n_stars_all} stars, RMS={rms_all:.2f}"')
        print("  Swope.ini:  current operational model")
        print_comparison(
            "Swope.ini vs pmodel_fit (all terms)",
            fit_coeffs_all,
            ref_coeffs,
            ref_label="Swope.ini",
        )

    print()


if __name__ == "__main__":
    main()
