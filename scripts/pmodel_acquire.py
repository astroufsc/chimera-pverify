#!/usr/bin/env python
# SPDX-License-Identifier: MIT
# SPDX-FileCopyrightText: 2006-present William Schoenell <wschoenell@gmail.com>
"""Acquire a TPoint pointing-model run through a live chimera server.

Walks an alt/az grid: slew, settle, expose (OBJECT set so pmodel.py picks the
frames up), and log everything the offline pipeline needs -- including the
mount's RAW epoch-of-date coordinates read straight from TheSkyX, so the run
does not depend on which epoch convention the deployed chimera-bisque reports
(see astroufsc/chimera-bisque#9: get_position_ra_dec changed from
epoch-of-date to J2000).

Connects to the running server the same way chimera-tel does: no controller
has to be added to chimera.config and nothing needs a restart.

Pipeline:
    pmodel_acquire.py          this script, on the observatory machine
    pmodel.py                  offline: solve the frames with astrometry.net
    pmodel_tpoint.py           offline: merge both CSVs into a TPoint .dat

Example:
    python pmodel_acquire.py --telescope /TheSkyXTelescope/paramount \\
        --camera /QHY600/qhy600m --wheel /FLIFilterWheel/fli \\
        --filter R --exptime 5 --n-points 40
"""

import argparse
import csv
import math
import os
import random
import socket
import sys
import threading
import time
from datetime import UTC, datetime

from chimera.core.bus import Bus
from chimera.core.chimera_config import ChimeraConfig
from chimera.core.constants import CHIMERA_CONFIG_DEFAULT_FILENAME
from chimera.core.proxy import Proxy
from chimera.interfaces.camera import Shutter


def skyx_raw_state(host, port, timeout=15.0):
    """The mount's own dRa/dDec (epoch of date) and beyond-the-pole flag,
    read straight from TheSkyX in one script.

    The TPoint .dat wants the raw mount readings; chimera's readback epoch
    depends on the deployed chimera-bisque version, so ask TheSkyX directly.
    DoCommand(11) "Returns 1 if a mount is beyond the pole otherwise 0" --
    TPoint encodes those samples as through-the-pole (|dec| > 90).
    """
    js = (
        "/* Java Script */\n/* Socket Start Packet */\nvar Out;\ntry {\n"
        "sky6RASCOMTele.GetRaDec();\n"
        "var ra = sky6RASCOMTele.dRa, dec = sky6RASCOMTele.dDec;\n"
        'sky6RASCOMTele.DoCommand(11, "");\n'
        "Out = String(ra) + ' ' + String(dec) + ' '"
        " + String(sky6RASCOMTele.DoCommandOutput);\n"
        '} catch (e) { Out = "ScriptError: " + e; }\n'
        "/* Socket End Packet */\n"
    )
    with socket.socket() as sock:
        sock.settimeout(timeout)
        sock.connect((host, port))
        sock.sendall(js.encode())
        result = sock.recv(4096).decode(errors="ignore").split("|")[0].strip()
    ra, dec, beyond = result.split()
    return float(ra), float(dec), int(beyond)


def make_grid(alt_min, alt_max, n_points, seed):
    """Roughly uniform sky coverage: rings of constant altitude, azimuth
    points proportional to cos(alt) so high rings are not oversampled, with a
    small jitter so reruns do not sample the identical spots.
    """
    rng = random.Random(seed)
    n_rings = max(2, round(math.sqrt(n_points / 2)))
    alts = [alt_min + (alt_max - alt_min) * (i + 0.5) / n_rings for i in range(n_rings)]
    weights = [math.cos(math.radians(alt)) for alt in alts]
    total = sum(weights)
    grid = []
    for alt, weight in zip(alts, weights):
        n_az = max(3, round(n_points * weight / total))
        offset = rng.uniform(0, 360)
        for j in range(n_az):
            az = (offset + 360.0 * j / n_az) % 360.0
            grid.append(
                (
                    alt + rng.uniform(-1.5, 1.5),
                    (az + rng.uniform(-1.5, 1.5)) % 360.0,
                )
            )
    # Order by azimuth: the dome is the slow axis, so the run should be one
    # monotonic ~360 deg sweep (~360/N deg of dome motion per point) instead
    # of chasing points back and forth. Altitude jumps between rings are
    # telescope-only and cost nothing dome-wise.
    grid.sort(key=lambda p: p[1])
    return grid[:n_points] if len(grid) > n_points else grid


def main():
    parser = argparse.ArgumentParser(
        description="Acquire a pointing-model run via a live chimera server"
    )
    parser.add_argument("--telescope", default="/Telescope/0")
    parser.add_argument("--camera", default="/Camera/0")
    parser.add_argument("--wheel", default=None, help="filter wheel proxy path")
    parser.add_argument("--filter", default=None, help="filter to select")
    parser.add_argument("--exptime", type=float, default=5.0)
    parser.add_argument("--binning", default=None, help='camera binning, e.g. "2x2"')
    parser.add_argument("--n-points", type=int, default=40)
    parser.add_argument("--alt-min", type=float, default=30.0)
    parser.add_argument("--alt-max", type=float, default=80.0)
    parser.add_argument("--settle", type=float, default=3.0, help="s after slew")
    parser.add_argument("--seed", type=int, default=0, help="grid jitter seed")
    parser.add_argument("--skyx-host", default="localhost")
    parser.add_argument("--skyx-port", type=int, default=3040)
    parser.add_argument(
        "--no-skyx", action="store_true", help="skip the raw TheSkyX read"
    )
    parser.add_argument("--output", default=None, help="acquisition CSV path")
    parser.add_argument(
        "--resume",
        metavar="CSV",
        default=None,
        help="acquisition CSV of an interrupted run (same grid options!): "
        "skip its successful points and append new rows to it",
    )
    parser.add_argument(
        "--redo-unsolved",
        metavar="SOLVED_CSV",
        default=None,
        help="with --resume: pmodel.py output CSV; points whose frame is "
        "missing from it (failed to solve) are re-shot instead of skipped",
    )
    parser.add_argument(
        "--pause-on-site-lock",
        action="store_true",
        help="before every image, ask the chimera-supervisor for the site "
        "flag and pause the run while the site is locked (e.g. the "
        "transparency lock during cloud); resumes when the lock clears",
    )
    parser.add_argument(
        "--supervisor-port",
        type=int,
        default=7666,
        help="chimera-supervisor port for --pause-on-site-lock",
    )
    parser.add_argument(
        "--supervisor-path",
        default="/Supervisor/telops",
        help="supervisor object path for --pause-on-site-lock",
    )
    parser.add_argument(
        "--lock-poll",
        type=float,
        default=60.0,
        help="s between site-lock checks while paused",
    )
    parser.add_argument(
        "--dry-run", action="store_true", help="print the grid and exit"
    )
    args = parser.parse_args()

    grid = make_grid(args.alt_min, args.alt_max, args.n_points, args.seed)
    print(f"Grid: {len(grid)} points, alt {args.alt_min}-{args.alt_max}")

    # Resume: a point counts as done when its row carries an image and no
    # failure note. Matched on the target alt/az strings, exactly as written
    # to the CSV, so it holds regardless of how the grid options produced
    # them -- but the SAME grid options must be given, or the grid simply
    # contains different points and nothing matches.
    done = set()
    if args.redo_unsolved and not args.resume:
        parser.error("--redo-unsolved requires --resume")
    if args.resume:
        # acquired but absent from pmodel.py's output = failed to solve: re-shoot
        solved = None
        if args.redo_unsolved:
            solved = set()
            with open(args.redo_unsolved) as f:
                for srow in csv.DictReader(f):
                    if srow.get("Filename"):
                        solved.add(
                            os.path.splitext(os.path.basename(srow["Filename"]))[0]
                        )
            print(f"{len(solved)} solved frames in {args.redo_unsolved}")
        n_redo = 0
        with open(args.resume) as f:
            for prev in csv.DictReader(f):
                if not (prev.get("image") and not prev.get("note")):
                    continue
                if solved is not None:
                    cands = [u for u in prev["image"].split(",") if ".fits" in u]
                    key = os.path.splitext(
                        os.path.basename(cands[0] if cands else prev["image"])
                    )[0]
                    if key not in solved:
                        n_redo += 1
                        continue
                done.add((prev["target_alt"], prev["target_az"]))
        redo = f", {n_redo} unsolved will be re-shot" if solved is not None else ""
        print(f"Resuming {args.resume}: {len(done)} points already done{redo}")

    def is_done(alt, az):
        return (f"{alt:.3f}", f"{az:.3f}") in done

    if args.dry_run:
        for i, (alt, az) in enumerate(grid):
            mark = "  (done)" if is_done(alt, az) else ""
            print(f"  {i + 1:3d}  alt={alt:6.2f}  az={az:7.2f}{mark}")
        return 0

    # Client-side bus + proxies, exactly as ChimeraCLI does it.
    config = ChimeraConfig.from_file(CHIMERA_CONFIG_DEFAULT_FILENAME)
    bus = Bus(f"tcp://{config.host}:{random.randint(10000, 60000)}")
    threading.Thread(target=bus.run_forever, daemon=True).start()
    time.sleep(0.5)

    def proxy(path):
        p = Proxy(f"{config.host}:{config.port}{path}", bus)
        p.resolve()
        return p

    tel = proxy(args.telescope)
    cam = proxy(args.camera)
    site = proxy("/Site/0")
    wheel = proxy(args.wheel) if args.wheel else None

    # The supervisor runs its own bus on its own port; a LOCK on the "site"
    # instrument (transparency, operator, ...) means "do not observe".
    supervisor = None
    if args.pause_on_site_lock:
        try:
            supervisor = Proxy(
                f"{config.host}:{args.supervisor_port}{args.supervisor_path}", bus
            )
            supervisor.resolve()
            print(f"Site-lock pause armed (site flag: {supervisor.get_flag('site')})")
        except Exception as e:
            print(f"WARNING: supervisor unreachable, site-lock pause DISABLED: {e}")
            supervisor = None

    def site_locked():
        """True while the supervisor says the site is locked.

        A failed check counts as unlocked: the transparency lock is an
        efficiency guard, not a safety one (the supervisor closes the dome
        on its own), and a dead supervisor must not wedge the run.
        """
        try:
            return supervisor.get_flag("site") == "lock"
        except Exception as e:
            print(f"  (site-lock check failed, assuming unlocked: {e})")
            return False

    def wait_site_unlock(label):
        if supervisor is None or not site_locked():
            return
        print(f"{label} site is locked, pausing (checking every {args.lock_poll:g}s)")
        # do not track into the mount limits while waiting out the clouds
        try:
            tel.stop_tracking()
        except Exception as e:
            print(f"  (could not stop tracking while paused: {e})")
        while site_locked():
            time.sleep(args.lock_poll)
        print(f"{label} site unlocked, resuming")

    if wheel is not None and args.filter:
        print(f"Selecting filter {args.filter}")
        wheel.set_filter(args.filter)

    stamp = datetime.now(UTC).strftime("%Y%m%d-%H%M%S")
    out_path = args.resume or args.output or f"pmodel_acquire_{stamp}.csv"
    fieldnames = [
        "n",
        "target_alt",
        "target_az",
        "scope_ra_chimera",
        "scope_dec_chimera",
        "skyx_ra_raw",
        "skyx_dec_raw",
        "skyx_beyond_pole",
        "lst_h",
        "mjd",
        "date_obs_utc",
        "image",
        "note",
    ]
    resuming = bool(args.resume)
    fout = open(out_path, "a" if resuming else "w", newline="")
    writer = csv.DictWriter(fout, fieldnames=fieldnames)
    if not resuming:
        writer.writeheader()

    n_ok = 0
    for i, (alt, az) in enumerate(grid):
        if is_done(alt, az):
            print(f"[{i + 1}/{len(grid)}] alt={alt:.1f} az={az:.1f} done, skipping")
            continue
        row = {"n": i + 1, "target_alt": f"{alt:.3f}", "target_az": f"{az:.3f}"}
        label = f"[{i + 1}/{len(grid)}] alt={alt:.1f} az={az:.1f}"
        wait_site_unlock(label)
        try:
            print(f"{label} slewing...")
            tel.slew_to_alt_az(alt, az)
            # An alt/az slew turns tracking off; the exposure needs the mount
            # tracking so the solved field matches a single mount position.
            tel.start_tracking()
            time.sleep(args.settle)

            # Scope position while tracking, immediately before the exposure.
            ra_chim, dec_chim = tel.get_position_ra_dec()
            row["scope_ra_chimera"] = f"{ra_chim:.7f}"
            row["scope_dec_chimera"] = f"{dec_chim:.7f}"
            if not args.no_skyx:
                ra_raw, dec_raw, beyond = skyx_raw_state(args.skyx_host, args.skyx_port)
                row["skyx_ra_raw"] = f"{ra_raw:.7f}"
                row["skyx_dec_raw"] = f"{dec_raw:.7f}"
                row["skyx_beyond_pole"] = beyond
            row["lst_h"] = f"{float(site.lst_in_rads()) * 12.0 / math.pi:.7f}"
            row["mjd"] = f"{float(site.mjd()):.7f}"
            row["date_obs_utc"] = datetime.now(UTC).isoformat()

            print(f"{label} exposing {args.exptime}s...")
            frames = cam.expose(
                exptime=args.exptime,
                frames=1,
                shutter=Shutter.OPEN,
                binning=args.binning,
                object_name="pointing model",
            )
            if not frames:
                raise RuntimeError("no frame returned")
            # expose() returns (file://, http://) URL pairs per frame; keep
            # the filesystem one, it is the merge key downstream.
            frame = frames[0]
            urls = list(frame) if isinstance(frame, tuple | list) else [str(frame)]
            row["image"] = next((u for u in urls if ".fits" in str(u)), str(urls[0]))
            n_ok += 1
            print(f"{label} ok -> {frames[0]}")
        except KeyboardInterrupt:
            row["note"] = "interrupted"
            writer.writerow(row)
            print("Interrupted; stopping run.")
            break
        except Exception as e:
            row["note"] = f"failed: {e}"
            print(f"{label} FAILED: {e}")

        writer.writerow(row)
        fout.flush()

    fout.close()
    print(
        f"\n{n_ok} acquired this run, {n_ok + len(done)}/{len(grid)} total. "
        f"Log: {out_path}"
    )
    print("Next: pmodel.py <images_dir> to solve, then pmodel_tpoint.py to merge.")
    return 0 if n_ok else 1


if __name__ == "__main__":
    sys.exit(main())
