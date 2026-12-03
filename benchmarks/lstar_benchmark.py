# SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
#
# SPDX-License-Identifier: LGPL-3.0-only

# ruff: noqa: INP001, S603, S607, T201

"""Speed and accuracy of L* in three demanding cases.

    python benchmarks/lstar_benchmark.py run                       # installed library
    python benchmarks/lstar_benchmark.py run --lib other.so --tolerance 1e-4
    python benchmarks/lstar_benchmark.py reference                 # rebuild the reference (minutes)

Cases (TS04 + IGRF):
    leo          short, low lines; mirror points close to the loss limit
    bifurcation  quiet dayside with two field minima; which particles get no L*
    storm        long, strongly curved lines on the stretched nightside

Every timed call starts with an empty field line cache. The reference is stored in
lstar_reference.json, so that changes to the tracing or the field do not move it. Rebuild it only
with an unmodified field routine. "calls" is the number of CHAMP calls in one timed call, "per alpha"
the same divided by the number of pitch angles; "-" if the library has no counter (/champcnt/).
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np

import irbem
from irbem import IRBEM_SYSAXIS_GDZ, IRBEM_SYSAXIS_GEO, IRBEM_SYSAXIS_MAG, IRBEM_SYSAXIS_SM

HERE = Path(__file__).parent
REFERENCE = HERE / "lstar_reference.json"
TIME = "2015-03-17T12:00:00"
STATUS = ["ok", "open", "lost", "bifurcated", "no match"]
REF_ERROR_MAX = 1e-4  # reference values less certain than this are not scored
N_PHI = 96  # longitudes of the reference; every second one gives its error estimate


def _drivers(dst: float, pdyn: float, by: float, bz: float, w: list[float]) -> dict[str, float]:
    return {"Dst": dst, "Pdyn": pdyn, "ByIMF": by, "BzIMF": bz, **{f"W{i + 1}": v for i, v in enumerate(w)}}


# Illustrative inputs, not measured values
QUIET = _drivers(-5.0, 2.0, 0.0, 1.0, [0.1] * 6)
STORM = _drivers(-150.0, 6.0, 3.0, -12.0, [2.0, 2.0, 2.0, 3.0, 3.0, 6.0])

# positions, coordinate system, drivers, local pitch angles, step of the reference (RE)
CASES = {
    "leo": {
        # altitude (km), latitude, longitude; the last one is lost in the South Atlantic Anomaly
        "positions": [(800.0, -30.0, -45.0), (800.0, -60.0, 0.0), (800.0, 60.0, 50.0)],
        "sysaxes": IRBEM_SYSAXIS_GDZ,
        "maginput": QUIET,
        "alpha": [70.0, 80.0, 90.0],
        "step": 0.01,
    },
    "bifurcation": {
        "positions": [(-7.0, 0.0, 0.0), (-8.0, 0.0, 0.0)],
        "sysaxes": IRBEM_SYSAXIS_SM,
        "maginput": QUIET,
        "alpha": [20.0, 30.0, 40.0, 50.0, 60.0, 65.0, 70.0, 80.0, 90.0],
        "step": 0.02,
    },
    "storm": {
        "positions": [(-5.0, 0.0, 0.0), (-6.0, 0.0, 0.0)],
        "sysaxes": IRBEM_SYSAXIS_SM,
        "maginput": STORM,
        "alpha": [10.0, 20.0, 30.0, 40.0, 60.0, 90.0],
        "step": 0.02,
    },
}


def _pos(p: tuple[float, float, float]) -> dict[str, float]:
    return {"x1": p[0], "x2": p[1], "x3": p[2]}


def _ref_library() -> str:
    out = Path(tempfile.mkdtemp()) / "lstar_reference.so"
    subprocess.run(
        ["gcc", "-O2", "-fPIC", "-shared", str(HERE / "lstar_reference.c"), "-o", str(out), "-lm"], check=True
    )
    return str(out)


def _field(case: dict, p: tuple[float, float, float]):  # noqa: ANN202
    """Set the field state of the library; return CHAMP, GEO position, MAG to GEO matrix, B, B0."""
    coords = irbem.Coords()
    geo = coords.transform(TIME, np.array([p]), case["sysaxes"], IRBEM_SYSAXIS_GEO)[0]
    rot = np.array([coords.transform(TIME, e[None, :], IRBEM_SYSAXIS_MAG, IRBEM_SYSAXIS_GEO)[0] for e in np.eye(3)]).T
    mag = irbem.MagFields(kext="T04", sysaxes=IRBEM_SYSAXIS_GEO, options=irbem.IrbemOptions())
    blocal = float(np.ravel(mag.get_field_multi(TIME, _pos(tuple(geo)), case["maginput"]).blocal)[0])
    b0 = ctypes.c_double.in_dll(mag._irbem_obj, "dipigrf_").value  # noqa: SLF001
    champ = ctypes.cast(mag._irbem_obj.champ_, ctypes.c_void_p)  # noqa: SLF001
    return champ, geo, rot, blocal, b0


def _ref_task(job: tuple) -> dict:
    """Reference for one longitude, or the particle's own line if i is None."""
    so, name, ip, ia, i, k0 = job
    case = CASES[name]
    champ, geo, rot, blocal, b0 = _field(case, case["positions"][ip])
    bm = blocal / math.sin(math.radians(case["alpha"][ia])) ** 2
    lib = ctypes.CDLL(so)
    lib.ref_own.restype = lib.ref_longitude.restype = ctypes.c_double
    d, st = ctypes.c_double, ctypes.c_int()
    if i is None:
        k = lib.ref_own(champ, (d * 3)(*geo), d(case["step"] / 2), d(bm), ctypes.byref(st))
        return {"k0": k, "bm": bm, "b0": b0, "status": st.value}
    flux = lib.ref_longitude(
        champ, (d * 9)(*rot.ravel()), d(2 * math.pi * i / N_PHI), d(k0), d(bm), d(case["step"]), ctypes.byref(st)
    )
    return {"flux": flux, "status": st.value}


def reference() -> None:
    """Compute and store the reference values."""
    so = _ref_library()
    keys = [(n, ip, ia) for n, c in CASES.items() for ip in range(len(c["positions"])) for ia in range(len(c["alpha"]))]
    with ProcessPoolExecutor(max_workers=min(128, os.cpu_count() or 1)) as pool:
        own = list(pool.map(_ref_task, [(so, *k, None, 0.0) for k in keys]))
        jobs = [(so, *k, i, o["k0"]) for k, o in zip(keys, own, strict=True) if o["status"] == 0 for i in range(N_PHI)]
        done = iter(list(pool.map(_ref_task, jobs)))
    table = []
    for (name, ip, ia), o in zip(keys, own, strict=True):
        row = {"case": name, "position": ip, "alpha": CASES[name]["alpha"][ia], "lstar": None, "error": None}
        row["xj"] = o["k0"] / math.sqrt(o["bm"]) if o["status"] == 0 else None
        status = [o["status"]]
        if o["status"] == 0:
            lon = [next(done) for _ in range(N_PHI)]
            status = [x["status"] for x in lon]
            if not any(status):
                flux = np.array([x["flux"] for x in lon])
                fine, coarse = (2 * math.pi * o["b0"] / abs(f.mean() * 2 * math.pi) for f in (flux, flux[::2]))
                row["lstar"], row["error"] = fine, abs(coarse / fine - 1)
        row["status"] = sorted({STATUS[s] for s in status if s} or {"ok"})
        table.append(row)
        print(row)
    REFERENCE.write_text(json.dumps(table, indent=1) + "\n")


def run(lib: str | None, tolerance: float, repeat: int) -> None:
    """Time the library on every case and compare it with the reference."""
    ref = json.loads(REFERENCE.read_text())
    kwargs = {} if lib is None else {"lib_path": lib}
    options = irbem.IrbemOptions(lstar_tolerance=tolerance)
    # A cheap call in another field empties the cache before every timed call
    other = irbem.MagFields(kext="None", sysaxes=IRBEM_SYSAXIS_GEO, options=options, **kwargs)
    total, total_calls = 0.0, 0
    print(
        f"{'case':<12}{'pos':>3}{'ms':>9}{'calls':>9}{'per alpha':>11}"
        f"{'max dL*/L*':>12}{'max dI/I':>10}  L*/NaN mismatch at alpha"
    )
    for name, case in CASES.items():
        mag = irbem.MagFields(kext="T04", sysaxes=case["sysaxes"], options=options, **kwargs)
        try:
            count = ctypes.c_int64.in_dll(mag._irbem_obj, "champcnt_")  # noqa: SLF001
        except ValueError:
            count = None
        for ip, p in enumerate(case["positions"]):
            times = []
            for _ in range(repeat):
                other.make_lstar("2014-01-01T00:00:00", _pos((2.0, 0.0, 0.0)), {"Kp": 0.0})
                if count is not None:
                    count.value = 0
                t0 = perf_counter()
                out = mag.make_lstar_shell_splitting(TIME, _pos(p), case["maginput"], case["alpha"])
                times.append((perf_counter() - t0) * 1e3)
            total += min(times)
            rows = [r for r in ref if r["case"] == name and r["position"] == ip]
            d_l, d_i, wrong = [], [], []
            for r, lstar, xj in zip(rows, out.lstar[:, 0], out.xj[:, 0], strict=True):
                if (r["lstar"] is None) != bool(np.isnan(lstar)):
                    wrong.append(r["alpha"])
                elif r["lstar"] is not None and r["error"] < REF_ERROR_MAX:
                    d_l.append(abs(lstar / r["lstar"] - 1))
                if r["xj"] and r["xj"] > 1e-2:  # relative error is meaningless at the equator
                    d_i.append(abs(xj / r["xj"] - 1))
            calls, per_alpha = "-", "-"
            if count is not None:
                calls, per_alpha = str(count.value), str(round(count.value / len(case["alpha"])))
                total_calls += count.value
            worst_l, worst_i = (f"{max(d):.1e}" if d else "-" for d in (d_l, d_i))
            print(
                f"{name:<12}{ip:>3}{min(times):>9.0f}{calls:>9}{per_alpha:>11}"
                f"{worst_l:>12}{worst_i:>10}  {wrong or 'none'}"
            )
    print(f"Total {total:.0f} ms, {total_calls or 'unknown'} CHAMP calls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["run", "reference"])
    parser.add_argument("--lib", help="library to test instead of the installed one")
    parser.add_argument("--tolerance", type=float, default=1e-3)
    parser.add_argument("--repeat", type=int, default=3)
    args = parser.parse_args()
    if args.command == "reference":
        reference()
    else:
        run(args.lib, args.tolerance, args.repeat)
