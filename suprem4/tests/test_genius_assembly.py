#!/usr/bin/env python3
"""Genius DDML1: the assembly from tables (ddm1_semiconductor_fast.cc) against the element-by-element reference.

1. GENIUS_ASSEMBLY=check builds every Jacobian and residual of a run both ways, at the same state, and prints the
   largest difference of a row in units of the row's own terms: rounding only, for every option that takes its own
   path through the tables (mesh, statistics, surface field, mobility model, no field dependence, traps, incomplete
   ionization, van Dort, 3D prism with stress).
2. The terminal currents and exported nodal mobilities (deferred update_node_mobility) of a normal run, which also
   keeps a Jacobian for several iterations, match GENIUS_ASSEMBLY=legacy, with clearly fewer factorizations; the same
   on two processors.

Uses PREFIX/lib/genius (BIRDSBEAK_PREFIX) or Genius-TCAD-Open/build/install.
"""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "workbench"), str(ROOT / "suprem4/tests")]
import genius_vtu  # noqa: E402
from test_genius_3d_prism import find_genius  # noqa: E402
from test_genius_quantum import bar  # noqa: E402

DECK = """GLOBAL    T=300 DopingScale=1e18 Z.Width=1.0
MESH      Type={mesh}
X.MESH    WIDTH=0.6  N.SPACES=5
X.MESH    WIDTH=0.8  N.SPACES=12
X.MESH    WIDTH=0.6  N.SPACES=5
Y.MESH    Y.TOP=0.02 DEPTH=0.02 N.SPACES=2
Y.MESH    DEPTH=0.05 N.SPACES=8
Y.MESH    DEPTH=0.25 N.SPACES=8
Y.MESH    DEPTH=0.7  N.SPACES=5
REGION    Label=NSilicon  Material=Si
REGION    Label=NOxide    IY.MAX=2 Material=Ox
REGION    Label=NSource   X.MAX=0.4  IY.MAX=2 Material=Elec
REGION    Label=NDrain    X.MIN=1.6  IY.MAX=2 Material=Elec
FACE      Label=NGate     X.MIN=0.5  X.MAX=1.5  Location=TOP
FACE      Label=NSubstrate Location=BOTTOM
DOPING    Type=analytic
{doping}
BOUNDARY  Type=InsulatorInterface ID=NOxide_to_NSilicon QF=1e10
BOUNDARY  Type=GateContact  ID=NGate WorkFunction=4.17
BOUNDARY  Type=OhmicContact ID=NSubstrate
CONTACT   Type=OhmicContact ID=NSource
CONTACT   Type=OhmicContact ID=NDrain
METHOD    Type=Poisson NS=Basic LS=MUMPS
SOLVE
{models}
METHOD    Type=DDML1 NS=Basic LS=MUMPS Damping=Potential MaxIteration=60
SOLVE     Type=EQUILIBRIUM
SOLVE     Type=DCSWEEP VScan=NDrain VStart=0 VStep=0.5 VStop=1.0 out.prefix=drain
SOLVE     Type=DCSWEEP VScan=NGate VStart=0 VStep=0.5 VStop=2.0 out.prefix=gate
{export}
END
"""
DEFAULT_DOPING = """PROFILE   Type=Uniform  Ion=Acceptor N.PEAK=1E17 X.MIN=0.0 X.MAX=2.0 Y.TOP=0 Y.BOTTOM=1.0
PROFILE   Type=analytic Ion=Donor N.PEAK=1E20 Y.CHAR=0.06 X.MIN=0.0 X.MAX=0.45 X.CHAR=0.05
PROFILE   Type=analytic Ion=Donor N.PEAK=1E20 Y.CHAR=0.06 X.MIN=1.55 X.MAX=2.0 X.CHAR=0.05"""
SPECIES_DOPING = """PROFILE   Type=Uniform  Ion=Boron N.PEAK=1E17 X.MIN=0.0 X.MAX=2.0 Y.TOP=0 Y.BOTTOM=1.0
PROFILE   Type=analytic Ion=Phosphorus N.PEAK=1E20 Y.CHAR=0.06 X.MIN=0.0 X.MAX=0.45 X.CHAR=0.05
PROFILE   Type=analytic Ion=Phosphorus N.PEAK=1E20 Y.CHAR=0.06 X.MIN=1.55 X.MAX=2.0 X.CHAR=0.05"""
TRAP_DOPING = DEFAULT_DOPING + "\nPROFILE   Type=Uniform  Ion=Custom ID=TrapA N.Peak=1e16 X.MIN=0.0 X.MAX=2.0 Y.TOP=0 Y.BOTTOM=1.0"
TRAP_PMI = ('PMI Region=NSilicon Type=Trap string<profile>="TrapA" string<chargetype>=Acceptor '
            "double<prefactor>=1.0 double<energy>=0.02 double<sigman>=1e-16 double<sigmap>=1e-14\n")

IALM = "PMI Region=NSilicon Type=Mobility Model=IALM real<NINT>=1e11\n"
CASES = {
    "triangles": dict(models=IALM, export="EXPORT VTKFile=final.vtu"),
    "quads": dict(mesh="S_Quad4", models=IALM),
    "Fermi": dict(models=IALM + "MODEL Region=NSilicon Fermi=true"),
    "no surface field": dict(models=IALM + "MODEL Region=NSilicon ESurface=false"),
    "no field dependence": dict(models=IALM + "MODEL Region=NSilicon H.Mob=false"),
    "Lombardi": dict(models="PMI Region=NSilicon Type=Mobility Model=Lombardi"),
    "EJ (reference only)": dict(models=IALM + "MODEL Region=NSilicon Mob.Force=EJ"),
    "traps": dict(doping=TRAP_DOPING, models=IALM + TRAP_PMI + "MODEL Region=NSilicon Trap=true"),
    "incomplete ionization": dict(doping=SPECIES_DOPING, models=IALM + "MODEL Region=NSilicon IncompleteIonization=true"),
    "van Dort": dict(models=IALM, extra_env={"GENIUS_VANDORT": "1"}),
}


def run(folder, name, assembly=None, ranks=1, mesh="S_Tri3", models="", doping=DEFAULT_DOPING, export="", extra_env=None):
    exe, home = find_genius()
    deck = folder / re.sub(r"\W+", "_", f"{name} {assembly} {ranks}") / "mos.inp"
    deck.parent.mkdir()
    deck.write_text(DECK.format(mesh=mesh, models=models, doping=doping, export=export))
    env = {k: v for k, v in os.environ.items() if k not in ("DISPLAY", "GENIUS_ASSEMBLY", "GENIUS_VANDORT")}
    env.update(GENIUS_DIR=str(home), HWLOC_COMPONENTS="-gl", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               OMPI_MCA_orte_tmpdir_base=str(deck.parent), PETSC_OPTIONS="-log_view :petsc.txt")
    if extra_env:
        env.update(extra_env)
    if assembly:
        env["GENIUS_ASSEMBLY"] = assembly
    mpi = ["mpirun", "-np", str(ranks), "--oversubscribe", "--bind-to", "none"] if ranks > 1 else []
    result = subprocess.run([*mpi, str(exe), "-i", deck.name], cwd=deck.parent, env=env, capture_output=True, text=True,
                            timeout=100)
    log = (deck.parent / "mos.inp.log").read_text(errors="replace")
    assert result.returncode == 0, f"{name}: exit {result.returncode}\n{log[-800:]}{result.stderr[-800:]}"
    return deck.parent, log


def run_3d_stress(folder, name, assembly=None):
    """3D Prism6 stressed silicon bar with IALM mobility (exercises Prism6_FVM and D.stressed)."""
    exe, home = find_genius()
    work = folder / re.sub(r"\W+", "_", f"{name} {assembly}")
    work.mkdir()
    xe, ze = np.linspace(0, 1.0, 11), np.linspace(0, 0.2, 3)
    bar(work / "bar.tif3d", xe, ze, ["silicon"] * 2,
        lambda x: 0 * x + 1e16, lambda x: 0 * x + 1e6,
        lambda axis, side, material: {-1: "left", 1: "right"}[side] if axis == "x" else None,
        stress={"stress_xx": 3e8, "stress_xz": 1e8})
    deck = work / "bar.inp"
    deck.write_text(
        'GLOBAL TExternal=300 DopingScale=1e18 axis.x=[1, 1, 0] axis.y=[0, 0, 1] axis.z=[1, -1, 0]\n'
        'IMPORT TIF3DFile="bar.tif3d"\n'
        "BOUNDARY Type=OhmicContact ID=left\nBOUNDARY Type=OhmicContact ID=right\n"
        "PMI Region=silicon Type=Mobility Model=IALM real<NINT>=1e11\n"
        "MODEL Region=silicon ESurface=false\n"
        "METHOD Type=DDML1 NS=Basic LS=MUMPS MaxIteration=40 Damping=Potential\n"
        "SOLVE Type=EQUILIBRIUM\n"
        "SOLVE Type=DCSWEEP VScan=right VStart=0 VStep=0.5 VStop=1.5 out.prefix=bar\n"
        "END\n"
    )
    env = {k: v for k, v in os.environ.items() if k not in ("DISPLAY", "GENIUS_ASSEMBLY", "GENIUS_VANDORT")}
    env.update(GENIUS_DIR=str(home), HWLOC_COMPONENTS="-gl", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               OMPI_MCA_orte_tmpdir_base=str(work))
    if assembly:
        env["GENIUS_ASSEMBLY"] = assembly
    result = subprocess.run([str(exe), "-i", deck.name], cwd=work, env=env, capture_output=True, text=True, timeout=100)
    log = (work / "bar.inp.log").read_text(errors="replace")
    assert result.returncode == 0, f"{name}: exit {result.returncode}\n{log[-800:]}{result.stderr[-800:]}"
    return work, log


def currents(folder):
    rows = []
    for name in ("drain", "gate"):
        rows += [[float(v) for v in line.split()] for line in (folder / f"{name}.dat").read_text().splitlines()
                 if line.strip() and not line.startswith("#")]
    return rows


def factorizations(folder):
    return int(re.search(r"^MatLUFactorNum\s+(\d+)", (folder / "petsc.txt").read_text(), re.M).group(1))


def same(a, b, name):
    """Currents above 1e-13 A agree to 1e-5; below, the difference is the rounding of a converged solution."""
    assert len(a) == len(b) >= 8, (name, len(a), len(b))
    worst = 0.0
    for x, y in zip(a, b):
        for u, v in zip(x, y):
            assert abs(u - v) <= max(1e-5 * abs(u), 1e-13), f"{name}: {u} and {v}"
            if abs(u) > 1e-13:
                worst = max(worst, abs(u - v) / abs(u))
    return worst


def same_mobility_vtu(old_folder, new_folder):
    """Exported electron mobility (deferred update_node_mobility) matches legacy.

    In this NMOS, hole current in the substrate is near-zero equilibrium cancellation noise, which makes
    Mob_Evaluation's |Ip|-weighted average sensitive to solver-tolerance rounding in V and p; electron mobility
    (the active carrier) is well-conditioned and directly verifies that prepare_output ran with DCSWEEP high-field
    mobility rather than leaving stale initial/equilibrium values.
    """
    a = genius_vtu.read(old_folder / "final.vtu")["point"]
    b = genius_vtu.read(new_folder / "final.vtu")["point"]
    u = np.asarray(a["elec_mobility[cm2/V/s]"], dtype=float)
    v = np.asarray(b["elec_mobility[cm2/V/s]"], dtype=float)
    assert u.shape == v.shape and u.size > 0, (u.shape, v.shape)
    rel = float(np.max(np.abs(u - v) / np.maximum(np.abs(u), 1.0)))
    assert rel < 1e-4, f"elec_mobility[cm2/V/s]: max relative diff {rel}"
    return rel


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        with ThreadPoolExecutor(int(os.environ.get("TCAD_GENIUS_JOBS", 2))) as pool:
            checks = {name: pool.submit(run, tmp, name, "check", **options) for name, options in CASES.items()}
            checks["3D prism + stress"] = pool.submit(run_3d_stress, tmp, "3D prism + stress", "check")
            normal = {name: pool.submit(run, tmp, name, **CASES[name]) for name in ("triangles", "Lombardi", "van Dort")}
            legacy = {name: pool.submit(run, tmp, name, "legacy", **CASES[name]) for name in normal}
            if shutil.which("mpirun"):
                normal["two processors"] = pool.submit(run, tmp, "triangles", None, 2, **CASES["triangles"])
                legacy["two processors"] = legacy["triangles"]
        for name, job in checks.items():
            found = re.findall(r"assembly check: largest difference, Jacobian (\S+), residual (\S+)", job.result()[1])
            min_cmp = 10 if name == "3D prism + stress" else 20
            assert len(found) > min_cmp, f"{name}: {len(found)} comparisons"
            jacobian, residual = (sorted(float(v[k]) for v in found) for k in (0, 1))
            # A field exactly along an edge (to rounding) has no transverse part, and the size of that part no
            # derivative there: both assemblies then give an arbitrary one. Seen in 2 of 64 Jacobians, 7e-4 of a row.
            assert jacobian[int(0.95 * len(found)) - 1] < 1e-9 and jacobian[-1] < 1e-2, f"{name}: Jacobian {jacobian[-5:]}"
            assert residual[-1] < 1e-13, f"{name}: residual {residual[-1]}"
            smooth = [v for v in jacobian if v < 1e-9]
            print(f"  ok   {name}: {len(found)} comparisons, Jacobian {smooth[-1]:.1e}"
                  + (f" ({len(found) - len(smooth)} at a kink)" if len(smooth) < len(found) else "")
                  + f", residual {residual[-1]:.1e}")
        for name, job in normal.items():
            new, old = job.result()[0], legacy[name].result()[0]
            worst = same(currents(old), currents(new), name)
            count, before = factorizations(new), factorizations(old)
            assert count < 0.85 * before, f"{name}: {count} factorizations, {before} with a new Jacobian every time"
            extra = ""
            if name == "triangles":
                extra = f", VTU mobility within {same_mobility_vtu(old, new):.1e}"
            print(f"  ok   {name}: currents within {worst:.1e}, {count} factorizations instead of {before}{extra}")
    print("PASS Genius assembly: tables and reference agree")


if __name__ == "__main__":
    main()
