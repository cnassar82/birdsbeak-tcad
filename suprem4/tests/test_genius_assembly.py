#!/usr/bin/env python3
"""Genius DDML1: the assembly from tables (ddm1_semiconductor_fast.cc) against the element-by-element reference.

1. GENIUS_ASSEMBLY=check builds every Jacobian and residual of a run both ways, at the same state, and prints the
   largest difference of a row in units of the row's own terms: rounding only, for every option that takes its own
   path through the tables (mesh, statistics, surface field, mobility model, no field dependence, traps, incomplete
   ionization, van Dort, 3D prism with stress; the mobility forces EJ and EQF; trap-assisted and band-to-band tunneling
   in a reverse-biased junction; impact ionization with each of its forces, most in a transistor that is on, where it
   raises the substrate current from 4e-15 to 9e-7 A), and on two processors.
2. The terminal currents and exported nodal mobilities (deferred update_node_mobility) of a normal run, which also
   keeps a Jacobian for several iterations, match GENIUS_ASSEMBLY=legacy, with clearly fewer factorizations; the same
   on two processors, and the currents with tunneling and impact ionization.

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
{sweeps}
{export}
END
"""
SWEEPS = """SOLVE     Type=DCSWEEP VScan=NDrain VStart=0 VStep=0.5 VStop=1.0 out.prefix=drain
SOLVE     Type=DCSWEEP VScan=NGate VStart=0 VStep=0.5 VStop=2.0 out.prefix=gate"""
# off state: the drain junction carries little but the generated current
OFF_SWEEPS = "SOLVE     Type=DCSWEEP VScan=NDrain VStart=0 VStep=0.5 VStop=4.0 out.prefix=drain"
ON_SWEEPS = """SOLVE     Type=DCSWEEP VScan=NGate VStart=0 VStep=1.0 VStop=2.0 out.prefix=gate
SOLVE     Type=DCSWEEP VScan=NDrain VStart=0 VStep=0.5 VStop=4.0 out.prefix=drain"""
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
    "EJ": dict(models=IALM + "MODEL Region=NSilicon Mob.Force=EJ"),
    "EQF": dict(models=IALM + "MODEL Region=NSilicon Mob.Force=EQF"),
    "EJ, Lombardi": dict(models="PMI Region=NSilicon Type=Mobility Model=Lombardi\nMODEL Region=NSilicon Mob.Force=EJ"),
    "traps": dict(doping=TRAP_DOPING, models=IALM + TRAP_PMI + "MODEL Region=NSilicon Trap=true"),
    "incomplete ionization": dict(doping=SPECIES_DOPING, models=IALM + "MODEL Region=NSilicon IncompleteIonization=true"),
    "van Dort": dict(models=IALM, extra_env={"GENIUS_VANDORT": "1"}),
}
OFF_STATE = {"TAT": "TAT=hurkx", "BBT local": "BBT=local", "BBT Hurkx": "BBT=hurkx"}
ON_STATE = {f"II {force}": f"II=Local II.Force={force}" for force in ("GradQf", "EVector", "EdotJ")}
# off state too: in the on state these two take hundreds of iterations or do not converge, with either assembly
OFF_STATE |= {"II ESide": "II=Local II.Force=ESide", "II and EJ": "II=Local II.Force=GradQf Mob.Force=EJ"}
ALL_MODELS = "II=Local II.Force=GradQf BBT=hurkx TAT=hurkx"
OFF = dict(doping=DEFAULT_DOPING.replace("N.PEAK=1E17", "N.PEAK=2E18"), sweeps=OFF_SWEEPS)
CASES |= {name: dict(models=f"{IALM}MODEL Region=NSilicon {words}", **OFF) for name, words in OFF_STATE.items()}
CASES |= {name: dict(models=f"{IALM}MODEL Region=NSilicon {words}", sweeps=ON_SWEEPS) for name, words in ON_STATE.items()}
CASES |= {
    "all": dict(models=f"{IALM}MODEL Region=NSilicon {ALL_MODELS} Fermi=true", **OFF),
    "all, quads": dict(models=f"{IALM}MODEL Region=NSilicon {ALL_MODELS} Fermi=true", mesh="S_Quad4", **OFF),
    "TAT and BBT, van Dort": dict(models=f"{IALM}MODEL Region=NSilicon TAT=hurkx BBT=hurkx",
                                  extra_env={"GENIUS_VANDORT": "1"}, **OFF),
    # a band model without node constants
    "TAT and BBT, Schenk": dict(models=f"PMI Region=NSilicon Type=Band Model=Schenk\n{IALM}"
                                       "MODEL Region=NSilicon TAT=hurkx BBT=hurkx", **OFF),
}


def run(folder, name, assembly=None, ranks=1, mesh="S_Tri3", models="", doping=DEFAULT_DOPING, export="", extra_env=None,
        sweeps=SWEEPS):
    exe, home = find_genius()
    deck = folder / re.sub(r"\W+", "_", f"{name} {assembly} {ranks}") / "mos.inp"
    deck.parent.mkdir()
    deck.write_text(DECK.format(mesh=mesh, models=models, doping=doping, export=export, sweeps=sweeps))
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


def run_3d_stress(folder, name, assembly=None, junction=False):
    """3D Prism6 stressed silicon bar with IALM mobility (exercises Prism6_FVM and D.stressed).

    junction: a reverse-biased p-n junction with tunneling and impact ionization instead of a resistor.
    """
    exe, home = find_genius()
    work = folder / re.sub(r"\W+", "_", f"{name} {assembly}")
    work.mkdir()
    xe, ze = np.linspace(0, 1.0, 11), np.linspace(0, 0.2, 3)
    bar(work / "bar.tif3d", xe, ze, ["silicon"] * 2,
        (lambda x: np.where(x > 0.5, 2e18, 1e6)) if junction else (lambda x: 0 * x + 1e16),
        (lambda x: np.where(x > 0.5, 1e6, 2e18)) if junction else (lambda x: 0 * x + 1e6),
        lambda axis, side, material: {-1: "left", 1: "right"}[side] if axis == "x" else None,
        stress={"stress_xx": 3e8, "stress_xz": 1e8})
    deck = work / "bar.inp"
    deck.write_text(
        'GLOBAL TExternal=300 DopingScale=1e18 axis.x=[1, 1, 0] axis.y=[0, 0, 1] axis.z=[1, -1, 0]\n'
        'IMPORT TIF3DFile="bar.tif3d"\n'
        "BOUNDARY Type=OhmicContact ID=left\nBOUNDARY Type=OhmicContact ID=right\n"
        "PMI Region=silicon Type=Mobility Model=IALM real<NINT>=1e11\n"
        f"MODEL Region=silicon ESurface=false {ALL_MODELS if junction else ''}\n"
        "METHOD Type=DDML1 NS=Basic LS=MUMPS MaxIteration=40 Damping=Potential\n"
        "SOLVE Type=EQUILIBRIUM\n"
        f"SOLVE Type=DCSWEEP VScan=right VStart=0 VStep=0.5 VStop={3.0 if junction else 1.5} out.prefix=bar\n"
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
    """{(sweep, applied voltages): row} of a run"""
    rows = {}
    for path in (folder / "drain.dat", folder / "gate.dat"):
        if path.exists():
            text = path.read_text()
            applied = [int(k) - 1 for k in re.findall(r"^#\s+(\d+)\s+Vapp\(", text, re.M)]
            for line in text.splitlines():
                if line.strip() and not line.startswith("#"):
                    row = [float(v) for v in line.split()]
                    rows[(path.stem, *(round(row[k], 6) for k in applied))] = row
    return rows


def factorizations(folder):
    return int(re.search(r"^MatLUFactorNum\s+(\d+)", (folder / "petsc.txt").read_text(), re.M).group(1))


def same(a, b, name):
    """Currents above 1e-13 A agree to 1e-5; below, the difference is the rounding of a converged solution.

    Compared at the biases of both runs: with impact ionization one of them may halve a voltage step.
    """
    both = a.keys() & b.keys()
    assert len(both) == min(len(a), len(b)) >= 8, (name, sorted(a.keys() ^ b.keys()))
    worst = 0.0
    for key in both:
        for u, v in zip(a[key], b[key]):
            assert abs(u - v) <= max(1e-5 * abs(u), 1e-13), f"{name} {key}: {u} and {v}"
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


# normal runs compared with the reference: these must also need fewer factorizations, those have small currents
FEWER = ("triangles", "Lombardi", "van Dort")
LEAKING = ("TAT", "BBT Hurkx", "II GradQf", "II EVector", "all", "all, quads")


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        with ThreadPoolExecutor(int(os.environ.get("TCAD_GENIUS_JOBS", 2))) as pool:
            checks = {name: pool.submit(run, tmp, name, "check", **options) for name, options in CASES.items()}
            checks["3D prism + stress"] = pool.submit(run_3d_stress, tmp, "3D prism + stress", "check")
            checks["3D junction, all"] = pool.submit(run_3d_stress, tmp, "3D junction, all", "check", True)
            normal = {name: pool.submit(run, tmp, name, **CASES[name]) for name in FEWER + LEAKING}
            legacy = {name: pool.submit(run, tmp, name, "legacy", **CASES[name]) for name in normal}
            if shutil.which("mpirun"):
                for name in ("all", "II and EJ"):
                    checks[f"{name}, two processors"] = pool.submit(run, tmp, name, "check", 2, **CASES[name])
                normal["two processors"] = pool.submit(run, tmp, "triangles", None, 2, **CASES["triangles"])
                legacy["two processors"] = legacy["triangles"]
        for name, job in checks.items():
            log = job.result()[1]
            raw, found = ([(float(a), float(b)) for a, b in re.findall(rf"assembly check: {words}, Jacobian (\S+), residual (\S+)", log)]
                          for words in ("largest difference", "beyond rounding"))
            min_cmp = 10 if name.startswith("3D") else 20
            assert len(found) == len(raw) > min_cmp, f"{name}: {len(found)} comparisons"
            jacobian, residual = (sorted(v[k] for v in found) for k in (0, 1))
            # Where a quasi-Fermi potential is flat, or a current is the rounding left by cancellation, the direction of the
            # gradient or the sign of the current has no derivative, and both assemblies give an arbitrary one. Genius
            # recognizes most of these; at most 2 of 100 comparisons had one left. An error of 1e-5 in a derivative
            # shows in 8 to 9 of 10.
            kinks = sum(v >= 1e-9 for v in jacobian)
            assert kinks <= 0.05 * len(found), f"{name}: Jacobian {jacobian[-5:]} beyond rounding in {kinks} of {len(found)}"
            assert residual[-1] < 1e-12, f"{name}: residual {residual[-1]}"
            print(f"  ok   {name}: {len(found)} comparisons, Jacobian {max(v for v in jacobian if v < 1e-9):.1e}"
                  + (f" ({kinks} at a kink)" if kinks else "") + f", residual {residual[-1]:.1e}"
                  + f"; with rounding {max(v[0] for v in raw):.1e} and {max(v[1] for v in raw):.1e}")
        for name, job in normal.items():
            new, old = job.result()[0], legacy[name].result()[0]
            worst = same(currents(old), currents(new), name)
            count, before = factorizations(new), factorizations(old)
            assert name in LEAKING or count < 0.85 * before, f"{name}: {count} factorizations, {before} with a new Jacobian every time"
            extra = ""
            if name == "triangles":
                extra = f", VTU mobility within {same_mobility_vtu(old, new):.1e}"
            print(f"  ok   {name}: currents within {worst:.1e}, {count} factorizations instead of {before}{extra}")
    print("PASS Genius assembly: tables and reference agree")


if __name__ == "__main__":
    main()
