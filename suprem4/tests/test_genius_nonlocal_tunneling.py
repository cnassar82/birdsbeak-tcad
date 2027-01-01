#!/usr/bin/env python3
"""Tunneling along a path in Genius: MODEL BBT=nonlocal (band to band) and TAT=nonlocal (through traps).

1. In a uniform field the band-to-band rate is Kane's A F^2.5 exp(-B/F), for triangles and quadrilaterals, along x and y.
2. Reverse current of a measured diode (Klaassen, Solid-State Electronics 34 (1991), fig. 4) at 295-392 K up to 3.3 V. The
   doping and the lifetime are those of test_genius_leakage, fitted below 1.9 V at 295 K; no tunneling constant is fitted.
   With BBT=local and the published constants (physics bbt_constants=indirect) the same diode at 3.3 V.
3. Forward current of the diode of fig. 3 of the same paper at 294 K (doping and lifetime fitted with the local model), and at
   96 K, where the local model has no solution. There the anode and cathode currents must agree from 0.4 V on.
4. No current at 0 V; the same current on two processes; a closed-form derivative for every path; AC conductance = DC slope.
5. A silicon tunnel transistor turns on in fewer than 60 mV per decade, the limit of thermal emission at 300 K.
6. Solvers without the model stop with an error.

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

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workbench"))
from contact_export import BBT_INDIRECT  # noqa: E402
from test_genius_leakage import DIODE, NA, TAU, TIGHT, admittance, column, find_genius, genius  # noqa: E402

BOTH = "BBT=nonlocal TAT=nonlocal"
# reverse voltage [V]: current density [A/cm2], read from fig. 4
REVERSE = {295: {1.1: 2.627e-8, 1.9: 1.028e-7, 2.7: 7.017e-7, 3.3: 4.27e-6},
           338: {1.1: 3.072e-7, 1.9: 7.724e-7, 2.7: 2.138e-6, 3.3: 8.049e-6},
           392: {1.1: 3.733e-6, 1.9: 7.172e-6, 2.7: 1.326e-5, 3.3: 2.5e-5}}
# forward voltage [V]: current density [A/cm2], read from fig. 3; the p side and the lifetime are fitted at 294 K
FORWARD = {294: {0.101: 2.76e-6, 0.203: 1.35e-5, 0.303: 5.96e-5, 0.402: 3.01e-4}, 96: {0.397: 4.38e-6, 0.498: 1.22e-5, 0.599: 7.03e-5}}
NA_FORWARD, TAU_FORWARD = 3.5e18, 1.04e-5

UNIFORM = """GLOBAL    TExternal=300 DopingScale=1e18 Z.Width=1.0
MESH      Type=S_{mesh}
X.MESH    WIDTH={wx} N.SPACES={nx}
Y.MESH    DEPTH={wy} N.SPACES={ny}
REGION    Label=Silicon Material=Si
FACE      Label=Cathode Location={a}
FACE      Label=Anode   Location={b}
DOPING    Type=Analytic
PROFILE   Type=Uniform Ion=Donor N.PEAK=1e10 X.MIN=0 X.MAX=1 Y.min=0 Y.max=1
BOUNDARY  ID=Anode   Type=Ohmic
BOUNDARY  ID=Cathode Type=Ohmic
METHOD    Type=Poisson NS=Basic
SOLVE
PMI       Region=Silicon Type=Band Model=Default real<TAUN0>=1 real<TAUP0>=1
MODEL     Region=Silicon BBT={bbt}
METHOD    Type=DDML1 NS=Basic LS=MUMPS MaxIteration=60 toler.relax=1e4 {tight}
SOLVE     Type=EQUILIBRIUM
SOLVE     Type=DCSWEEP VScan=Cathode VStart=0 VStep=20 VStop=80 out.prefix=iv
END
"""
# a junction with its field at an angle to the mesh
CORNER = """GLOBAL    TExternal=300 DopingScale=1e15 Z.Width=1.0
MESH      Type=S_{mesh}
X.MESH    WIDTH=0.03 N.SPACES=6
X.MESH    WIDTH=0.05 N.SPACES=3
Y.MESH    DEPTH=0.03 N.SPACES=6
Y.MESH    DEPTH=0.07 N.SPACES=4
Y.MESH    DEPTH=0.3  N.SPACES=2
REGION    Label=Silicon Material=Si
FACE      Label=Cathode Location=TOP X.MIN=0 X.MAX=0.01
FACE      Label=Anode   Location=BOT
DOPING    Type=Analytic
PROFILE   Type=Uniform Ion=Acceptor N.PEAK=5e18 X.MIN=0 X.MAX=1 Y.min=0 Y.max=10
PROFILE   Type=Analytic Ion=Donor N.PEAK=5e19 X.MIN=0 X.MAX=0.01 Y.min=0 Y.max=0.008 X.CHAR=0.008 Y.CHAR=0.006
BOUNDARY  ID=Anode   Type=Ohmic
BOUNDARY  ID=Cathode Type=Ohmic
METHOD    Type=Poisson NS=Basic
SOLVE
MODEL     Region=Silicon {model}
METHOD    Type={solver} NS=Basic LS=MUMPS MaxIteration=60
SOLVE     Type=EQUILIBRIUM
SOLVE     Type=DCSWEEP VScan=Cathode VStart=0 VStep=0.5 VStop=1.5 out.prefix=iv
END
"""
# p+ source, 50 nm gate on both sides of 10 nm of silicon, n+ drain, 3 nm HfO2
TUNNEL_FET = """GLOBAL    T=300 DopingScale=1e18 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=0.04 N.SPACES=8
X.MESH    WIDTH=0.01 N.SPACES=10
X.MESH    WIDTH=0.012 N.SPACES=12
X.MESH    WIDTH=0.028 N.SPACES=8
X.MESH    WIDTH=0.05 N.SPACES=8
Y.MESH    DEPTH=0.002 N.SPACES=1
Y.MESH    DEPTH=0.003 N.SPACES=3
Y.MESH    DEPTH=0.01  N.SPACES=10
Y.MESH    DEPTH=0.003 N.SPACES=3
Y.MESH    DEPTH=0.002 N.SPACES=1
REGION    Label=Silicon Material=Si
REGION    Label=Top Y.MAX=0.005 Material=HfO2
REGION    Label=Bottom Y.MIN=0.015 Material=HfO2
REGION    Label=Gate  X.MIN=0.05 X.MAX=0.10 Y.MAX=0.002 Material=Elec
REGION    Label=Gate2 X.MIN=0.05 X.MAX=0.10 Y.MIN=0.018 Material=Elec
FACE      Label=Source Location=LEFT Y.MIN=0.005 Y.MAX=0.015
FACE      Label=Drain  Location=RIGHT Y.MIN=0.005 Y.MAX=0.015
DOPING    Type=analytic
PROFILE   Type=Uniform Ion=Acceptor N.PEAK=1E20 X.MIN=0.0 X.MAX=0.05 Y.TOP=0 Y.BOTTOM=0.02
PROFILE   Type=Uniform Ion=Donor N.PEAK=1E17 X.MIN=0.05 X.MAX=0.10 Y.TOP=0 Y.BOTTOM=0.02
PROFILE   Type=Uniform Ion=Donor N.PEAK=5E18 X.MIN=0.10 X.MAX=0.14 Y.TOP=0 Y.BOTTOM=0.02
CONTACT   Type=GateContact ID=Gate WorkFunction=4.5
CONTACT   Type=GateContact ID=Gate2 WorkFunction=4.5
BOUNDARY  Type=OhmicContact ID=Source
BOUNDARY  Type=OhmicContact ID=Drain
METHOD    Type=Poisson NS=Basic LS=MUMPS
SOLVE
MODEL     Region=Silicon Fermi=true {model}
METHOD    Type=DDML1 NS=Basic LS=MUMPS Damping=Potential MaxIteration=60
SOLVE     Type=EQUILIBRIUM
SOLVE     Type=DCSWEEP VScan=Drain VStart=0 VStep=0.1 VStop=1 out.prefix=drain
SOLVE     Type=DCSWEEP VScan=Gate VScan=Gate2 VStart=0 VStep=0.05 VStop=1.0 out.prefix=iv
END
"""
SMALL_SIGNAL = """SOLVE     Type=DCSWEEP VScan=Cathode VStart=0 VStep=0.25 VStop=2.5 out.prefix=iv
METHOD    Type=DDMAC LS=MUMPS
SOLVE     Type=ACSWEEP ACScan=Cathode VAC=0.001 F.Start=1e3 F.Multiple=10 F.Stop=1e3 out.prefix=ac
METHOD    Type=DDML1 NS=Basic LS=MUMPS MaxIteration=60 toler.relax=1e4 """ + TIGHT + """
SOLVE     Type=DCSWEEP VScan=Cathode VStart=2.49 VStep=0.01 VStop=2.51 out.prefix=slope"""


def sweep(stop, step):
    return f"SOLVE     Type=DCSWEEP VScan=Cathode VStart=0 VStep={step} VStop={stop} out.prefix=iv"


def diode(temperature, model, doping=NA, tau=TAU, solve=sweep(3.3, 0.1), tolerance=TIGHT, solver="DDML1", band=""):
    cards = (f"PMI Region=Silicon Type=Band Model=Default real<TAUN0>={tau} real<TAUP0>={tau} {band}\nMODEL Region=Silicon {model}")
    return DIODE.format(T=temperature, NA=doping, cards=cards, solver=solver, tolerance=tolerance, solve=solve)


def ok(result):
    work, log, code = result
    assert code == 0 and "SOLVE failed" not in log, f"{work.name}: exit {code}\n{log[-800:]}"
    return work


def current(result, contact="Anode", scale=1e8):
    """(|cathode voltage|, |current density| [A/cm2])"""
    work = ok(result)
    return np.abs(column(work / "iv.dat", "Vapp(Cathode) [V]")), np.abs(column(work / "iv.dat", f"I({contact}) [A]")) * scale


def at(v, j, volts):
    return np.exp(np.interp(list(volts), v, np.log(j + 1e-300)))


def parallel(folder, name, deck):
    """the deck on two processes"""
    exe, home = find_genius()
    work = folder / name
    work.mkdir()
    (work / "d.inp").write_text(deck, encoding="utf-8")
    env = {k: v for k, v in os.environ.items() if k not in ("DISPLAY", "GENIUS_VANDORT", "GENIUS_ASSEMBLY")}
    env.update(GENIUS_DIR=str(home), HWLOC_COMPONENTS="-gl", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               OMPI_MCA_orte_tmpdir_base=str(work))
    r = subprocess.run(["mpirun", "--oversubscribe", "-np", "2", str(exe), "-i", "d.inp"], cwd=work, env=env, capture_output=True,
                       text=True, timeout=100)
    return work, r.stdout + r.stderr, r.returncode


def main():
    box = {"Tri3, y": dict(mesh="Tri3", wx=0.01, nx=2, wy=0.2, ny=100, a="TOP", b="BOT"),
           "Quad4, x": dict(mesh="Quad4", wy=0.01, ny=2, wx=0.2, nx=100, a="LEFT", b="RIGHT")}
    decks = {("uniform", k, bbt): UNIFORM.format(tight=TIGHT, bbt=bbt, **v) for k, v in box.items() for bbt in ("nonlocal", "no")}
    decks |= {("reverse", t): diode(t, BOTH) for t in REVERSE}
    decks |= {("constants", t): diode(t, "BBT=local TAT=hurkx", band=BBT_INDIRECT) for t in REVERSE}
    decks |= {("forward", t): diode(t, "TAT=nonlocal", NA_FORWARD, TAU_FORWARD, sweep(-0.6, -0.02), "") for t in FORWARD}
    decks[("forward", "96 K, local")] = diode(96, "TAT=hurkx", NA_FORWARD, TAU_FORWARD, sweep(-0.6, -0.02), "")
    decks[("ac", "")] = diode(392, BOTH, solve=SMALL_SIGNAL)       # at 295 K the current is too small for an even DC curve
    for mesh, solver, extra in (("Tri3", "DDML1", ""), ("Quad4", "DDML1", "Fermi=true"), ("Tri3", "QDDM", "DG.Elec=true DG.Hole=true")):
        decks[("corner", f"{mesh} {solver}")] = CORNER.format(mesh=mesh, solver=solver, model=f"{BOTH} {extra}")
    decks |= {("fet", m): TUNNEL_FET.format(model=m) for m in ("BBT=nonlocal", "BBT=hurkx", "")}
    decks |= {("stops", s): diode(295, m, solver=s, solve=sweep(0.1, 0.1)) for s, m in (("DDML2", "BBT=nonlocal"), ("HALL", "TAT=nonlocal"))}

    def run(key):
        env = {"GENIUS_NONLOCAL_BBT": "check"} if key[0] == "corner" else None
        return genius(folder, " ".join(map(str, key)), decks[key], env)

    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(int(os.environ.get("TCAD_GENIUS_JOBS", 4))) as pool:
        folder = Path(tmp)
        two = pool.submit(parallel, folder, "two_processes", decks[("corner", "Tri3 DDML1")]) if shutil.which("mpirun") else None
        results = dict(zip(decks, pool.map(run, decks)))

        # the field is V / 0.2 um; the rate fills the box except the gap's width Eg / F, where no path fits
        for k in box:
            v, j = current(results[("uniform", k, "nonlocal")], scale=1e10)
            assert j[0] < 1e-12 * j[-1], f"{k}: {j[0]:.1e} A/cm2 at 0 V"
            j = j - current(results[("uniform", k, "no")], scale=1e10)[1]       # the box has carriers of its own
            strong = v > 19                              # the solver may add smaller steps at the start
            field, j = v[strong] / 0.2e-4, j[strong]
            kane = 1.602e-19 * 4e14 * field ** 2.5 * np.exp(-1.9e7 / field) * (0.2e-4 - 1.124 / field)
            print(f"  uniform field, {k}: current over Kane's formula at", ", ".join(f"{f:.1e}" for f in field), "V/cm:",
                  " ".join(f"{r:.3f}" for r in j / kane))
            assert np.all(np.abs(j / kane - 1) < 0.03), f"{k}: {j / kane}"

        for t, points in REVERSE.items():
            v, j = current(results[("reverse", t)])
            ratio = at(v, j, points) / np.array(list(points.values()))
            print(f"  reverse diode, {t} K: simulated/measured at {', '.join(map(str, points))} V:", " ".join(f"{r:.2f}" for r in ratio))
            assert j[0] < 1e-3 * j[1] and 0.5 < ratio.min() and ratio.max() < 1.4, f"{t} K: {ratio}"

        ratio = {t: float(at(*current(results[("constants", t)]), [3.3])[0] / REVERSE[t][3.3]) for t in REVERSE}
        print("  BBT=local with the published constants, 3.3 V: simulated/measured", ", ".join(f"{r:.2f} at {t} K" for t, r in ratio.items()))
        assert all(0.9 < r < 1.45 for r in ratio.values()), ratio

        for t, points in FORWARD.items():
            v, j = current(results[("forward", t)])
            other = at(*current(results[("forward", t)], "Cathode"), points) / at(v, j, points)
            ratio = at(v, j, points) / np.array(list(points.values()))
            print(f"  forward diode, {t} K: simulated/measured at {', '.join(map(str, points))} V:", " ".join(f"{r:.2f}" for r in ratio))
            low, high = (0.5, 1.2) if t == 294 else (0.03, 1.0)
            assert low < ratio.min() and ratio.max() < high, f"{t} K: {ratio}"
            assert np.all(np.abs(other - 1) < 0.1), f"{t} K: cathode over anode current {other}"
        work, log, code = results[("forward", "96 K, local")]
        assert code != 0 and "SOLVE failed" in log, "the local trap model now solves the 96 K diode: update the documentation"

        y = admittance(results[("ac", "")])
        work = ok(results[("ac", "")])
        i = np.abs(column(work / "slope.dat", "I(Anode) [A]"))
        slope = (i[2] - i[0]) / 0.02
        print(f"  AC conductance at 2.5 V: {y.real:.4e} A/V, slope of the DC curve {slope:.4e}")
        assert abs(y.real / slope - 1) < 0.01, (y, slope)

        for key in (k for k in decks if k[0] == "corner"):
            v, j = current(results[key])
            found = re.findall(r"(\w+)=nonlocal: derivatives of (\d+) paths, largest error of a strong path ([\d.e+-]+), sum of all errors ([\d.e+-]+)",
                               results[key][1])
            assert {f[0] for f in found} == {"BBT", "TAT"}, f"{key}: no derivative check"
            worst = {m: max(float(f[3]) for f in found if f[0] == m) for m in ("BBT", "TAT")}
            print(f"  {key[1]}: derivatives of {sum(int(f[1]) for f in found)} paths, summed error / current: BBT {worst['BBT']:.0e}, TAT {worst['TAT']:.0e}")
            assert max(worst.values()) < 1e-3 and j[0] < 1e-4 * j[1], f"{key}: {worst}, {j}"
        if two:
            one, both = current(results[("corner", "Tri3 DDML1")])[1], current(two.result())[1]
            assert np.allclose(both[1:], one[1:], rtol=1e-4), f"two processes: {both / one}"

        volts, drain = {}, {}
        for m in ("BBT=nonlocal", "BBT=hurkx", ""):
            work = ok(results[("fet", m)])
            volts = column(work / "iv.dat", "Vapp(Gate[Gate_to_Top]) [V]")
            drain[m] = np.abs(column(work / "iv.dat", "I(Drain) [A]"))
        i = drain["BBT=nonlocal"]
        on = i[:-1] > 1e-15
        swing = (1000 * np.diff(volts) / np.diff(np.log10(i)))[on].min()
        print(f"  tunnel transistor: off {i[0]:.1e}, on {i[-1]:.1e} A/um at VG = 1 V, {swing:.0f} mV/decade at best; "
              f"BBT=hurkx {drain['BBT=hurkx'][-1]:.1e}, without tunneling {drain[''][-1]:.1e}")
        assert 30 < swing < 60 and i[-1] > 1e5 * drain[""][-1] and i[0] < 1e-15, (swing, i)

        for s in ("DDML2", "HALL"):
            work, log, code = results[("stops", s)]
            assert code != 0 and "ERROR" in log and not (work / "iv.dat").is_file(), f"{s} must stop with an error:\n{log[-600:]}"
    print("tunneling along a path: pass")


if __name__ == "__main__":
    main()
