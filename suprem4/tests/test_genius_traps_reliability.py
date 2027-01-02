#!/usr/bin/env python3
"""Traps in the silicon and at its interfaces, and the Wafer Fab tests built on them: hysteresis, bti, hci, tddb.

Traps: the charge in equilibrium and under forward bias against Fermi and Shockley-Read-Hall statistics, filling and emptying
in time against the rate of the theory, the same charge after steps that were cut, equal and opposite terminal currents, no
current at 0 V, also with a degenerate level, the derivatives of a transient in every equation, and the same steps on two processes. Hysteresis: no window for a slow gate, q N/C for a middling one, and a
falling window when the traps cannot follow. Ageing: the VT shift of a known damage, its power of the time and its activation
energy, the mobility lost to new traps, hot-carrier damage at the drain only and below the spacer too. Breakdown: the published lives the laws were
fitted to and those they were not. 2D devices only.

Uses PREFIX/lib/genius (BIRDSBEAK_PREFIX) or Genius-TCAD-Open/build/install.
"""

from __future__ import annotations

import json
from math import exp, log
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import traceback
from concurrent.futures import ThreadPoolExecutor

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "workbench"), str(ROOT / "suprem4/tests")]
from contact_export import DeviceModels, TrapCard, add_leakage  # noqa: E402
import device_deck  # noqa: E402
import electrical  # noqa: E402
import genius_specs  # noqa: E402
import genius_vtu  # noqa: E402
import implant_study  # noqa: E402
import reliability  # noqa: E402
from test_genius_ac_mosfet import DDML1, PROCESS, TYPES, column, compare, find_genius, genius, processed_transistor, sweep, table  # noqa: E402
from test_genius_silicides import run_suprem  # noqa: E402

Q, EPS_OX, KT = 1.602177e-19, 3.9 * 8.854188e-14, 8.617333e-5 * 300
NI, VTH = 1.08996e10, 1e7                 # of Genius' silicon at 300 K; thermal velocity of its traps

DIODE = """GLOBAL    TExternal=300 DopingScale=1e18 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=0.1 N.SPACES=1
Y.MESH    DEPTH=0.2 N.SPACES={n1}
Y.MESH    DEPTH=1.8 N.SPACES={n2}
REGION    Label=Silicon Material=Si
FACE      Label=Anode   Location=TOP
FACE      Label=Cathode Location=BOTTOM
DOPING    Type=Analytic
PROFILE   Type=Uniform Ion=Acceptor N.PEAK=1e18 X.MIN=0 X.MAX=0.1 Y.min=0 Y.max=0.2
PROFILE   Type=Uniform Ion=Donor N.PEAK=1e16 X.MIN=0 X.MAX=0.1 Y.min=0.2 Y.max=2
BOUNDARY  ID=Anode   Type=Ohmic Res=0 Cap=0 Ind=0
BOUNDARY  ID=Cathode Type=Ohmic Res=0 Cap=0 Ind=0
METHOD    Type=Poisson NS=Basic
SOLVE
MODEL     Region=Silicon Fermi=false
METHOD    Type={solver} NS=Basic LS=MUMPS MaxIteration={iterations}
SOLVE     Type=EQUILIBRIUM
EXPORT    VTKFile=eq.vtu
{cards}
END
"""


def diode(traps, cards, *, n1=20, n2=120, solver="DDML1", iterations=40):
    deck = DIODE.format(n1=n1, n2=n2, solver=solver, iterations=iterations, cards=cards)
    return add_leakage(deck.replace("MODEL     Region", "MODEL Region"), "Silicon", DeviceModels(traps=traps))


def profile(path):
    """(y, n, p, trapped charge) along the diode"""
    found = genius_vtu.read(path)
    points, data = found["points"], found["point"]
    k = np.flatnonzero(np.isclose(points[:, 0], 0))
    k = k[np.argsort(points[k, 1])]
    return points[k, 1], *(np.asarray(data[name], float)[k] for name in ("elec_density[cm-3]", "hole_density[cm-3]", "trapped_charge[cm-3]"))


def steady(trap, n, p):
    """charge of a level in the steady state (Shockley-Read-Hall), elementary charges per cm^3"""
    n1, p1 = NI * exp(trap.energy / KT), NI * exp(-trap.energy / KT)
    electrons, holes = (trap.sigma if s is None else s for s in (trap.sigma_n, trap.sigma_p))
    filled = (electrons * n + holes * p1) / (electrons * (n + n1) + holes * (p + p1))
    return -trap.density * filled if trap.charge == "acceptor" else trap.density * (1 - filled)


def test_statistics(folder, pool):
    """the charge of a level in equilibrium and at a forward bias"""
    traps = {"acceptor above midgap": TrapCard("bulk", "acceptor", 5e15, 0.35, sigma_n=1e-15, sigma_p=1e-16),
             "donor below midgap": TrapCard("bulk", "donor", 5e15, -0.3, sigma_n=1e-16, sigma_p=1e-15),
             "acceptor at midgap": TrapCard("bulk", "acceptor", 5e15, 0.0)}
    cards = sweep("Anode", 0, 0.5, 0.1, "forward") + "\nEXPORT VTKFile=bias.vtu"
    jobs = {name: pool.submit(genius, folder, "stat " + name, diode((trap,), cards)) for name, trap in traps.items()}
    for name, job in jobs.items():
        work, errors = job.result(), []
        for state in ("eq", "bias"):
            _, n, p, charge = profile(work / f"{state}.vtu")
            errors.append(np.abs(charge - steady(traps[name], n, p)).max() / traps[name].density)
        print(f"  {name}: charge differs from the statistics by {errors[0]:.1e} N at 0 V and {errors[1]:.1e} N at 0.5 V")
        # the p+ side has band-gap narrowing, which moves n1 and p1: 2 % of N at most
        assert errors[0] < 0.02 and errors[1] < 0.02, name


def pulse(low, high, rise="1e-12"):
    return f"VSOURCE Type=VPULSE ID=P Tdelay=0 Tr={rise} Tf={rise} Pw=1 Pr=2 Vlo={low} Vhi={high}\nATTACH Electrode=Cathode VApp=P\n"


def kcl(path, names=("Anode", "Cathode")):
    head, data = table(path)
    currents = np.array([column(head, data, rf"I\({name}") for name in names])
    return np.abs(currents.sum(0)).max() / np.abs(currents).max()


def test_time(folder, pool):
    """filling and emptying are exponentials with the rate c_n (n + n1) + c_p (p + p1); the currents add up to zero"""
    trap = TrapCard("bulk", "acceptor", 1e14, 0.35, sigma_n=1e-15, sigma_p=1e-17)
    times = (2e-9, 1e-8, 3e-8)
    jobs = {}
    for name, low, high, ramp in (("emptying", 0, 5, ""), ("filling", 5, 0, sweep("Cathode", 0, 5, 0.5, "dc") + "\n")):
        cards, last = ramp + pulse(low, high), 0
        for i, time in enumerate(times):
            cards += (f"SOLVE Type=TRANSIENT TS=BDF2 TStart={last} TStep={1e-10 if i else 1e-13} TStop={time} TStepMax=2e-10 out.prefix=tr{i}\n"
                      f"EXPORT VTKFile=t{i}.vtu\n")
            last = time
        jobs[name] = pool.submit(genius, folder, "time " + name, diode((trap,), cards))
    for name, job in jobs.items():
        work = job.result()
        states = [profile(work / f"t{i}.vtu") for i in range(3)]
        k = int(np.argmin(abs(states[0][0] - 0.5)))
        ratios = []
        for i in range(2):
            (_, n0, p0, q0), (_, n2, p2, q2) = states[i], states[i + 1]
            n, p = (n0[k] + n2[k]) / 2, (p0[k] + p2[k]) / 2
            rate = VTH * (trap.sigma_n * (n + NI * exp(trap.energy / KT)) + trap.sigma_p * (p + NI * exp(-trap.energy / KT)))
            end = steady(trap, n, p)
            ratios.append(log((q0[k] - end) / (q2[k] - end)) / (times[i + 1] - times[i]) / rate)
        worst = max(kcl(work / f"tr{i}.dat") for i in range(3))
        print(f"  {name}: rate / theory {ratios[0]:.4f} and {ratios[1]:.4f}, sum of the currents {worst:.1e} of the largest")
        assert abs(ratios[0] - 1) < 0.01 and abs(ratios[1] - 1) < 0.01, name
        assert worst < 1e-3, name


def test_cut_steps(folder, pool):
    """A step the solver could not finish leaves nothing behind in the traps: few iterations force cuts."""
    trap = TrapCard("bulk", "acceptor", 5e15, 0.35, sigma_n=1e-15, sigma_p=1e-17)
    cards = pulse(0, 5, "1e-9") + "METHOD Type=DDML1 NS=Basic LS=MUMPS MaxIteration={}\nSOLVE Type=TRANSIENT TS=BDF2 TStart=0 TStep={} TStop=2e-8 TStepMax=2e-10 out.prefix=tr\nEXPORT VTKFile=end.vtu"
    jobs = [pool.submit(genius, folder, f"cut {k}", diode((trap,), cards.format(iterations, step)))
            for k, (step, iterations) in enumerate(((1e-12, 40), (2e-10, 4)))]
    works = [job.result() for job in jobs]
    cuts = [len(re.findall("do recovery", (work / "ac.inp.log").read_text(errors="replace"))) for work in works]
    a, b = (profile(work / "end.vtu")[3] for work in works)
    worst = max(kcl(work / "tr.dat") for work in works)
    print(f"  {cuts[1]} cut steps against {cuts[0]}: trapped charge differs by {np.abs(a - b).max()/trap.density:.1e} N, currents {worst:.1e}")
    assert cuts[1] >= 1 and cuts[0] == 0, cuts
    assert np.abs(a - b).max() < 2e-3 * trap.density and worst < 1e-3


def test_processes(folder, pool):
    """Two processes take the steps of one, and Prefactor scales a uniform density of bulk traps"""
    trap = TrapCard("bulk", "acceptor", 5e15, 0.35, sigma_n=1e-15, sigma_p=1e-17)
    cards = pulse(0, 5, "1e-9") + "SOLVE Type=TRANSIENT TS=BDF2 TStart=0 TStep=1e-12 TStop=2e-7 out.prefix=tr"
    steps = [pool.submit(genius, folder, f"ranks {n}", diode((trap,), cards), ranks=n) for n in (1, 2)]
    plain = diode((TrapCard("bulk", "acceptor", 1e15, 0.0),), "")
    scaled = pool.submit(genius, folder, "prefactor", re.sub(r"(double<Bulk.Density>=\S+)", r"\1 double<Prefactor>=0.1", plain))
    one, two = (len(table(job.result() / "tr.dat")[1]) for job in steps)
    largest = np.abs(profile(scaled.result() / "eq.vtu")[3]).max()
    print(f"  traps on one and two processes: {one} and {two} time steps; 1e15 cm-3 with Prefactor=0.1: {largest:.3e} cm-3")
    assert abs(one - two) <= 1 and abs(largest / 1e14 - 1) < 1e-3


def test_derivatives(folder, pool):
    """The matrix of a transient with traps against finite differences, in three solvers; no current at 0 V"""
    exe, home = find_genius()
    cards = (sweep("Anode", 0, 0, 0.1, "zero") + "\n" + pulse(0, 1, "1e-10").replace("Cathode", "Anode")
             + "SOLVE Type=TRANSIENT TS=BDF2 TStart=0 TStep=2e-11 TStop=2e-10 out.prefix=tr")

    def run(solver, trap):
        work = folder / f"jac_{solver}_{trap.charge}"
        work.mkdir()
        (work / "d.inp").write_text(diode((trap,), cards, n1=5, n2=12, solver=solver), encoding="utf-8")
        # the tables keep the matrix of a step that converges well: the derivatives themselves are those of the other assembly
        env = {**os.environ, "GENIUS_DIR": str(home), "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "HWLOC_COMPONENTS": "-gl",
               "GENIUS_ASSEMBLY": "legacy", "PETSC_OPTIONS": "-ddm_snes_test_jacobian", "OMPI_MCA_orte_tmpdir_base": str(work)}
        env.pop("DISPLAY", None)
        done = subprocess.run([str(exe), "-i", "d.inp"], cwd=work, env=env, capture_output=True, text=True, timeout=300)
        assert done.returncode == 0, done.stdout[-1500:]
        found = [float(x) for x in re.findall(r"\|\|J - Jfd\|\|_F/\|\|J\|\|_F = ([-\d.e+]+)", done.stdout + done.stderr)]
        head, data = table(work / "zero.dat")
        return solver, trap.charge, len(found), max(found), max(abs(column(head, data, rf"I\({c}")[-1]) for c in ("Anode", "Cathode"))
    jobs = [pool.submit(run, solver, TrapCard("bulk", charge, 5e15, energy)) for solver in ("DDML1", "DDML2", "EBML3")
            for charge, energy in (("acceptor", 0.3), ("donor", -0.3))]
    for job in jobs:
        solver, charge, count, largest, zero = job.result()
        print(f"  {solver}, {charge}: derivatives within {largest:.1e} ({count} matrices), current at 0 V {zero:.1e} A")
        assert count >= 5 and largest < 1e-5 and zero < 1e-16, (solver, charge)


# ---------------------------------------------------------------------------------------------------------------------
def transistor(p_type, oxide, length=0.5, *, doping=1e17, spacer=False, ldd=0.0):
    """Header of a transistor, channel from x = 0.3 um. spacer: the insulator beside the gate is a region of its own."""
    a, b = ("Donor", "Acceptor") if p_type else ("Acceptor", "Donor")
    width, work_function = 0.6 + length, 5.17 if p_type else 4.17
    drain = width - 0.15
    sides = (f"REGION    Label=LeftOx  X.MAX=0.28 IY.MAX=6 Material=Ox\nREGION    Label=RightOx X.MIN={0.32 + length} IY.MAX=6 Material=Ox\n"
             if spacer else "")
    names = ("Ox", "LeftOx", "RightOx") if spacer else ("Ox",)
    far = 0.1 if ldd else 0.0
    light = "".join(f"PROFILE   Type=analytic Ion={b} N.PEAK={ldd} Y.CHAR=0.05 X.MIN={x0} X.MAX={x1} X.CHAR=0.03\n"
                    for x0, x1 in ((0, 0.24), (width - 0.24, width))) if ldd else ""
    return f"""GLOBAL    TExternal=300 DopingScale=1e18 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=0.25 H1=0.05 H2=0.005
X.MESH    WIDTH={length/2 + 0.05} H1=0.005 H2=0.02
X.MESH    WIDTH={length/2 + 0.05} H1=0.02 H2=0.005
X.MESH    WIDTH=0.25 H1=0.005 H2=0.05
Y.MESH    Y.TOP={-oxide - 0.02} DEPTH=0.02 N.SPACES=2
Y.MESH    DEPTH={oxide} N.SPACES=4
Y.MESH    DEPTH=0.05 H1=0.0005 H2=0.004
Y.MESH    DEPTH=0.55 H1=0.004 H2=0.08
REGION    Label=Sub    Material=Si
REGION    Label=Ox     IY.MAX=6 Material=Ox
{sides}REGION    Label=source X.MAX=0.15 IY.MAX=6 Material=Elec
REGION    Label=drain  X.MIN={drain} IY.MAX=6 Material=Elec
REGION    Label=gate   X.MIN=0.28 X.MAX={0.32 + length} IY.MAX=2 Material=Elec
FACE      Label=Body  Location=BOTTOM
DOPING    Type=analytic
PROFILE   Type=Uniform Ion={a} N.PEAK={doping} X.MIN=0 X.MAX={width} Y.TOP=0 Y.BOTTOM=1
PROFILE   Type=analytic Ion={b} N.PEAK=1E20 Y.CHAR=0.04 X.MIN=0 X.MAX={0.22 - far} X.CHAR=0.03
PROFILE   Type=analytic Ion={b} N.PEAK=1E20 Y.CHAR=0.04 X.MIN={width - 0.22 + far} X.MAX={width} X.CHAR=0.03
{light}CONTACT   Type=GateContact ID=gate WorkFunction={work_function} Res=0 Cap=0 Ind=0
CONTACT   Type=OhmicContact ID=source Res=0 Cap=0 Ind=0
CONTACT   Type=OhmicContact ID=drain Res=0 Cap=0 Ind=0
BOUNDARY  Type=OhmicContact ID=Body Res=0 Cap=0 Ind=0
""" + "".join(f"BOUNDARY  Type=InsulatorInterface ID={name}_to_Sub QF=0\n" for name in names) + f"MODEL Region=Sub Fermi=false\n{DDML1}\n"


def fab_test(folder, name, head, card, before="", ranks=1):
    """Runs the cards of a device file (physics and traps in `before`) as Wafer Fab does; [(folder, measurement)]"""
    deck = device_deck.parse(f"{before}\nCONTACT Type=OhmicContact ID=x\n{card}")
    test = deck.tests[0]
    again = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + device_deck.test_card(test["kind"], test["values"])).tests[0]
    assert again["values"] == test["values"], card
    out = []
    for prefix, content in implant_study.test_contents(test["kind"], test["values"], test["cards"], add_leakage(head, "Sub", deck.models), "",
                                                       deck.models, ("Sub", "Ox", "source", "drain"), "Body"):
        work = genius(folder, f"{name}_{prefix}", content, ranks=ranks, timeout=500)
        (work / "run.log").write_text((work / "ac.inp.log").read_text(errors="replace"), encoding="utf-8")
        assert not electrical.collect_measurements(work, work / "ac.inp", "Completed")
        out.append((work, json.loads((work / f"{prefix}.measurement.json").read_text(encoding="utf-8"))))
    return out


CAPACITOR = """GLOBAL    TExternal=700 DopingScale=1e16 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=0.1 N.SPACES=1
Y.MESH    Y.TOP=-0.005 DEPTH=0.005 N.SPACES=2
Y.MESH    DEPTH=0.05 N.SPACES=5
Y.MESH    DEPTH=0.45 N.SPACES=5
REGION    Label=Sub Material=Si
REGION    Label=Ox  IY.MAX=2 Material=Ox
FACE      Label=gate Location=TOP
FACE      Label=Body Location=BOTTOM
DOPING    Type=Analytic
PROFILE   Type=Uniform Ion=Acceptor N.PEAK=1e15 X.MIN=0 X.MAX=0.1 Y.min=0 Y.max=0.5
BOUNDARY  ID=gate Type=GateContact WorkFunction=4.17 Res=0 Cap=0 Ind=0
BOUNDARY  ID=Body Type=Ohmic Res=0 Cap=0 Ind=0
METHOD    Type=Poisson NS=Basic
SOLVE
MODEL     Region=Sub Fermi=false Trap=true {model}
{traps}
METHOD    Type={solver} NS=Basic LS=MUMPS MaxIteration=40
SOLVE     Type=EQUILIBRIUM
VSOURCE   Type=VPULSE ID=P Tdelay=0 Tr=1e-10 Tf=1e-10 Pw=1 Pr=2 Vlo=0 Vhi=0.2
ATTACH    Electrode=gate VApp=P
SOLVE     Type=TRANSIENT TS={scheme} TStart=0 TStep=2e-11 TStop=6e-11 out.prefix=tr
END
"""


def matrix_errors(log):
    """the worst error of an entry against the largest one of its row, over all matrices of a log of -ddm_snes_test_jacobian_view: the norm of
    the whole matrix, some 1e10 times an entry of the traps, does not see them"""
    def read(text):
        found = {}
        for row, body in re.findall(r"row (\d+):(.*)", text):
            found[int(row)] = {int(c): float(v) for c, v in re.findall(r"\((\d+), *([-+\d.e]+)\)", body)}
        return found
    errors = []
    for block in log.split("Hand-coded Jacobian ----------")[1:]:
        ours, rest = block.split("Finite difference Jacobian ----------")[:2]
        ours, other = read(ours), read(rest.split("Hand-coded minus")[0])
        for row in ours:
            largest = max(map(abs, ours[row].values()), default=0) or 1.0
            errors.append(max(abs(ours[row].get(c, 0) - other[row].get(c, 0)) for c in {*ours[row], *other[row], row}) / largest)
    return errors


def test_matrix(folder, pool):
    """Every row of the matrix, those of the temperatures too, with traps at the interface and in the silicon. At 700 K, where no carrier
    density is too small for finite differences"""
    exe, home = find_genius()
    level = ("PMI Region=Sub Type=Trap {where} string<chargetype>={kind} double<energy>={energy} double<sigman>=1e-14 double<sigmap>={sigma}")
    surface = "\n".join(level.format(where="string<Type>=Interface string<interface>=Ox_to_Sub double<IF.Density>=5e12", kind=k, energy=e, sigma=1e-15)
                        for k, e in (("Acceptor", 0.3), ("Donor", -0.3)))
    midgap = "\n".join(level.format(where="string<Type>=Bulk double<Bulk.Density>=5e16", kind=k, energy=0, sigma=1e-14) for k in ("Acceptor", "Donor"))

    def run(case):
        name, solver, level, traps, scheme = case
        work = folder / ("matrix_" + re.sub(r"\W+", "_", name))
        work.mkdir()
        (work / "d.inp").write_text(CAPACITOR.format(solver=solver, model=f"EB.Level={level}" if level else "", traps=traps, scheme=scheme), encoding="utf-8")
        env = {**os.environ, "GENIUS_DIR": str(home), "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "HWLOC_COMPONENTS": "-gl",
               "GENIUS_ASSEMBLY": "legacy", "PETSC_OPTIONS": "-ddm_snes_test_jacobian -ddm_snes_test_jacobian_view", "OMPI_MCA_orte_tmpdir_base": str(work)}
        env.pop("DISPLAY", None)
        done = subprocess.run([str(exe), "-i", "d.inp"], cwd=work, env=env, capture_output=True, text=True, timeout=300)
        assert done.returncode == 0, (name, (done.stdout + done.stderr)[-1500:])
        return name, matrix_errors(done.stdout + done.stderr)
    cases = [(f"{solver} {level} {what}", solver, level, traps, scheme) for solver, level in
             (("DDML1", ""), ("DDML2", ""), ("EBML3", "ALL"), ("EBML3", "Te"), ("EBML3", "Th"))
             for what, traps, scheme in (("interface", surface, "BDF2"), ("midgap pair", midgap, "BDF1"))]
    found = dict(pool.map(run, cases))
    worst = {name: max(errors) for name, errors in found.items()}
    print("  matrix: worst entry against its row " + ", ".join(f"{name} {error:.0e}" for name, error in worst.items()))
    assert all(len(found[name]) > 100 and error < 1e-4 for name, error in worst.items()), worst


def test_trap_cards(folder, pool):
    """A degenerate level carries no current at 0 V; gn and gp that contradict each other are refused; a card that only prints, or has an error, leaves
    the traps as they are, and so does a further trap with those of ageing"""
    card = "PMI Region=Silicon Type=Trap string<Type>=Bulk string<chargetype>=Acceptor double<energy>=0.1 double<Bulk.Density>=5e16 double<sigman>=1e-15 double<sigmap>=1e-15"
    cards = sweep("Anode", 0, 0, 0.1, "zero")
    more = {"one": "", "degenerate": " double<gn>=2", "by gp": " double<gp>=0.5", "contradiction": " double<gn>=2 double<gp>=2",
            "printed": "\nPMI Region=Silicon Type=Trap int<PRINT>=1", "error": "\nPMI Region=Silicon Type=Trap double<nonsense>=1"}
    plain = DIODE.format(n1=20, n2=60, solver="DDML1", iterations=40, cards=cards)
    jobs = {name: pool.submit(genius, folder, "trap card " + name, plain.replace("MODEL     Region=Silicon Fermi=false", card + text + "\nMODEL     Region=Silicon Fermi=false Trap=true"))
            for name, text in more.items()}
    charge, current = {}, {}
    for name, job in jobs.items():
        work = job.result()
        charge[name] = profile(work / "eq.vtu")[3]
        head, data = table(work / "zero.dat")
        current[name] = max(abs(column(head, data, rf"I\({c}")[-1]) for c in ("Anode", "Cathode"))
    print("  trap cards: current at 0 V " + ", ".join(f"{name} {value:.0e}" for name, value in current.items()) + " A")
    assert all(value < 1e-17 for value in current.values()), current
    assert np.array_equal(charge["one"], charge["printed"]) and np.array_equal(charge["one"], charge["error"])
    assert np.allclose(charge["degenerate"], charge["by gp"], rtol=1e-9) and not np.allclose(charge["degenerate"], charge["one"], rtol=1e-3)
    assert not charge["contradiction"].any() and abs(charge["one"]).max() > 4e16
    aged = "\n".join(["SOLVE Type=Equilibrium", sweep("gate", 0, -2, 0.25, "r"), "AGING Type=Stress", sweep("gate", -2, 1, 0.25, "r"), sweep("drain", 0, 0.05, 0.05, "r"),
                      "AGING Type=Damage Nit=1e12 Nit.Power=0", "{}", sweep("gate", 1, 1, 1, "s")])
    extra = "PMI Region=Sub Type=Trap string<Type>=Bulk string<chargetype>=Acceptor double<energy>=0 double<Bulk.Density>=1 double<sigman>=1e-15 double<sigmap>=1e-15"
    drive = []
    for name, text in (("alone", ""), ("with another", extra)):
        head, data = table(pool.submit(genius, folder, "aged " + name, transistor(False, 0.005) + aged.format(text) + "\nEND\n").result() / "s.dat")
        drive.append(abs(column(head, data, r"I\(drain")[-1]))
    print(f"  trap cards: an aged transistor carries {drive[0]:.4e} A, {drive[1]:.4e} A after the card of one more trap per cm3")
    assert abs(drive[1] / drive[0] - 1) < 1e-5


def test_small_signal(folder, pool):
    """AC with traps, recombination at the surface and the temperatures of the lattice and of the electrons: the slopes of the DC curves at 1 Hz,
    and currents that add up at every frequency, also where the traps no longer follow"""
    trap = ("PMI Region=Sub Type=Trap string<Type>={} string<chargetype>=Acceptor double<energy>={} double<{}>={} double<sigman>=1e-15 double<sigmap>=1e-15\n")
    cards = (trap.format("Interface string<interface>=Ox_to_Sub", 0.2, "IF.Density", 2e11) + trap.format("Bulk", 0.1, "Bulk.Density", 2e16)
             + "PMI Region=Sub Type=Band Model=Default real<STAUN>=1e5 real<STAUP>=1e5\n")
    head = transistor(False, 0.005, 0.2)
    jobs = {level: pool.submit(compare, folder, f"small signal {level}", head.replace("MODEL Region=Sub Fermi=false", f"{cards}MODEL Region=Sub Fermi=false Trap=true EB.Level={level}"),
                               dict(gate=0.8, drain=0.1, source=0.0, Body=0.0), step=0.05, rows=["drain", "source"], driven=["gate", "drain"], method=DDML1.replace("DDML1", "EBML3"),
                               title=f"small signal, EB.Level={level}") for level in ("TeTl", "Tl")}
    for level, job in jobs.items():
        _, _, Y = job.result()
        # the charge of the traps in the capacitance of the gate goes away between 1 Hz and 1 GHz
        assert abs(Y[0, 0, -1]) > 0, level


def test_hysteresis(folder, pool):
    """Window of VT against the rate of the gate: traps that empty in 0.4 s and fill in 10 us at the surface density of VT"""
    oxide, traps = 0.005, 5e11
    full = 1000 * Q * traps * oxide * 1e-4 / EPS_OX
    card = "test hysteresis vds=0.05 vgs.start=-1 vgs.stop=2 vgs.step=0.05 criterion=1e-7 rates={}"
    trap = f"trap type=interface charge=acceptor density={traps} energy=0.2 sigma=1e-20"
    jobs = [pool.submit(fab_test, folder, f"hyst{k}", transistor(False, oxide), card.format(rates), before)
            for k, (rates, before) in enumerate((("1e-2,1e5", trap), ("1e7,1e8", trap), ("1e5,1e9", "")))]
    holes = pool.submit(fab_test, folder, "hyst_pmos", transistor(True, oxide), "test hysteresis vds=-0.05 vgs.start=1 vgs.stop=-2 vgs.step=0.05 "
                        "criterion=1e-8 rates=1e5", trap.replace("acceptor", "donor").replace("0.2", "-0.2"))
    found = [job.result()[0][1]["result"] for job in jobs]
    holes = holes.result()[0][1]["result"]
    window = {row["rate_V_s"]: row["window_mV"] for result in found[:2] for row in result["per_rate"]}
    print("  window [mV] at the rate [V/s]:", ", ".join(f"{rate:g}: {value:.2f}" for rate, value in sorted(window.items())),
          f"; q N/C = {full:.1f} mV; without traps {found[2]['window_mV']:.3f} mV, at 1e9 V/s {found[2]['per_rate'][1]['window_mV']:.1f} mV of charging current; currents {max(r['kcl_error'] for r in found):.1e}")
    print(f"  PMOS at 1e5 V/s: {holes['window_mV']:.2f} mV")
    assert holes["status"] == "curve_ready" and abs(holes["window_mV"] - full) < 0.03 * full, holes        # also against the direction of the sweep
    assert abs(window[1e5] - full) < 0.02 * full, window
    assert abs(window[1e-2]) < 0.01 * full and abs(window[1e8]) < 0.25 * full and window[1e8] < window[1e7] < window[1e5], window
    assert "charging current" in found[2]["note"] and found[2]["window_rate_V_s"] == 1e5 and "note" not in found[0]
    assert abs(found[2]["window_mV"]) < 0.5 and max(r["kcl_error"] for r in found) < 1e-4


def test_bti(folder, pool):
    """Shift of a known damage, its power of the time and its activation energy; the same on two processes"""
    oxide = 0.005
    head = transistor(True, oxide, doping=2e17)
    card = "test bti vds=-0.05 vgs.stop=-2 vgs.stress=-4 vgs.step=0.1 times=100,1e5 criterion=1e-8 limit=0.02 "
    jobs = {"charge": pool.submit(fab_test, folder, "bti", head, card + "nit=0 temps=300,400"),
            "two": pool.submit(fab_test, folder, "bti2", head, card + "prefix=two nit=0", "", 2),
            "both": pool.submit(fab_test, folder, "bti3", head, card + "prefix=both"),
            "positive": pool.submit(fab_test, folder, "bti4", transistor(False, oxide, doping=2e17),
                                    card.replace("vds=-", "vds=").replace("vgs.stop=-", "vgs.stop=").replace("vgs.stress=-", "vgs.stress=")
                                    + "prefix=positive nf=1.35e11")}
    found = {name: [(work, m["result"]) for work, m in job.result()] for name, job in jobs.items()}
    (_, cold), (_, hot) = found["charge"]
    (_, two), (_, both), (_, positive) = found["two"][0], found["both"][0], found["positive"][0]
    expected = -1000 * Q * cold["dNf_cm2"] * oxide * 1e-4 / EPS_OX
    energy = log(hot["dVT_mV"] / cold["dVT_mV"]) / (1 / 300 - 1 / 400) * 8.617333e-5
    print(f"  bti: fixed charge {cold['dNf_cm2']:.3e} cm-2 at {cold['E_ox_MV_cm']:.2f} MV/cm shifts VT by {cold['dVT_mV']:.3f} mV (q N/C: {expected:.3f}), "
          f"time^{cold['n_time']:.4f}, {energy:.4f} eV; two processes {two['dVT_mV']:.3f} mV; with interface traps {both['dVT_mV']:.2f} mV, time^{both['n_time']:.3f}")
    assert abs(cold["dVT_mV"] / expected - 1) < 0.03 and abs(cold["n_time"] - reliability.NF_TIME) < 0.003
    assert abs(energy - reliability.NF_EA) < 0.01 and abs(two["dVT_mV"] - cold["dVT_mV"]) < 0.01
    assert both["dVT_mV"] < cold["dVT_mV"] and reliability.NF_TIME < both["n_time"] < reliability.NIT_TIME and both["dgm_pct"] < 0
    assert "lifetime_s" in both or "note" in both
    # a positive gate voltage traps electrons: the threshold of an NMOS goes up, by the same charge over capacitance
    expected = 1000 * Q * positive["dNf_cm2"] * oxide * 1e-4 / EPS_OX
    print(f"  bti: positive stress, {positive['dNf_cm2']:.3e} electrons per cm2 at {positive['E_ox_MV_cm']:.2f} MV/cm shift VT by {positive['dVT_mV']:+.3f} mV "
          f"(q N/C: {expected:+.3f})")
    assert positive["dNit_cm2"] == 0 and abs(positive["dVT_mV"] / expected - 1) < 0.03


def test_scattering(folder, pool):
    """New interface traps lower the mobility of IALM as measured: uniform damage in an NMOS of 2 um with 7.7 nm oxide, the change of
    1/mu per trap extracted as in Matsuoka et al., J. Appl. Phys. 78, 3252 (1995), Fig. 6, stress from the gate"""
    density, measured = np.array([2.25, 3.35, 4.45, 5.5, 6.65]) * 1e12, np.array([1.22, 1.0, 0.86, 0.79, 0.74]) * 1e-15
    capacitance, vds = EPS_OX / 7.7e-7, 0.05
    cards = "\n".join([sweep("drain", 0, vds, 0.05, "r1"), sweep("gate", 0, 3.6, 0.15, "fresh"), sweep("gate", 3.6, 0, -0.6, "r2"),
                       sweep("drain", vds, 0, -0.05, "r3"), sweep("gate", 0, -2, -0.5, "r4"), "AGING Type=Stress",
                       sweep("gate", -2, 0, 0.5, "r5"), sweep("drain", 0, vds, 0.05, "r6"), "AGING Type=Damage Nit=1e11 Nit.Power=0 Nit.Tox=0",
                       sweep("gate", 0, 3.6, 0.15, "aged")])

    def run(name, share, ranks):
        models = f"PMI Region=Sub Type=Mobility Model=IALM {share}\nMODEL Region=Sub ESurface=true\n"
        work = genius(folder, f"scatter_{name}", f"{transistor(False, 0.0077, 2.0, doping=1.5e17)}{models}SOLVE Type=Equilibrium\n{cards}\nEND\n",
                      ranks=ranks, timeout=500)
        curves = []
        for curve in ("fresh", "aged"):
            names, data = table(work / f"{curve}.dat")
            curves.append((column(names, data, r"Vapp\(gate"), abs(column(names, data, r"I\(drain"))))
        return curves

    jobs = {name: pool.submit(run, name, *how) for name, how in
            (("charge", ("real<AGED.N>=0", 1)), ("measured", ("", 1)), ("two", ("", 2)))}
    slopes, currents = {}, {}
    for name, job in jobs.items():
        (gate, fresh), (_, aged) = job.result()
        gm = np.gradient(fresh, gate)
        threshold = gate[gm.argmax()] - fresh[gm.argmax()] / gm.max() - vds / 2
        shift = np.interp(np.interp(threshold, gate, np.log(fresh)), np.log(aged), gate) - threshold
        inverse = [1 / np.interp(density, capacitance / Q * (gate - v - vds / 2), 2.0 * current / vds / np.maximum(capacitance * (gate - v - vds / 2), 1e-12))
                   for v, current in ((threshold, fresh), (threshold + shift, aged))]
        slopes[name], currents[name] = (inverse[1] - inverse[0]) / (capacitance / Q * shift), aged
    print("  scattering: change of 1/mu per trap [1e-15 V s]", np.round(1e15 * slopes["measured"], 2), "measured", 1e15 * measured,
          "charge alone", np.round(1e15 * slopes["charge"], 2))
    assert np.all(abs(slopes["measured"] / measured - 1) < 0.1), slopes
    assert np.all(slopes["charge"] < 0.75 * measured), slopes
    assert np.allclose(currents["two"], currents["measured"], rtol=1e-5)


def measured_nmos(length=0.7):
    """The LDD NMOS of Aminzadeh (Oregon State 1993): 15 nm oxide, drawn gate `length`, 0.4 um less between the junctions. Channel doping
    from VT, that of the extensions and their overlap from the substrate currents with ionization coefficients of the surface (Slotboom 1987);
    drain junction at x = 0.15 + length"""
    left, right, width = 0.35, 0.35 + length, 0.7 + length
    middle = (0.61 + right - 0.32) / 2
    segments = ((0, 0.3, 0.05, 0.01), (0.3, 0.61, 0.01, 0.01), (0.61, middle, 0.01, 0.03), (middle, right - 0.32, 0.03, 0.005),
                (right - 0.32, right + 0.08, 0.005, 0.005), (right + 0.08, width, 0.005, 0.05))
    junctions = "".join(f"PROFILE   Type=analytic Ion=Donor N.PEAK={peak} Y.CHAR={depth} X.MIN={x0:.4f} X.MAX={x1:.4f} X.CHAR={side}\n"
                        for peak, depth, side, x0, x1 in (("1E20", 0.07, 0.03, 0, left - 0.24), ("1E20", 0.07, 0.03, right + 0.24, width),
                                                          ("1.5E18", 0.162, 0.1215, 0, left), ("1.5E18", 0.162, 0.1215, right, width)))
    return """GLOBAL    TExternal=300 DopingScale=1e18 Z.Width=1.0
MESH      Type=S_Tri3
""" + "".join(f"X.MESH    WIDTH={b - a:.4f} H1={h1} H2={h2}\n" for a, b, h1, h2 in segments) + f"""Y.MESH    Y.TOP=-0.035 DEPTH=0.02 N.SPACES=2
Y.MESH    DEPTH=0.015 N.SPACES=4
Y.MESH    DEPTH=0.05 H1=0.0005 H2=0.004
Y.MESH    DEPTH=0.75 H1=0.004 H2=0.1
REGION    Label=Sub    Material=Si
REGION    Label=Ox     IY.MAX=6 Material=Ox
REGION    Label=LeftOx  X.MAX={left - 0.005} IY.MAX=6 Material=Ox
REGION    Label=RightOx X.MIN={right + 0.005} IY.MAX=6 Material=Ox
REGION    Label=source X.MAX=0.1 IY.MAX=6 Material=Elec
REGION    Label=drain  X.MIN={width - 0.1:.4f} IY.MAX=6 Material=Elec
REGION    Label=gate   X.MIN={left - 0.005} X.MAX={right + 0.005} IY.MAX=2 Material=Elec
FACE      Label=Body  Location=BOTTOM
DOPING    Type=analytic
PROFILE   Type=Uniform Ion=Acceptor N.PEAK=1e17 X.MIN=0 X.MAX={width} Y.TOP=0 Y.BOTTOM=1
{junctions}CONTACT   Type=GateContact ID=gate WorkFunction=4.17 Res=0 Cap=0 Ind=0
CONTACT   Type=OhmicContact ID=source Res=0 Cap=0 Ind=0
CONTACT   Type=OhmicContact ID=drain Res=0 Cap=0 Ind=0
BOUNDARY  Type=OhmicContact ID=Body Res=0 Cap=0 Ind=0
""" + "".join(f"BOUNDARY  Type=InsulatorInterface ID={name}_to_Sub QF=0\n" for name in ("Ox", "LeftOx", "RightOx")) + f"""MODEL Region=Sub Fermi=false
PMI Region=Sub Type=Mobility Model=IALM real<NINT>=2e11
MODEL Region=Sub ESurface=true
{DDML1}
"""


def test_aging_card(folder, pool):
    """AGING itself: hot carriers below nitride spacers, a gate oxide of 60 nm, electrons and holes as sources of their own, damage of a
    given peak, and a transient right after the damage"""
    bias = lambda gate, drain: "\n".join(["SOLVE Type=Equilibrium", sweep("gate", 0, gate, 0.25, "r"), sweep("drain", 0, drain, 0.25, "r")])  # noqa: E731
    thin = transistor(False, 0.005, ldd=2e18, spacer=True)
    nitride = re.sub(r"(Label=(?:Left|Right)Ox .*Material=)Ox", r"\1Nitride", thin)
    assert nitride.count("Nitride") == 2
    both = nitride + "MODEL Region=Sub II=Local II.Force=GradQf\n" + bias(1.5, 4)
    sources = [f"AGING Type=Stress HC.LambdaN={n} HC.LambdaP={p} out.prefix={name}" for name, n, p in
               (("all", "4.9e-7", "2.965e-7"), ("electrons", "4.9e-7", "1e-9"), ("holes", "1e-9", "2.965e-7"))]
    peak = ["AGING Type=Stress out.prefix=last", "AGING Type=Damage HC.Peak=3e11 HC.Power=0.3 out.prefix=peak",
            "AGING Type=Damage HC.Peak=3e11 HC.Power=0.3 HC.Max=1e11 out.prefix=capped"]
    wide = transistor(False, 0.06)
    # below threshold the traps take longer than 1e-9 s to fill: the current is then near that of the steady state only if they start filled
    after = "\n".join(["SOLVE Type=Equilibrium", sweep("gate", 0, -2, -0.25, "r"), "AGING Type=Stress", sweep("gate", -2, 0.1, 0.25, "r"),
                       sweep("drain", 0, 0.05, 0.05, "fresh"), "AGING Type=Damage Nit=1e12 Nit.Power=0 Nit.Tox=0"])
    pulse = ("VSOURCE Type=VDC ID=G Tdelay=0 Vconst=0.1\nVSOURCE Type=VDC ID=D Tdelay=0 Vconst=0.05\nATTACH Electrode=gate VApp=G\nATTACH Electrode=drain VApp=D\n"
             "SOLVE Type=TRANSIENT TS=BDF2 TStart=0 TStep=1e-12 TStop=1e-9 out.prefix=tr")
    decks = {"both": both + "\n" + "\n".join(sources + peak), "wide": wide + bias(20, 0.05).replace("0.250000 VStop=20", "1.0 VStop=20") + "\nAGING Type=Stress out.prefix=s",
             "pulse": transistor(False, 0.005) + after + "\n" + pulse, "steady": transistor(False, 0.005) + after + "\n" + sweep("drain", 0.05, 0.05, 1, "dc")}
    works = {name: job.result() for name, job in {name: pool.submit(genius, folder, "aging " + name, deck + "\nEND\n") for name, deck in decks.items()}.items()}

    def read(name, file, *columns):
        names, data = table(works[name] / f"{file}.dat")
        assert np.isfinite(data).all(), (name, file)
        return [data[:, names.index(c)] for c in columns]
    hot = {name: read("both", name, "I_hot [A/cm]")[0] for name in ("all", "electrons", "holes")}
    x, _ = read("both", "all", "x [um]", "E_ox [V/cm]")
    spacer = hot["all"][x > 0.82].max()
    added = np.abs(hot["electrons"] + hot["holes"] - hot["all"]).max() / hot["all"].max()
    print(f"  ageing card: below the nitride spacer up to {spacer:.1e} A/cm of hot carriers, {hot['all'].max():.1e} in all; holes {hot['holes'].max():.1e}; "
          f"both against their sum {added:.1e}")
    assert spacer > 0.01 * hot["all"].max() and added < 1e-6 and 0 < hot["holes"].max() < hot["electrons"].max()
    traps, capped = (read("both", name, "dNit [cm-2]")[0] for name in ("peak", "capped"))
    last = read("both", "last", "I_hot [A/cm]")[0]
    assert abs(traps.max() / 3e11 - 1) < 1e-6 and abs(capped.max() / 1e11 - 1) < 1e-6, (traps.max(), capped.max())
    assert np.allclose(traps, 3e11 * (last / last.max()) ** 0.3, rtol=1e-5)
    x, field, thickness = read("wide", "s", "x [um]", "E_ox [V/cm]", "Insulator [nm]")
    middle = np.argmin(abs(x - 0.55))
    print(f"  ageing card: 60 nm oxide at 20 V: {field[middle] / 1e6:.3f} MV/cm through {thickness[middle]:.1f} nm")
    assert abs(thickness[middle] - 60) < 0.1 and 2.9 < abs(field[middle]) / 1e6 < 3.4
    below = read("wide", "s", "Below gate")[0] > 0
    order = np.argsort(x)
    edge = np.interp([0.28, 0.24], x[order], abs(field)[order]) / abs(field[middle])
    print(f"  ageing card: that gate covers {x[below].min():.3f} to {x[below].max():.3f} um (drawn 0.28 to 0.82); field at its edge and 40 nm beside it {edge[0]:.2f} and {edge[1]:.2f} of the middle")
    assert abs(x[below].min() - 0.28) < 0.02 and abs(x[below].max() - 0.82) < 0.02 and 0.4 < edge[1] < edge[0] < 1, edge
    currents = []
    for name, file in (("pulse", "tr"), ("steady", "dc"), ("steady", "fresh")):     # of the source: the gate charges mostly the drain
        names, data = table(works[name] / f"{file}.dat")
        currents.append(abs(column(names, data, r"I\(source")[-1]))
    print("  ageing card: source current 1 ns after the damage {:.2e} A, in the steady state {:.2e} A, before it {:.2e} A".format(*currents))
    assert currents[2] > 5 * currents[1] and 0.4 < currents[0] / currents[1] < 1.1, currents


def test_high_k(folder, pool):
    """A gate on SiO2 and HfO2: the field of the SiO2 follows from the two thicknesses and permittivities, as with the single oxide of the same
    capacitance; bti and tddb work there, and the gate current says that it does not. Between nitride spacers a single oxide has the field of its middle"""
    def stack(p):
        text, mark = transistor(p, 0.005), "REGION    Label=source"
        assert text.count(mark) == 1
        return text.replace(mark, "REGION    Label=Hk     X.MIN=0.28 X.MAX=0.82 IY.MIN=2 IY.MAX=4 Material=HfO2\n" + mark)
    same = 0.0025 + 0.0025 * 3.9 / 22                  # um of SiO2 with the capacitance of the two layers
    spacers = re.sub(r"(Label=(?:Left|Right)Ox .*Material=)Ox", r"\1Nitride", transistor(False, 0.005, ldd=2e18, spacer=True))
    stress = "SOLVE Type=Equilibrium\n" + sweep("gate", 0, 2, 0.5, "r") + "\nAGING Type=Stress out.prefix=s\nEND\n"
    tunneling = add_leakage(stack(False), "Sub", DeviceModels(gate_tunneling="direct"))
    # a gate drawn as a line over a part of the stack: the paths around its edge are no gate current either
    line = (CAPACITOR.replace("WIDTH=0.1 N.SPACES=1", "WIDTH=0.1 N.SPACES=40").replace("TExternal=700 DopingScale=1e16", "TExternal=300 DopingScale=1e18")
            .replace("FACE      Label=gate Location=TOP", "REGION    Label=Hk  IY.MAX=1 Material=HfO2\nFACE      Label=gate Location=TOP X.MIN=0.04 X.MAX=0.06")
            .format(model="", traps="", solver="DDML1", scheme="BDF2").split("SOLVE     Type=EQUILIBRIUM")[0])
    assert "Label=Hk" in line and "X.MIN=0.04 X.MAX=0.06" in line
    decks = {"stack": (stack(False) + stress, 1), "stack on two": (stack(False) + stress, 2), "single oxide": (transistor(False, round(same, 7)) + stress, 1),
             "spacers": (spacers + stress, 1), "thin": (transistor(False, 0.005) + stress, 1), "tunneling": (tunneling + stress, 1),
             "line": (add_leakage(line.replace("MODEL     Region", "MODEL Region"), "Sub", DeviceModels(gate_tunneling="direct")) + stress, 1)}
    jobs = {name: pool.submit(genius, folder, f"high-k {name}", deck, ranks=n) for name, (deck, n) in decks.items()}
    tests = [pool.submit(fab_test, folder, "bti_high_k", stack(True), "test bti vds=-0.05 vgs.stop=-2 vgs.stress=-3 vgs.step=0.1 times=100 criterion=1e-8 nit=0"),
             pool.submit(fab_test, folder, "tddb_high_k", stack(False), "test tddb vgs.stress=2,4")]
    field, said, extra = {}, {}, {}
    for name, job in jobs.items():
        names, data = table(job.result() / "s.dat")
        x, E, below, length = (data[:, names.index(c)] for c in ("x [um]", "E_ox [V/cm]", "Below gate", "Length [um]"))
        field[name] = E[np.argmin(abs(x - (0.05 if name == "line" else 0.55)))] / 1e6
        said[name] = "lies behind a second insulator" in (job.result() / "ac.inp.log").read_text(errors="replace")
        if name in ("spacers", "thin"):
            extra[name] = (x, E, below, length)
        if name == "line":
            assert 0.035 < x[below > 0].min() < 0.045 and 0.055 < x[below > 0].max() < 0.065, x[below > 0]
    # symmetric nitride spacers meeting SiO2 at the gate edges: no eps_nit/eps_ox corner spike or area loss
    sx, sE, sbelow, sL = extra["spacers"]
    tx, tE, tbelow, tL = extra["thin"]
    left_c = sE[np.argmin(abs(sx - 0.277))]
    right_c = sE[np.argmin(abs(sx - 0.823))]
    assert abs(left_c / right_c - 1) < 1e-4, (left_c, right_c)
    assert abs(abs(sE[sbelow > 0]).max() / abs(tE[tbelow > 0]).max() - 1) < 0.02, (abs(sE[sbelow > 0]).max(), abs(tE[tbelow > 0]).max())
    assert abs(sL.sum() / tL.sum() - 1) < 1e-4, (sL.sum(), tL.sum())
    (_, bti), = tests[0].result()
    (_, tddb), = tests[1].result()
    bti, tddb = bti["result"], tddb["result"]
    expected = -1000 * Q * bti["dNf_cm2"] * same * 1e-4 / EPS_OX
    print("  high-k: field of the SiO2 at 2 V " + ", ".join(f"{name} {value:.3f}" for name, value in field.items()) + f" MV/cm; bti: {bti['dVT_mV']:.2f} mV "
          f"(q N/C {expected:.2f}); tddb: {tddb['status']}, {tddb['E_ox_MV_cm']:.2f} MV/cm at 4 V")
    assert abs(field["stack"] / field["single oxide"] - 1) < 2e-3 and abs(field["stack on two"] / field["stack"] - 1) < 1e-6
    assert abs(field["spacers"] / field["thin"] - 1) < 1e-3 and field["line"] > 1
    assert said["tunneling"] and said["line"] and not said["stack"], said
    assert bti["status"] == tddb["status"] == "curve_ready" and abs(bti["dVT_mV"] / expected - 1) < 0.03, (bti, tddb)


def test_hci(folder, pool):
    """Loss of current, shift of VT and profile of the damage against the transistor the law was fitted to, and the length it was not
    fitted to; more loss with source and drain exchanged; the same hot carriers and the same current on three processes"""
    card = ("test hci vds=0.1 vds.high=5.5 vgs.stop=5.5 vds.stress=7 vgs.stress=1.5 vgs.step=0.25 ramp=0.5 times=2e4 measured=1 "
            "measured.time=1e4 limit=10")
    stress = "\n".join(["SOLVE Type=Equilibrium", sweep("gate", 0, 1.5, 0.25, "r"), sweep("drain", 0, 7, 0.5, "r"), "AGING Type=Stress out.prefix=s"])
    jobs = [pool.submit(fab_test, folder, "hci", measured_nmos(), card),
            pool.submit(fab_test, folder, "hci_low", measured_nmos(), card.replace("stress=7 ", "stress=6 ").replace(" measured=1 measured.time=1e4", "")),
            pool.submit(fab_test, folder, "hci_long", measured_nmos(0.8), card)]
    ranks = [pool.submit(genius, folder, f"hci ranks {n}", measured_nmos() + stress, ranks=n) for n in (1, 3)]
    ((work, measurement),), ((low, second),), ((long, _),) = (job.result() for job in jobs)
    result = measurement["result"]
    loss = [-float((place / "hci_shift.csv").read_text().splitlines()[1].split(",")[5]) for place in (work, low, long)]
    names, data = table(low / "hci_t01_damage.dat")           # the profile was measured after 6 V
    x, traps = (data[:, names.index(name)] for name in ("x [um]", "dNit [cm-2]"))
    order = np.argsort(x)
    x, traps = x[order], traps[order]
    inside = np.interp([0.85 - 0.083, 0.85 - 0.045], x, traps)
    hot, on = [], []
    for job in ranks:
        names, data = table(job.result() / "r.dat")
        on.append(column(names, data, r"I\(drain")[-1])
        names, data = table(job.result() / "s.dat")
        hot.append(data[:, names.index("I_hot [A/cm]")])
    spread = np.abs(hot[1] / hot[0] - 1)[hot[0] > 1e-6 * hot[0].max()].max()
    print(f"  hci: loss of saturation current after 2e4 s at 7 V {loss[0]:.2f} % (measured 1.72), at 6 V {loss[1]:.2f} % (0.92), 0.8 um at 7 V "
          f"{loss[2]:.2f} % (1.01, not in the fit); traps at 6 V 83 and 45 nm from the junction {inside[0]:.2e} and {inside[1]:.2e} cm-2 (measured 5.8e10, 1.6e11), "
          f"largest {traps.max():.2e} at {x[traps.argmax()] - 0.85:+.3f} um\n  hci: after 10 years saturation {result['dIdsat_pct']:.2f} %, reversed "
          f"{result['dIdsat_rev_pct']:.2f} %; life at 5.5 V {result['life_ratio']:.3g} times that at 7 V; three processes differ by {spread:.1e}, "
          f"in the drain current by {abs(on[1] / on[0] - 1):.1e}")
    assert all(1 / 1.4 < a / b < 1.4 for a, b in zip(loss, (1.72, 0.92, 1.005))), loss
    assert all(1 / 2 < a / b < 2 for a, b in zip(inside, (5.8e10, 1.61e11))), inside
    assert 0 < x[traps.argmax()] - 0.85 < 0.15 and traps[x < 0.5].max() < 1e-3 * traps.max() and spread < 1e-3 and abs(on[1] / on[0] - 1) < 1e-5
    assert abs(result["lifetime_s"] / (1e4 * 10 ** (1 / reliability.HC_POWER) * result["life_ratio"]) - 1) < 1e-9 and result["life_ratio"] > 3
    assert "lifetime_s" not in second["result"] and "other technologies" in second["result"]["note"]
    assert result["dIdsat_rev_pct"] < result["dIdsat_pct"] < 0


def test_processed(folder, pool):
    """The four tests on transistors from SUPREM: 0.4 um polysilicon gate on 10 nm oxide, nitride spacers, lightly doped drains,
    silicide, `regrid device`, exported as by Wafer Fab"""
    spacer = "deposit oxide thick=0.08 divisions=4\netch oxide dry thick=0.085\n"
    assert spacer in PROCESS and "structure outfile=m.str" in PROCESS
    process = PROCESS.replace(spacer, "deposit nitride thick=0.08 divisions=4\netch nitride dry thick=0.085\n").replace(
        "structure outfile=m.str", "regrid device\nstructure outfile=m.str")
    made = folder / "processed"
    made.mkdir()
    for job in [pool.submit(run_suprem, process.format(**TYPES[kind]), made / kind) for kind in TYPES if not (made / kind).mkdir()]:
        job.result()

    def run(kind, card, before="", **options):
        deck = device_deck.parse(f"{before}\nCONTACT Type=OhmicContact ID=x\n{card}")
        test = deck.tests[0]
        exported = processed_transistor(made, kind, name=test["kind"], traps=deck.models.traps, **options)
        head, tail = exported.read_text(encoding="utf-8").split("SOLVE Type=EQUILIBRIUM")
        (_, content), = implant_study.test_contents(test["kind"], test["values"], test["cards"], head, "", deck.models, ("Silicon",), "body", end=tail)
        work = genius(exported.parent, ".", content, timeout=900)
        assert not electrical.collect_measurements(work, work / "ac.inp", "Completed"), card
        return work, json.loads((work / f"{test['values']['prefix']}.measurement.json").read_text(encoding="utf-8"))["result"]

    jobs = {"hysteresis": ("NMOS", "test hysteresis vds=0.05 vgs.start=-1 vgs.stop=2 vgs.step=0.05 criterion=1e-7 rates=1e-2,1e5",
                           "trap type=interface charge=acceptor density=2e11 energy=0.2 sigma=1e-20"),
            "hci": ("NMOS", "test hci vds=0.1 vds.high=3.3 vgs.stop=3 vds.stress=5 vgs.stress=2 vgs.supply=1.5 vgs.step=0.25 ramp=0.25 times=1e3 "
                    "measured=5 measured.time=1e4"),
            "bti": ("PMOS", "test bti vds=-0.05 vgs.stop=-2 vgs.stress=-6 vgs.step=0.1 times=100,1e5 criterion=1e-8 limit=0.02"),
            "tddb": ("NMOS", "test tddb vgs.stress=5,8,11 width=10 area=0.1")}
    found = {name: pool.submit(run, *how) for name, how in jobs.items()}
    found = {name: job.result() for name, job in found.items()}
    window = {row["rate_V_s"]: row["window_mV"] for row in found["hysteresis"][1]["per_rate"]}
    work, hot = found["hci"]
    names, data = table(work / "hci_stress.dat")
    x, carriers = (data[:, names.index(name)] for name in ("x [um]", "I_hot [A/cm]"))
    (_, stress), (_, breakdown) = found["bti"], found["tddb"]
    names, data = table(found["tddb"][0] / "tddb_v03.dat")
    thickness = data[np.argmin(abs(data[:, names.index("x [um]")])), names.index("Insulator [nm]")]
    full = 1000 * Q * 2e11 * 1e-7 * thickness / EPS_OX
    print(f"  from SUPREM: window {window[1e5]:.1f} mV at 1e5 V/s, {window[1e-2]:.2f} at 1e-2 (q N/C {full:.1f}); hot carriers cost {-hot['dIdsat_pct']:.1f} % of the "
          f"saturation current in 10 years, {-hot['dIdsat_rev_pct']:.1f} % reversed, most of them arrive at x = {x[carriers.argmax()]:.3f} um (gate edge 0.2), life {hot['life_ratio']:.3g} times longer "
          f"at 3.3 V\n  from SUPREM: bias stress at {stress['E_ox_MV_cm']:.1f} MV/cm shifts VT by {stress['dVT_mV']:.1f} mV; oxide of {thickness:.1f} nm, "
          f"{breakdown['E_ox_MV_cm']:.1f} MV/cm at 11 V, 10 years at {breakdown.get('V10y_E_V', float('nan')):.2f} V")
    assert abs(window[1e5] / full - 1) < 0.05 and abs(window[1e-2]) < 0.03 * full, window
    assert hot["status"] == "curve_ready" and hot["dIdsat_rev_pct"] < hot["dIdsat_pct"] < 0 and hot["life_ratio"] > 10 and hot["lifetime_s"] > 0, hot
    assert 0.15 < x[carriers.argmax()] < 0.25 and carriers[x < 0].max() < 1e-4 * carriers.max(), x[carriers.argmax()]
    assert hot["dNit_cm2"] == 1e13 and "the traps reach max=" in hot["note"], hot             # far beyond the transistor the law was fitted to
    assert stress["status"] == "curve_ready" and stress["dVT_mV"] < 0 and 4 < stress["E_ox_MV_cm"] < 8, stress
    assert breakdown["status"] == "curve_ready" and 9 < breakdown["E_ox_MV_cm"] < 14 and breakdown["points"] == 3, breakdown


def test_tddb(folder, pool):
    """The lives of the laws against measurements, the weakest-link rule, and the life of a uniform oxide from Genius' field"""
    # median lives of 22 nm oxide (Suehle, NIST 2001: the fit) and of Sandia's 1993 oxide at 1.07e-3 cm2 (blind), by slope and energy only
    life, device = reliability.ln_median_life, reliability.ln_device_life
    slope = [(life("e", 8, t) - life("e", 9, t)) / log(10) for t in (398.15, 473.15)]
    energy = [-(life("e", f, 400) - life("e", f, 410)) / (1 / 410 - 1 / 400) * 8.617333e-5 for f in (8, 11)]
    print(f"  tddb: {slope[0]:.2f} and {slope[1]:.2f} decades per MV/cm at 125 and 200 C, activation energy {energy[0]:.2f} eV at 8 and {energy[1]:.2f} eV at 11 MV/cm")
    assert 1.2 < slope[1] < slope[0] < 1.7 and abs(energy[0] - 0.81) < 0.01 and abs(energy[1] - 0.443) < 0.01
    one = device("e", [8.0], [1e-3], 400, 2.0)
    assert abs(one - (life("e", 8, 400) - log(log(2)) / 2)) < 1e-9
    assert abs(device("e", [8.0] * 4, [25e-3] * 4, 400, 2.0) - one + log(10)) < 1e-9                       # 100 times the area
    assert abs(device("1/e", [9.0, 1.0], [1e-3, 1e-3], 400, 2.0) - device("1/e", [9.0], [1e-3], 400, 2.0)) < 1e-6
    assert 1e3 < life("1/e", 0.1, 300) - life("1/e", 0.2, 300) < 2e3                                       # exp() of these has no number
    card = "test tddb vgs.stress=4,7,10 width=10 area=0.1 weibull=2 ppm=100"
    (work, measurement), = pool.submit(fab_test, folder, "tddb", transistor(False, 0.01), card, "physics temp=398").result()
    result = measurement["result"]
    names, data = table(work / "tddb_v03.dat")
    middle = np.argmin(abs(data[:, names.index("x [um]")] - 0.55))
    field = abs(data[middle, names.index("E_ox [V/cm]")]) / 1e6
    alone = exp(device("e", [field], [0.1], 398, 2.0))
    print(f"  tddb: {field:.3f} MV/cm in mid-channel at 10 V; life {result['t63_E_s']:.3g} s, {alone:.3g} s with that field everywhere; 10 years at "
          f"{result.get('V10y_E_V', float('nan')):.2f} V (E) and {result.get('V10y_1E_V', float('nan')):.2f} V (1/E)")
    assert result["T_K"] == 398 and 9 < field < 10.5 and 0.2 < result["t63_E_s"] / alone < 1.5
    assert abs(result["t_ppm_E_s"] / result["t63_E_s"] - 0.01) < 1e-4 and 4.3 < result["V10y_E_V"] < 5.7


def test_cards():
    """The trap card: levels, tails, its form, and what is refused; the forms of the tests give cards that parse"""
    deck = device_deck.parse("physics dit=1e11\nCONTACT Type=OhmicContact ID=x\ntrap type=bulk charge=donor density=1e16 energy=-0.2 sigman=1e-16\n"
                             "trap shape=tail density=1e13 width=0.05\ntest transfer vds=0.05 vgs.stop=2\n")
    level, tail = deck.models.traps
    assert (level.type, level.sigma_n, level.sigma_p, tail.charge) == ("bulk", 1e-16, None, "acceptor")
    parts = tail.levels()
    assert abs(sum(d for _, d in parts) / (1e13 * 0.05 * (1 - exp(-8))) - 1) < 1e-9
    assert abs(sum(e * d for e, d in parts) / sum(d for _, d in parts) - (0.56 - 0.05)) < 2e-3 and parts[0][0] > parts[-1][0]
    cards = level.cards("Sub", ["Ox_to_Sub", "Ox_to_Poly"]) + tail.cards("Sub", ["Ox_to_Sub", "Ox_to_Poly"])
    assert "string<Type>=Bulk" in cards[0] and "double<sigman>=1e-16" in cards[0] and all("Ox_to_Sub" in c for c in cards[1:]) and len(cards) == 1 + len(parts)
    for text, words in (("trap type=bulk", "density"), ("trap density=1e11 energy=0.7", "midgap"), ("trap density=1e11 colour=red", "colour"),
                        ("trap density=1e11 charge=neutral", "acceptor or donor"), ("test transfer vds=0.05 vgs.stop=2\ntrap density=1e11", "before the first test"),
                        ("physics traps=1", "traps"), ("test bti vds=0.05 vgs.stop=2 vgs.stress=3", "constants of your process"), ("test bti vds=0.05 vgs.stop=2 vgs.stress=0", "not 0"),
                        ("test bti vds=-0.05 vgs.stop=-2 vgs.stress=-3 nit.tox=-1", "nit.tox="), ("test bti vds=-0.05 vgs.stop=-2 vgs.stress=-3 nf.field=0", "nf.field="), ("test hci vds=0.05 vds.high=3 vgs.stop=3 vds.stress=2 vgs.stress=1", "grow in this order"), ("test tddb vgs.stress=-1,2", "one sign"),
                        ("trap density=1e11 sigma=0", "never filled"), ("trap density=1e11 sigman=0 sigmap=0", "never filled"),
                        ("test hci vds=0.05 vds.high=3 vgs.stop=3 vds.stress=5 vgs.stress=-1", "sign of vds"),
                        ("test hci vds=0.05 vds.high=3 vgs.stop=3 vds.stress=5 vgs.stress=5", "vgs.supply="),
                        ("test bti vds=-0.05 vgs.stop=-2 vgs.stress=-3 nit.time=2", "between 0 and 1"),
                        ("test tddb vgs.stress=5 law.e=1,2", "three constants")):
        try:
            deck = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + text + ("" if "test " in text else "\ntest transfer vds=0.05 vgs.stop=2"))
            electrical.measurement_cards(deck.tests[0]["kind"], deck.tests[0]["values"])
        except ValueError as error:
            assert words in str(error), (text, error)
        else:
            raise AssertionError(text + " was accepted")
    assert genius_specs.trap_card({"density": "1e11"}) == "trap type=interface charge=acceptor density=1e11 energy=0 sigma=1e-15"
    one_way = genius_specs.trap_card({"density": "1e11", "sigman": "1e-16", "sigmap": "0"})
    assert one_way.endswith("sigma=1e-15 sigman=1e-16 sigmap=0"), one_way
    device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + one_way + "\ntest transfer vds=0.05 vgs.stop=2")
    assert "width=0.1" in genius_specs.trap_card({"density": "1e13", "shape": "tail", "width": "0.1"})
    for kind in ("hysteresis", "bti", "hci", "tddb"):
        for device in ("nmos", "pmos"):
            form = genius_specs.test_form(kind, device)
            card = genius_specs.test_card(kind, {f["name"]: f["default"] for f in form["fields"]})
            test = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + card).tests[0]
            electrical.measurement_cards(test["kind"], test["values"])
    # the constants of the laws reach Genius' cards
    def cards_of(card):
        test = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + card).tests[0]
        return electrical.measurement_cards(test["kind"], {**test["values"], "ambient": "300"})
    hci = "test hci vds={0}0.05 vds.high={0}5 vgs.stop={0}3 vds.stress={0}6 vgs.stress={0}1.5 "
    text = cards_of(hci.format("") + "energy=3.2 lambda=5e-7 reach=2e-6 relax=0 max=5e12 power=0.3 vgs.supply=2")
    assert "HC.Energy=3.2 HC.LambdaN=5e-07 HC.LambdaP=3.025e-07 HC.Reach=2e-06 HC.Relax=0 " in text and "HC.Power=0.3 HC.Max=5e+12" in text, text
    assert "HC.LambdaN=4.9e-07 HC.LambdaP=2.9645e-07 HC.Reach=9e-07 HC.Relax=6.5e-06" in cards_of(hci.format("-")), cards_of(hci.format("-"))
    text = cards_of("test bti vds=-0.05 vgs.stop=-2 vgs.stress=-3 times=1 nf=1e12 nf.time=0.2 nf.ea=0 nit=1e12 nit.time=0.3 nit.ea=0 field.power=2")
    assert "Nf=1e+12 Nf.Power=2 Nit=1e+12 Nit.Power=2 Nit.Tox=1" in text and "Field=" not in text, text
    text = cards_of("test bti vds=0.05 vgs.stop=2 vgs.stress=3 times=1 nit=1e12 nit.ea=0 nf.field=3 nit.field=4")
    assert "AGING Type=Damage Field=Positive Nf=0 Nf.Power=3 Nit=1e+12 Nit.Power=4 Nit.Tox=0" in text, text
    text = cards_of("test bti vds=0.05 vgs.stop=2 vgs.stress=3 times=1 nit=1e12 nit.ea=0 nit.tox=1")
    assert "Nit.Tox=1" in text, text
    hot = "test tddb vgs.stress=5,6 law.1e=-11,250,{}"
    for delta, accepted in (("0.06", True), ("0.07", False)):                         # life must fall with the field at 500 K
        test = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + hot.format(delta)).tests[0]
        try:
            electrical.measurement_cards(test["kind"], {**test["values"], "ambient": "500"})
        except ValueError as error:
            assert not accepted and "grow with the field at 500 K" in str(error), error
        else:
            assert accepted, delta
    print("  cards: trap levels and tails, refusals, forms of the four tests")


def write_table(path, columns):
    """A Genius table of {name: values}"""
    rows = ["# Variables: ", *(f"#\t{k}\t{name}" for k, name in enumerate(columns, 1)), ""]
    path.write_text("\n".join(rows + ["\t".join(f"{v:.10e}" for v in row) for row in zip(*columns.values())]) + "\n", encoding="utf-8")


def made_up(folder, card, shift, *, curves=None, cut=None, change=None):
    """The result of an ageing test from tables made here: exponential transfer curves with VT at -0.4 V (PMOS) or 0.4 V, moved by
    shift(time). curves: how many of them Genius finished (the fresh one counts); cut: the last one ends at this share of its sweep; change:
    does something to the tables."""
    test = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + card).tests[0]
    text = electrical.measurement_cards(test["kind"], {**test["values"], "ambient": "300"})
    meta = implant_study.specification(text)
    for old in folder.iterdir():
        old.unlink()
    (folder / "d.inp").write_text("GLOBAL TExternal=300\n" + text, encoding="utf-8")
    prefix, sign = meta["prefix"], 1 if meta["Vds_V"] > 0 else -1
    sweeps = re.findall(rf"VScan=(\w+) VStart=(\S+) VStep=\S+ VStop=(\S+) out.prefix=({prefix}_(?:fresh|t\d\d)\w*)$", text, re.M)
    done = len(meta["times"]) + 1 if curves is None else curves
    for contact, start, stop, name in sweeps:
        k = 0 if "_fresh" in name else int(name.split("_t")[1][:2])
        if k >= done:
            continue
        share = cut if cut and k == done - 1 else 1.0
        volts = np.linspace(float(start), float(start) + share * (float(stop) - float(start)), 41)
        moved = shift(meta["times"][k - 1]) if k else 0.0
        bias = {"drain": meta["Vds_V"] if contact == "gate" else 0.0, "gate": 3.0 * sign, "source": 0.0}
        columns = {f"Vapp({c}) [V]": volts if c == contact else np.full(41, bias[c]) for c in bias}
        drive = sign * columns["Vapp(gate) [V]"] - 0.4 - moved
        current = 1e-5 * np.where(drive < 0, np.exp(np.minimum(drive, 0) / 0.035), 1 + np.maximum(drive, 0) / 0.035)
        write_table(folder / f"{name}.dat", {**columns, **{f"I({c}) [A]": current for c in ("drain", "source")}})
    names = ("x [um]", "E_ox [V/cm]", "F_hot [V/cm]", "I_hot [A/cm]", "dNf [cm-2]", "dNit [cm-2]", "Length [um]", "Insulator [nm]", "Below gate")
    # the damage at which voltages are compared costs as much as 0.01 V at the supply, and as much as the shift of its time under the stress
    compared = exp(log(meta["supply"]["peak_cm2"] / meta["rate"]) / meta["power"] - log(1e-8)) if "supply" in meta else 0
    for file, moved in ((meta["supply"]["file"], 0.01), (meta["matched"], shift(compared))) if "supply" in meta else ():
        volts = np.linspace(meta["Vds_V"], meta["Vdd_V"], 41)
        write_table(folder / file, {"Vapp(drain) [V]": volts, "I(drain) [A]": np.full(41, 1e-5 * (1 + (3.0 - 0.4 - moved) / 0.035))})
    for name, hot in (("stress", 1e-8), ("supply", 1e-11), *((f"t{k:02}_damage", 1e-8) for k in range(1, done))):
        write_table(folder / f"{prefix}_{name}.dat", dict(zip(names, ([v] for v in (0.5, -5e6, 3e5, hot, 1e11, 1e11, 0.1, 2.5, 1)))))
    if change:
        change(folder)
    electrical.collect_measurements(folder, folder / "d.inp", "Completed" if curves is None and cut is None else "Failed")
    return json.loads((folder / f"{prefix}.measurement.json").read_text(encoding="utf-8"))["result"]


def test_reports():
    """What bti and hci say after a run that stopped early, for sweeps in any direction, and for a PMOS under hot carriers. No Genius"""
    law, ten = (lambda t: 0.004 * t**0.15), reliability.TEN_YEARS
    bti = "test bti vds=-0.05 vgs.stress=-3 times=1,100,1e4 limit=0.05 vgs.start={} vgs.stop={}"
    after = {"dVT_mV", "dgm_pct", "dIon_pct", "dNf_cm2", "dNit_cm2", "dIdlin_pct", "dIdsat_pct", "dIdsat_rev_pct"}
    with tempfile.TemporaryDirectory(prefix="reports-") as name:
        folder = Path(name)
        for start, stop in ((0, -2), (1, -1), (1.5, -1)):          # the off state first, also at the larger voltage
            whole = made_up(folder, bti.format(start, stop), law)
            rows = [[float(x) for x in line.split(",")] for line in (folder / "bti_shift.csv").read_text().splitlines()[1:]]
            assert whole["status"] == "curve_ready" and "note" not in whole and all(abs(row[1] + 1000 * law(row[0])) < 1.5 for row in rows), (start, stop, rows)
            assert abs(whole["dVT_mV"] + 1000 * law(ten)) < 1.5 and 0.5 < whole["lifetime_s"] / (0.05 / 0.004) ** (1 / 0.15) < 2, whole
        for how in ({"curves": 4}, {"cut": 0.5}):                   # no curve at ten years, and half of one
            early = made_up(folder, bti.format(0, -2), law, **how)
            assert early["status"] == "stopped_early" and not after & early.keys() and "lifetime_s" not in early, early
            assert "did not finish the curves after 10 years" in early["note"] and "not reached in 10000 s" in early["note"], early
        longer = made_up(folder, bti.format(0, -2).replace("1e4", "1e4,1e10"), law)
        assert abs(longer["dVT_mV"] + 1000 * law(ten)) < 1.5, longer           # not that after 1e10 s
        assert made_up(folder, bti.format(0, -2), law, curves=1) == {"status": "no_curve"}
        hci = "test hci vds={0}0.05 vds.high={0}5 vgs.stop={0}3 vds.stress={0}6 vgs.stress={0}1.5 times=1,1e4 measured=1 measured.time=1e4"
        whole = made_up(folder, hci.format(""), law)
        assert whole["status"] == "curve_ready" and {"dIdsat_pct", "life_ratio", "lifetime_s"} <= whole.keys(), whole
        # the same loss of current: 0.01 V is reached after (0.01/0.004)^(1/0.15) s of stress
        supply = (reliability.HC_COMPARED / reliability.HC_RATE) ** (1 / reliability.HC_POWER) / 1e-11
        assert abs(log(whole["life_ratio"] / (supply / 2.5 ** (1 / 0.15)))) < 0.05, whole
        for how in ({"curves": 3}, {"cut": 0.5}):
            early = made_up(folder, hci.format(""), law, **how)
            assert early["status"] == "stopped_early" and not after & early.keys() and abs(early["life_ratio"] / whole["life_ratio"] - 1) < 1e-9, early
        holes = made_up(folder, hci.format("-"), law)
        assert not {"life_ratio", "lifetime_s"} & holes.keys() and "PMOS" in holes["note"] and "dNit_cm2" in holes, holes
        cards = (folder / "d.inp").read_text(encoding="utf-8")
        assert set(re.findall(r"HC.LambdaP=(\S+)", cards)) == {f"{0.605 * reliability.HC_LAMBDA:g}"} and "out.prefix=hci_supply" not in cards, cards[-600:]
        # no shift at all, and then more than the limit: no slope to find the time from, but it was reached
        sudden = made_up(folder, bti.format(0, -2), lambda t: 0.0 if t < 50 else 0.1)
        assert "lifetime_s" not in sudden and "is reached between 1 s and 100 s" in sudden["note"], sudden
        thick = made_up(folder, bti.format(0, -2), law, change=lambda f: [p.write_text(p.read_text().replace(f"{2.5:.10e}", f"{12:.10e}")) for p in f.glob("*_stress.dat")])
        assert "not checked at 12 nm" in thick["note"]
        no_nit = made_up(folder, bti.format(0, -2) + " nit=0", law, change=lambda f: [p.write_text(p.read_text().replace(f"{2.5:.10e}", f"{12:.10e}")) for p in f.glob("*_stress.dat")])
        assert "note" not in no_nit, no_nit
        empty_bti = made_up(folder, bti.format(0, -2), law, change=lambda f: (f / "bti_stress.dat").write_text("", encoding="utf-8"))
        assert empty_bti["status"] == "stopped_early" and "stress field table" in empty_bti["note"], empty_bti
        electrons = made_up(folder, bti.format(0, -2).replace("vgs.stress=-3", "vgs.stress=3") + " nf=1e11", law)
        assert electrons["status"] == "no_oxide_field" and "electrons" in electrons["note"], electrons        # the field of these tables pulls holes
        # more traps than max= also after a run that stopped early; the life does not come from the losses that stand still
        full = made_up(folder, hci.format("") + " max=1e11", law, curves=3)
        assert full["status"] == "stopped_early" and "after 1 s the traps reach max=" in full["note"], full
        alone = exp(log(5e10 / reliability.HC_RATE) / reliability.HC_POWER - log(1e-8))       # the time of half of max= under the stress
        assert abs(log(full["life_ratio"]) - log(1e3) + log(0.01 / law(alone)) / reliability.HC_POWER) < 1e-6, full
        steep = made_up(folder, hci.format("") + " power=0.002", law)
        assert not {"life_ratio", "lifetime_s"} & steep.keys() and "times that under stress: no number for a life" in steep["note"], steep
        huge_life = made_up(folder, hci.format("").replace("measured=1", "measured=1e-100"), law)
        assert "life_ratio" in huge_life and "lifetime_s" not in huge_life and "extrapolated life" in huge_life["note"], huge_life
        empty_hci = made_up(folder, hci.format(""), law, change=lambda f: (f / "hci_stress.dat").write_text("", encoding="utf-8"))
        assert empty_hci["status"] == "stopped_early" and "hot-carrier stress table" in empty_hci["note"], empty_hci
        dead = made_up(folder, hci.format(""), law, change=lambda f: [write_table(p, {"Vapp(source) [V]": np.array([0, 5.0]), "I(source) [A]": np.zeros(2)}) for p in f.glob("*_reverse.dat")])
        assert "dIdsat_rev_pct" not in dead and "dIdsat_pct" in dead, dead
        loops(folder)
        oxides(folder)
    print("  reports: runs that stopped early, sweeps from a larger off voltage, a PMOS under hot carriers, loops and oxides")


def report(folder, card, tables, status="Completed", empty=None):
    """The result of a test whose tables {file: columns} are made here; empty: {file: text} of those without a row"""
    test = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + card).tests[0]
    for old in folder.iterdir():
        old.unlink()
    (folder / "d.inp").write_text("GLOBAL TExternal=300\n" + electrical.measurement_cards(test["kind"], {**test["values"], "ambient": "300"}), encoding="utf-8")
    for name, columns in tables.items():
        write_table(folder / name, columns)
    for name, text in (empty or {}).items():
        (folder / name).write_text(text, encoding="utf-8")
    electrical.collect_measurements(folder, folder / "d.inp", status)
    found = json.loads((folder / f"{test['values']['prefix']}.measurement.json").read_text(encoding="utf-8"))["result"]
    json.dumps(found, allow_nan=False)
    return found


def loops(folder):
    """hysteresis: a rate without a table must not shift the others, half a loop is not a window of zero"""
    def loop(window, share=1.0, offset=0.0):
        up, down = np.linspace(0, 2, 81), np.linspace(2, 0, 81)
        volts = np.concatenate([up, down[1:]])
        moved = np.where(np.arange(volts.size) < 81, 0.5, 0.5 + window) + offset
        keep = slice(0, max(2, round(share * volts.size)))
        current = 1e-7 * np.exp((volts - moved) / 0.1)
        return {name: values[keep] for name, values in (("Vapp(gate) [V]", volts), ("I(drain) [A]", current), ("I(source) [A]", -current),
                                                        ("I(gate) [A]", 0 * volts))}
    card = "test hysteresis vds=0.05 vgs.start=0 vgs.stop=2 vgs.step=0.05 criterion=1e-7 rates=1,100,1e4"
    files = [f"hysteresis_r{k:02}.dat" for k in (1, 2, 3)]
    whole = report(folder, card, dict(zip(files, (loop(0.01), loop(0.02), loop(0.03)))))
    assert whole["status"] == "curve_ready" and "note" not in whole and [round(r["window_mV"], 3) for r in whole["per_rate"]] == [10, 20, 30], whole
    gap = report(folder, card, {files[0]: loop(0.01), files[2]: loop(0.03)}, "Failed")
    assert gap["status"] == "stopped_early" and {r["rate_V_s"]: round(r["window_mV"], 3) for r in gap["per_rate"]} == {1: 10, 1e4: 30}, gap
    assert "did not finish the loop at 100 V/s" in gap["note"], gap
    half = report(folder, card, {files[0]: loop(0.01), files[1]: loop(0.02, 0.6)}, "Failed")
    assert half["status"] == "stopped_early" and "at 100, 10000 V/s" in half["note"] and [r["rate_V_s"] for r in half["per_rate"]] == [1], half
    for text in ("", "# Variables: \n#\t1\tVapp(gate) [V]\n\n"):                # Genius stopped before the first step
        empty = report(folder, card, {files[0]: loop(0.01), files[2]: loop(0.03)}, "Failed", empty={files[1]: text})
        assert empty["per_rate"] == gap["per_rate"] and empty["note"] == gap["note"], empty
    nothing = report(folder, card, {files[0]: loop(0.01, 0.1)}, "Failed")
    assert nothing["status"] == "stopped_early" and "per_rate" not in nothing and "1, 100, 10000 V/s" in nothing["note"], nothing
    high = report(folder, card, dict(zip(files, (loop(0.01), loop(0.02), loop(0.03, offset=3)))))
    assert high["status"] == "curve_ready" and "does not pass the criterion both ways at 10000 V/s" in high["note"], high


def oxides(folder):
    """tddb: a voltage without a table must not shift the others, no field is no crash, and no life is too long or too short for its number"""
    def oxide(field):
        # the third node lies beside the gate, in its stray field
        return {"x [um]": np.array([0.1, 0.2, 0.3]), "E_ox [V/cm]": 1e6 * field * np.array([1, 1, 0.5]), "Length [um]": np.full(3, 0.1),
                "Insulator [nm]": np.full(3, 10.0), "Below gate": np.array([1, 1, 0])}
    card = "test tddb vgs.stress={} width=10 area=0.1 weibull=2 ppm=100"
    files = [f"tddb_v{k:02}.dat" for k in (1, 2, 3)]
    whole = report(folder, card.format("4,7,10"), dict(zip(files, map(oxide, (4, 7, 10)))))
    assert whole["status"] == "curve_ready" and "note" not in whole and whole["points"] == 3, whole
    gap = report(folder, card.format("4,7,10"), {files[0]: oxide(4), files[2]: oxide(10)}, "Failed")
    assert gap["status"] == "stopped_early" and gap["stress_V"] == 10 and "VG = 7 V" in gap["note"] and abs(gap["t63_E_s"] / whole["t63_E_s"] - 1) < 1e-9, gap
    assert abs(report(folder, card.format("4,7,10").replace(" area=0.1", ""), dict(zip(files, map(oxide, (4, 7, 10)))))["area_cm2"] / (0.2 * 10 * 1e-8) - 1) < 1e-9
    empty = report(folder, card.format("4,7,10"), {files[0]: oxide(4), files[2]: oxide(10)}, "Failed", empty={files[1]: ""})
    assert empty == gap, empty
    # ln t of the two models is linear in VG and in 1/VG: any steps give the voltage for ten years
    coarse = report(folder, card.format("4,10"), dict(zip(files, map(oxide, (4, 10)))))
    assert all(abs(coarse[key] - whole[key]) < 1e-6 for key in ("V10y_E_V", "V10y_1E_V")), (coarse, whole)
    few = report(folder, card.format("4,7,10").replace("ppm=100", "ppm=1e-12"), dict(zip(files, map(oxide, (4, 7, 10)))))
    assert abs(log(few["t_ppm_E_s"] / few["t63_E_s"]) - log(1e-18) / 2) < 1e-6, few
    for how in ({}, dict(zip(files, map(oxide, (0, 0, 0))))):
        none = report(folder, card.format("4,7,10"), how)
        assert none.get("status") in ("no_oxide_field", "no_curve", "missing_curves"), none
    wide = report(folder, card.format("0.1,4,7,40"), dict(zip([*files, "tddb_v04.dat"], map(oxide, (0.1, 4, 7, 40)))))
    assert abs(wide["V10y_1E_V"] - whole["V10y_1E_V"]) < 1e-6 and "nan" not in (folder / "tddb_life.csv").read_text(), wide
    beyond = report(folder, card.format("9,10"), dict(zip(files, map(oxide, (9, 10)))))
    assert "E and 1/E model" in beyond["note"] and "V10y_1E_V" not in beyond, beyond


def main():
    cases = [test_statistics, test_time, test_cut_steps, test_processes, test_derivatives, test_matrix, test_trap_cards, test_small_signal, test_hysteresis, test_bti, test_scattering, test_aging_card, test_high_k, test_hci, test_processed, test_tddb]
    wanted = [case for case in cases if not sys.argv[1:] or any(word in case.__name__ for word in sys.argv[1:])]
    failed = []
    test_cards()
    test_reports()
    with tempfile.TemporaryDirectory(prefix="genius-traps-") as folder, ThreadPoolExecutor(min(4, os.cpu_count() or 1)) as pool, \
            ThreadPoolExecutor(len(cases)) as outer:
        for case, job in [(case, outer.submit(case, Path(folder), pool)) for case in wanted]:
            try:
                job.result()
            except Exception:  # noqa: BLE001 - run the other cases too
                failed.append(case.__name__)
                traceback.print_exc()
    if failed:
        sys.exit("FAIL: " + ", ".join(failed))
    print("PASS traps and reliability")


if __name__ == "__main__":
    main()
