#!/usr/bin/env python3
"""Traps in the silicon and at its interfaces, and the Wafer Fab tests built on them: hysteresis, bti, hci, tddb.

Traps: the charge in equilibrium and under forward bias against Fermi and Shockley-Read-Hall statistics, filling and emptying
in time against the rate of the theory, the same charge after steps that were cut, equal and opposite terminal currents, no
current at 0 V, the derivatives of a transient, and the same steps on two processes. Hysteresis: no window for a slow gate, q N/C for a middling one, and a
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
from test_genius_ac_mosfet import DDML1, column, find_genius, genius, sweep, table  # noqa: E402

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


def test_hysteresis(folder, pool):
    """Window of VT against the rate of the gate: traps that empty in 0.4 s and fill in 10 us at the surface density of VT"""
    oxide, traps = 0.005, 5e11
    full = 1000 * Q * traps * oxide * 1e-4 / EPS_OX
    card = "test hysteresis vds=0.05 vgs.start=-1 vgs.stop=2 vgs.step=0.05 criterion=1e-7 rates={}"
    trap = f"trap type=interface charge=acceptor density={traps} energy=0.2 sigma=1e-20"
    jobs = [pool.submit(fab_test, folder, f"hyst{k}", transistor(False, oxide), card.format(rates), before)
            for k, (rates, before) in enumerate((("1e-2,1e5", trap), ("1e7,1e8", trap), ("1e5,1e9", "")))]
    found = [job.result()[0][1]["result"] for job in jobs]
    window = {row["rate_V_s"]: row["window_mV"] for result in found[:2] for row in result["per_rate"]}
    print("  window [mV] at the rate [V/s]:", ", ".join(f"{rate:g}: {value:.2f}" for rate, value in sorted(window.items())),
          f"; q N/C = {full:.1f} mV; without traps {found[2]['window_mV']:.3f} mV, at 1e9 V/s {found[2]['per_rate'][1]['window_mV']:.1f} mV of charging current; currents {max(r['kcl_error'] for r in found):.1e}")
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
            "both": pool.submit(fab_test, folder, "bti3", head, card + "prefix=both")}
    found = {name: [(work, m["result"]) for work, m in job.result()] for name, job in jobs.items()}
    (_, cold), (_, hot) = found["charge"]
    (_, two), (_, both) = found["two"][0], found["both"][0]
    expected = -1000 * Q * cold["dNf_cm2"] * oxide * 1e-4 / EPS_OX
    energy = log(hot["dVT_mV"] / cold["dVT_mV"]) / (1 / 300 - 1 / 400) * 8.617333e-5
    print(f"  bti: fixed charge {cold['dNf_cm2']:.3e} cm-2 at {cold['E_ox_MV_cm']:.2f} MV/cm shifts VT by {cold['dVT_mV']:.3f} mV (q N/C: {expected:.3f}), "
          f"time^{cold['n_time']:.4f}, {energy:.4f} eV; two processes {two['dVT_mV']:.3f} mV; with interface traps {both['dVT_mV']:.2f} mV, time^{both['n_time']:.3f}")
    assert abs(cold["dVT_mV"] / expected - 1) < 0.03 and abs(cold["n_time"] - reliability.NF_TIME) < 0.003
    assert abs(energy - reliability.NF_EA) < 0.01 and abs(two["dVT_mV"] - cold["dVT_mV"]) < 0.01
    assert both["dVT_mV"] < cold["dVT_mV"] and reliability.NF_TIME < both["n_time"] < reliability.NIT_TIME and both["dgm_pct"] < 0
    assert "lifetime_s" in both or "note" in both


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
    """The LDD NMOS of Aminzadeh (Oregon State 1993): 15 nm oxide, drawn gate `length`, 0.3 um less between the junctions. Channel doping
    from VT, that of the extensions from 50 measured substrate currents (scatter factor 1.4); drain junction at x = 0.2 + length"""
    left, right, width = 0.35, 0.35 + length, 0.7 + length
    middle = (0.56 + right - 0.27) / 2
    segments = ((0, 0.3, 0.05, 0.01), (0.3, 0.56, 0.01, 0.01), (0.56, middle, 0.01, 0.03), (middle, right - 0.27, 0.03, 0.005),
                (right - 0.27, right + 0.08, 0.005, 0.005), (right + 0.08, width, 0.005, 0.05))
    junctions = "".join(f"PROFILE   Type=analytic Ion=Donor N.PEAK={peak} Y.CHAR={depth} X.MIN={x0:.4f} X.MAX={x1:.4f} X.CHAR={side}\n"
                        for peak, depth, side, x0, x1 in (("1E20", 0.07, 0.03, 0, left - 0.24), ("1E20", 0.07, 0.03, right + 0.24, width),
                                                          ("1E18", 0.1289, 0.0967, 0, left), ("1E18", 0.1289, 0.0967, right, width)))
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
PROFILE   Type=Uniform Ion=Acceptor N.PEAK=9e16 X.MIN=0 X.MAX={width} Y.TOP=0 Y.BOTTOM=1
{junctions}CONTACT   Type=GateContact ID=gate WorkFunction=4.17 Res=0 Cap=0 Ind=0
CONTACT   Type=OhmicContact ID=source Res=0 Cap=0 Ind=0
CONTACT   Type=OhmicContact ID=drain Res=0 Cap=0 Ind=0
BOUNDARY  Type=OhmicContact ID=Body Res=0 Cap=0 Ind=0
""" + "".join(f"BOUNDARY  Type=InsulatorInterface ID={name}_to_Sub QF=0\n" for name in ("Ox", "LeftOx", "RightOx")) + f"""MODEL Region=Sub Fermi=false
PMI Region=Sub Type=Mobility Model=IALM real<NINT>=2e11
MODEL Region=Sub ESurface=true
{DDML1}
"""


def test_hci(folder, pool):
    """Loss of current, shift of VT and profile of the damage against the transistor the law was fitted to, and the length it was not
    fitted to; more loss with source and drain exchanged; the same hot carriers on two processes"""
    card = ("test hci vds=0.1 vds.high=5.5 vgs.stop=5.5 vds.stress=7 vgs.stress=1.5 vgs.step=0.25 ramp=0.5 times=2e4 measured=1 "
            "measured.time=1e4 limit=10")
    stress = "\n".join(["SOLVE Type=Equilibrium", sweep("gate", 0, 1.5, 0.25, "r"), sweep("drain", 0, 7, 0.5, "r"), "AGING Type=Stress out.prefix=s"])
    jobs = [pool.submit(fab_test, folder, "hci", measured_nmos(), card),
            pool.submit(fab_test, folder, "hci_low", measured_nmos(), card.replace("stress=7 ", "stress=6 ").replace(" measured=1 measured.time=1e4", "")),
            pool.submit(fab_test, folder, "hci_long", measured_nmos(0.8), card)]
    ranks = [pool.submit(genius, folder, f"hci ranks {n}", measured_nmos() + stress, ranks=n) for n in (1, 2)]
    ((work, measurement),), ((low, second),), ((long, _),) = (job.result() for job in jobs)
    result = measurement["result"]
    loss = [-float((place / "hci_shift.csv").read_text().splitlines()[1].split(",")[5]) for place in (work, low, long)]
    names, data = table(low / "hci_t01_damage.dat")           # the profile was measured after 6 V
    x, traps = (data[:, names.index(name)] for name in ("x [um]", "dNit [cm-2]"))
    order = np.argsort(x)
    x, traps = x[order], traps[order]
    inside = np.interp([0.9 - 0.083, 0.9 - 0.045], x, traps)
    hot = []
    for job in ranks:
        names, data = table(job.result() / "s.dat")
        hot.append(data[:, names.index("I_hot [A/cm]")])
    spread = np.abs(hot[1] / hot[0] - 1)[hot[0] > 1e-6 * hot[0].max()].max()
    print(f"  hci: loss of saturation current after 2e4 s at 7 V {loss[0]:.2f} % (measured 1.72), at 6 V {loss[1]:.2f} % (0.92), 0.8 um at 7 V "
          f"{loss[2]:.2f} % (1.01, not in the fit); traps at 6 V 83 and 45 nm from the junction {inside[0]:.2e} and {inside[1]:.2e} cm-2 (measured 5.8e10, 1.6e11), "
          f"largest {traps.max():.2e} at {x[traps.argmax()] - 0.9:+.3f} um\n  hci: after 10 years saturation {result['dIdsat_pct']:.2f} %, reversed "
          f"{result['dIdsat_rev_pct']:.2f} %; life at 5.5 V {result['life_ratio']:.3g} times that at 7 V; two processes differ by {spread:.1e}")
    assert all(1 / 2 < a / b < 2 for a, b in zip(loss, (1.72, 0.92, 1.005))), loss
    assert all(1 / 3 < a / b < 3 for a, b in zip(inside, (5.8e10, 1.61e11))), inside
    assert 0 < x[traps.argmax()] - 0.9 < 0.15 and traps[x < 0.5].max() < 1e-3 * traps.max() and spread < 1e-3
    assert abs(result["lifetime_s"] / (1e4 * 10 ** (1 / reliability.HC_POWER) * result["life_ratio"]) - 1) < 1e-9 and result["life_ratio"] > 3
    assert "lifetime_s" not in second["result"] and "second technology" in second["result"]["note"]
    assert result["dIdsat_rev_pct"] < result["dIdsat_pct"] < 0


def test_tddb(folder, pool):
    """The lives of the laws against measurements, the weakest-link rule, and the life of a uniform oxide from Genius' field"""
    # median lives of 22 nm oxide (Suehle, NIST 2001: the fit) and of Sandia's 1993 oxide at 1.07e-3 cm2 (blind), by slope and energy only
    slope = [log(reliability.median_life("e", 8, t) / reliability.median_life("e", 9, t)) / log(10) for t in (398.15, 473.15)]
    energy = [-log(reliability.median_life("e", f, 400) / reliability.median_life("e", f, 410)) / (1 / 410 - 1 / 400) * 8.617333e-5 for f in (8, 11)]
    print(f"  tddb: {slope[0]:.2f} and {slope[1]:.2f} decades per MV/cm at 125 and 200 C, activation energy {energy[0]:.2f} eV at 8 and {energy[1]:.2f} eV at 11 MV/cm")
    assert 1.2 < slope[1] < slope[0] < 1.7 and abs(energy[0] - 0.81) < 0.01 and abs(energy[1] - 0.443) < 0.01
    one = reliability.device_life("e", [8.0], [1e-3], 400, 2.0)
    assert abs(one / (reliability.median_life("e", 8, 400) / log(2) ** 0.5) - 1) < 1e-9
    assert abs(reliability.device_life("e", [8.0] * 4, [25e-3] * 4, 400, 2.0) / one - 0.1) < 1e-9          # 100 times the area
    assert abs(reliability.device_life("1/e", [9.0, 1.0], [1e-3, 1e-3], 400, 2.0) / reliability.device_life("1/e", [9.0], [1e-3], 400, 2.0) - 1) < 1e-6
    card = "test tddb vgs.stress=4,7,10 width=10 area=0.1 weibull=2 ppm=100"
    (work, measurement), = pool.submit(fab_test, folder, "tddb", transistor(False, 0.01), card, "physics temp=398").result()
    result = measurement["result"]
    names, data = table(work / "tddb_v03.dat")
    middle = np.argmin(abs(data[:, names.index("x [um]")] - 0.55))
    field = abs(data[middle, names.index("E_ox [V/cm]")]) / 1e6
    alone = reliability.device_life("e", [field], [0.1], 398, 2.0)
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
                        ("physics traps=1", "traps"), ("test bti vds=0.05 vgs.stop=2 vgs.stress=3", "negative"), ("test hci vds=0.05 vds.high=3 vgs.stop=3 vds.stress=2 vgs.stress=1", "grow in this order"), ("test tddb vgs.stress=-1,2", "one sign")):
        try:
            deck = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + text + ("" if "test " in text else "\ntest transfer vds=0.05 vgs.stop=2"))
            electrical.measurement_cards(deck.tests[0]["kind"], deck.tests[0]["values"])
        except ValueError as error:
            assert words in str(error), (text, error)
        else:
            raise AssertionError(text + " was accepted")
    assert genius_specs.trap_card({"density": "1e11"}) == "trap type=interface charge=acceptor density=1e11 energy=0 sigma=1e-15"
    assert "width=0.1" in genius_specs.trap_card({"density": "1e13", "shape": "tail", "width": "0.1"})
    for kind in ("hysteresis", "bti", "hci", "tddb"):
        for device in ("nmos", "pmos"):
            form = genius_specs.test_form(kind, device)
            card = genius_specs.test_card(kind, {f["name"]: f["default"] for f in form["fields"]})
            test = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + card).tests[0]
            electrical.measurement_cards(test["kind"], test["values"])
    print("  cards: trap levels and tails, refusals, forms of the four tests")


def write_table(path, columns):
    """A Genius table of {name: values}"""
    rows = ["# Variables: ", *(f"#\t{k}\t{name}" for k, name in enumerate(columns, 1)), ""]
    path.write_text("\n".join(rows + ["\t".join(f"{v:.10e}" for v in row) for row in zip(*columns.values())]) + "\n", encoding="utf-8")


def made_up(folder, card, shift, *, curves=None, cut=None):
    """The result of an ageing test from tables made here: exponential transfer curves with VT at -0.4 V (PMOS) or 0.4 V, moved by
    shift(time). curves: how many of them Genius finished (the fresh one counts); cut: the last one ends at this share of its sweep."""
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
    names = ("x [um]", "E_ox [V/cm]", "F_hot [V/cm]", "I_hot [A/cm]", "dNf [cm-2]", "dNit [cm-2]")
    for name, hot in (("stress", 1e-8), ("supply", 1e-11), *((f"t{k:02}_damage", 1e-8) for k in range(1, done))):
        write_table(folder / f"{prefix}_{name}.dat", dict(zip(names, ([v] for v in (0.5, -5e6, 3e5, hot, 1e11, 1e11)))))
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
        for how in ({"curves": 3}, {"cut": 0.5}):
            early = made_up(folder, hci.format(""), law, **how)
            assert early["status"] == "stopped_early" and not after & early.keys() and early["life_ratio"] == whole["life_ratio"], early
        holes = made_up(folder, hci.format("-"), law)
        assert not {"life_ratio", "lifetime_s"} & holes.keys() and "PMOS" in holes["note"] and "dNit_cm2" in holes, holes
        cards = (folder / "d.inp").read_text(encoding="utf-8")
        assert set(re.findall(r"HC.Lambda=(\S+)", cards)) == {f"{0.605 * reliability.HC_LAMBDA:g}"}, cards[-600:]
    print("  reports: runs that stopped early, sweeps from a larger off voltage, a PMOS under hot carriers")


def main():
    cases = [test_statistics, test_time, test_cut_steps, test_processes, test_derivatives, test_hysteresis, test_bti, test_scattering, test_hci, test_tddb]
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
