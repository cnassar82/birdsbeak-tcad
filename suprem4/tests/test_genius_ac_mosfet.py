#!/usr/bin/env python3
"""Small-signal solver of Genius (METHOD Type=DDMAC) against its own DC solver and against theory.

At 1 Hz every entry of the conductance matrix dI(i)/dV(j) must be the slope of the DC current, for transistors with the
physics Wafer Fab offers, a Schottky diode and a bipolar transistor. At every frequency the currents of all contacts must
add up to zero. Interface traps must follow the signal with their own time constant.
The Wafer Fab tests `test ac` and `test cv freq=` run through their own cards and result code.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "workbench"), str(ROOT / "suprem4/tests")]
import contact_export  # noqa: E402
import device_deck  # noqa: E402
import electrical  # noqa: E402
import curves  # noqa: E402
import genius_vtu  # noqa: E402
from electrical import classical_start  # noqa: E402
from make_genius_contacts import ContactSpec, find_body_edges, parse_suprem  # noqa: E402
import test_genius_assembly as mos  # noqa: E402
import test_genius_silicides as silicide  # noqa: E402
from test_genius_3d_prism import find_genius  # noqa: E402
from test_genius_leakage import TIGHT  # noqa: E402

DDML1 = "METHOD    Type=DDML1 NS=Basic LS=MUMPS Damping=Potential MaxIteration=80"
FREQUENCIES = (1.0, 1e3, 1e6, 1e9, 1e10)
H = 1e-3                                                # V, half the difference of the DC slope: error (H/kT)^2/6 = 2.5e-4 at most
VAN_DORT = {"GENIUS_VANDORT": "1", "GENIUS_VANDORT_TOL": "1e-7", "GENIUS_VANDORT_MAXIT": "60"}


def sweep(contact, start, stop, step, prefix):
    return f"SOLVE     Type=DCSWEEP VScan={contact} VStart={start:.6f} VStep={step:.6f} VStop={stop:.6f} out.prefix={prefix}"


def ac(contact, prefix, start=1.0, stop=1e10, factor=1e3):
    return (f"METHOD    Type=DDMAC LS=MUMPS\nSOLVE     Type=ACSWEEP ACScan={contact} VAC=0.001 F.Start={start:g} "
            f"F.Multiple={factor:g} F.Stop={stop:g} out.prefix={prefix}\n{DDML1}")


def genius(folder, name, deck, env=None, ranks=1, timeout=300):
    exe, home = find_genius()
    work = folder / (name if name == "." else re.sub(r"\W+", "_", name))
    work.mkdir(exist_ok=True)
    (work / "ac.inp").write_text(deck, encoding="utf-8")
    full = {k: v for k, v in os.environ.items() if k not in ("DISPLAY", "GENIUS_VANDORT", "GENIUS_ASSEMBLY")}
    full.update(GENIUS_DIR=str(home), HWLOC_COMPONENTS="-gl", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                OMPI_MCA_orte_tmpdir_base=str(work), **(env or {}))
    mpi = ["mpirun", "-np", str(ranks), "--oversubscribe", "--bind-to", "none"] if ranks > 1 else []
    r = subprocess.run([*mpi, str(exe), "-i", "ac.inp"], cwd=work, env=full, capture_output=True, text=True, timeout=timeout)
    log = r.stdout + r.stderr
    assert r.returncode == 0 and "SOLVE failed" not in log, f"{name}: exit {r.returncode}\n{log[-1500:]}"
    return work


def table(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    head = [m[1] for m in (re.match(r"^#\s+\d+\s+(.+)$", x) for x in lines) if m]
    return head, np.array([[float(v) for v in x.split()] for x in lines if x.strip() and x[0] != "#"])


def column(head, data, start):
    """The column whose title starts so; contacts may carry the name of their boundary: gate[gate_to_oxide]."""
    return data[:, next(i for i, h in enumerate(head) if re.match(start + r"[\[)]", h, re.I))]


def admittance(work, contacts, driven=None, prefix="ac"):
    """(frequencies, Y[i, j, frequency] = current into contact i for 1 V on contact j)"""
    def total(head, data, start):          # over all boundaries of a contact: a metal gate has one with every insulator it touches
        return data[:, [k for k, h in enumerate(head) if re.match(start + r"[\[)]", h, re.I)]].sum(axis=1)
    Y = []
    for j in driven or contacts:
        head, data = table(work / f"{prefix}_{j}.dat")
        f = data[:, 0]
        Y.append([total(head, data, rf"G\({j}[^,]*,{i}") + 2j*np.pi*f*total(head, data, rf"C\({j}[^,]*,{i}") for i in contacts])
    return f, np.transpose(np.array(Y), (1, 0, 2))


def slopes(work, contacts, driven):
    """dI(i)/dV(j) of the DC currents"""
    G = np.zeros((len(contacts), len(driven)))
    for j, name in enumerate(driven):
        head, data = table(work / f"dc_{name}.dat")
        v = column(head, data, rf"Vapp\({name}")
        assert np.allclose(v - v[1], (-H, 0, H), atol=1e-12), f"DC sweep of {name}: {v}"
        for i, other in enumerate(contacts):
            current = column(head, data, rf"I\({other}")
            G[i, j] = (current[-1] - current[0])/(v[-1] - v[0])
    return G


def compare(folder, name, deck, bias, env=None, ranks=1, tight=False, rows=None, title=None, driven=None, step=0.25, floor=1e-5,
            method=DDML1):
    """Runs the deck to the bias, takes the DC slopes and the admittances there, and checks both.

    rows: the contacts to compare at 1 Hz. In the off state only those that carry minority current: at a heavily doped
    contact the current is the difference of two fluxes of about 0.1 A, so 1e-15 S is below double precision.
    driven: the contacts that get the signal (all). floor: smallest DC slope compared, relative to the largest.
    method: the DC solver.
    """
    cards = [deck.rstrip()]
    for contact, v in bias.items():
        if v:
            cards.append(sweep(contact, 0, v, np.copysign(min(step, abs(v)), v), "ramp_" + contact))
    driven = driven or list(bias)
    ramped = env is VAN_DORT and not tight
    if ramped:                                      # right after a sweep with large steps: the shifts must be those of its last point
        cards.append(ac(driven[0], "ramped", stop=1))
    if tight:
        cards.append(f"{DDML1} {TIGHT}")
    for contact in driven:
        v = bias[contact]
        cards += [sweep(contact, v - H, v + H, H, "dc_" + contact), sweep(contact, v, v, 1, "back_" + contact)]
    cards += [ac(contact, "ac_" + contact) for contact in driven]
    text = "\n".join(cards)
    if method != DDML1:
        # every DC solve, also those of the deck itself, whose card can differ from DDML1: the slopes must belong to the same equations
        text = re.sub(r"(?m)^METHOD\s+Type=DDML1\b.*$", method, text)
        assert "Type=DDML1" not in text, name
    work = genius(folder, name, text + "\nEND\n", env, ranks)
    contacts = list(bias)
    f, Y = admittance(work, contacts, driven)
    assert np.allclose(f, FREQUENCIES), f
    head, data = table(work / f"ac_{contacts[0]}.dat")
    for contact, v in bias.items():
        # Vdc is the voltage at the silicon, behind a series resistance
        assert " Res=1e4" in deck or abs(column(head, data, rf"Vdc\({contact}")[0] - v) < 1e-9, f"{name}: {contact} is not at {v} V in the AC solve"
    if ramped:
        head, data = table(work / "ramped.dat")
        first, again = (np.array([column(h, d, rf"G\({driven[0]}[^,]*,{i}")[0] for i in contacts])
                        for h, d in ((head, data), table(work / f"ac_{driven[0]}.dat")))
        change = np.abs(first - again).max()/np.abs(again).max()
        assert change < 1e-4, f"{name}: AC right after a sweep with {step} V steps differs by {change:.1e} from AC after a single solve"
    kcl = np.abs(Y.sum(axis=0))/np.abs(Y).max(axis=0)        # [contact, frequency]
    if rows:
        kcl = kcl[:, 3:]
    G, slope = Y[:, :, 0].real, slopes(work, contacts, driven)
    use = np.array([i for i, c in enumerate(contacts) if not rows or c in rows])
    G, slope = G[use], slope[use]
    large = np.abs(slope) > (1e-3 if rows else floor)*np.abs(slope).max()
    error = np.max(np.abs(G[large]/slope[large] - 1))
    print(f"  {title or name}: conductances within {error:.1e} of the DC slopes, currents add up within {kcl.max():.1e}")
    assert error < 1e-3, f"{name}: AC conductances\n{G}\nDC slopes\n{slope}"
    assert kcl.max() < 1e-7, f"{name}: sum of the AC currents (contact x frequency)\n{kcl}"
    return work, f, Y


# ---------------------------------------------------------------------------------------------------------------------
INTERFACE_TRAP = """PMI Region=NSilicon Type=Trap string<type>=Interface string<interface>=NOxide_to_NSilicon double<IF.Density>=1e11 \
string<chargetype>=Acceptor double<energy>=0.2 double<sigman>=1e-15 double<sigmap>=1e-15
MODEL Region=NSilicon Trap=true"""
ON, OFF = dict(NGate=1.5, NDrain=0.5, NSource=0.0, NSubstrate=0.0), dict(NGate=0.0, NDrain=4.0, NSource=0.0, NSubstrate=0.0)


def plain_transistor(models="", mesh="S_Tri3", doping=mos.DEFAULT_DOPING):
    return mos.DECK.format(mesh=mesh, models=mos.IALM + models, doping=doping, export="", sweeps="").replace("\nEND\n", "\n")


def model(words):
    return f"MODEL Region=NSilicon {words}"


HEAVY = mos.OFF["doping"]
PLAIN = {
    "IALM": (plain_transistor(), ON, {}),
    "Fermi, van Dort, quads": (plain_transistor(model("Fermi=true"), "S_Quad4"), ON, dict(env=VAN_DORT)),
    "van Dort, two processors": (plain_transistor(), ON, dict(env=VAN_DORT, ranks=2)),
    "interface traps": (plain_transistor(INTERFACE_TRAP), ON, {}),
    "bulk traps": (plain_transistor(mos.TRAP_PMI + model("Trap=true"), doping=mos.TRAP_DOPING), ON, {}),
    "impact ionization, van Dort": (plain_transistor(model("II=Local II.Force=GradQf")), dict(ON, NDrain=3.5), dict(env=VAN_DORT)),
    "lattice temperature": (plain_transistor(model("EB.Level=Tl")), ON,
                            dict(method=DDML1.replace("DDML1", "EBML3"))),
    "traps, recombination at the surface, all temperatures":
        (plain_transistor(INTERFACE_TRAP + "\n" + mos.TRAP_PMI + model("Trap=true EB.Level=ALL")
                          + "\nPMI Region=NSilicon Type=Band Model=Default real<STAUN>=1e5 real<STAUP>=1e5", doping=mos.TRAP_DOPING), ON,
         dict(method=DDML1.replace("DDML1", "EBML3"), step=0.1)),
    "10 kohm um at source and drain":
        (re.sub(r"(?m)^(CONTACT .*)$", r"\1 Res=1e4 Cap=0 Ind=0", plain_transistor()), ON, {}),
    "TAT, off state": (plain_transistor(model("TAT=hurkx"), doping=HEAVY), OFF, dict(tight=True, rows=["NSubstrate"])),
    "TAT, BBT, ionization, van Dort, off state":
        (plain_transistor(model("TAT=hurkx BBT=hurkx II=Local II.Force=GradQf"), doping=HEAVY), dict(OFF, NDrain=3.0),
         dict(env=VAN_DORT, tight=True, rows=["NSubstrate"])),
    "BBT along a path, van Dort, off state":
        (plain_transistor(model("BBT=nonlocal"), doping=HEAVY), dict(OFF, NDrain=3.0), dict(env=VAN_DORT, tight=True, rows=["NSubstrate"])),
}


# ---------------------------------------------------------------------------------------------------------------------
PROCESS = """
line x loc=-0.6 spac=0.05 tag=left
line x loc=-0.2 spac=0.02
line x loc=0.0 spac=0.05
line x loc=0.2 spac=0.02
line x loc=0.6 spac=0.05 tag=right
line y loc=0.0 spac=0.003 tag=top
line y loc=0.15 spac=0.02
line y loc=0.6 spac=0.1 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize {well} conc=2e17 orient=100
deposit oxide thick=0.01 divisions=2
deposit poly thick=0.2 divisions=5 {poly} conc=2e20
etch poly right p1.x=0.2
etch poly left p1.x=-0.2
etch oxide right p1.x=0.2
etch oxide left p1.x=-0.2
implant {ion} dose=2e13 energy={ldd} pearson
deposit oxide thick=0.08 divisions=4
etch oxide dry thick=0.085
implant {ion} dose=3e15 energy={sd} pearson
diffuse time=0.5 temp=950 nitrogen
""" + silicide.TITANIUM + "structure outfile=m.str\nquit\n"
TYPES = {"NMOS": dict(well="boron", poly="phosphorus", ion="arsenic", ldd=20, sd=40, sign=1, wf=4.17),
         "PMOS": dict(well="phosphorus", poly="boron", ion="boron", ldd=10, sd=10, sign=-1, wf=5.25)}


def processed_transistor(folder, kind, name=None, **options):
    """Equilibrium deck of a SUPREM transistor with TiSi2 on source, drain and gate, as Wafer Fab exports it"""
    t = TYPES[kind]
    work = folder / re.sub(r"\W+", "_", f"{kind} {name or options}")
    work.mkdir()
    nodes, tris, regions, codes, rows = parse_suprem(folder / kind / "m.str", auto_name_electrodes=False)
    from implant_study import label_region
    labels = {"S": {"x_um": (-0.55, -0.45)}, "G": {"x_um": (-0.05, 0.05)}, "D": {"x_um": (0.45, 0.55)}}
    _, numbers, owners = contact_export.build_edges(tris)
    models = contact_export.DeviceModels(mobility="IALM", fermi=True, **options)
    film = contact_export.active_conductors(models)
    region = {k: label_region(nodes, tris, regions, {"name": k, "label": k, "material": None}, labels, film) for k in labels}
    contacts = [ContactSpec("source", "ohmic", "region", region=region["S"]), ContactSpec("drain", "ohmic", "region", region=region["D"]),
                ContactSpec("gate", "gate", "region", region=region["G"], work_function=t["wf"]),
                ContactSpec("body", "ohmic", "boundary", edges=find_body_edges(nodes, regions, owners, numbers, 1e-6))]
    deck, _ = contact_export.export_device(work, folder / kind / "m.str", nodes, tris, regions, codes, rows, contacts, models)
    return deck


def processed(folder, case):
    kind, options = case
    deck = processed_transistor(folder, kind, **options)
    s = TYPES[kind]["sign"]
    name = f"{kind}, " + (", ".join(k if v is True else f"{k} {v:g}" for k, v in options.items()) or "ideal gate and contacts")
    text = classical_start(deck.read_text(encoding="utf-8")).replace("\nEND\n", "\n")
    # the export runs in its own folder, next to its mesh file
    # floor: with a resistive film the DC currents add up only to 1e-12 A, that is 1e-9 S in a slope over 2 mV
    work, f, Y = compare(deck.parent, ".", text, dict(gate=1.5*s, drain=0.5*s, source=0.0, body=0.0), title=name,
                         env=VAN_DORT if options.get("vandort") else None, driven=["gate", "drain"], step=0.5, floor=1e-4)
    assert abs(Y[0, 0, 0].real) < 1e-7*abs(Y[1, 0, 0]), f"{name}: conductance {Y[0, 0, 0].real} S through the gate oxide"


def coarse_ionization(folder):
    """DC: on the way to 3 V an iterate holds 1e24 carriers per cm^3; the hole mobility overflowed and Genius v0.6.0 aborted"""
    deck = processed_transistor(folder, "PMOS", impact=True)
    text = classical_start(deck.read_text(encoding="utf-8")).replace("\nEND\n", "\n").rstrip()
    work = genius(deck.parent, ".", text + "\n" + sweep("gate", 0, -6, -3, "coarse") + "\nEND\n")
    head, data = table(work / "coarse.dat")
    assert np.isfinite(data).all() and abs(column(head, data, r"Vapp\(gate")[-1] + 6) < 1e-9, data[-1]
    print("  PMOS, impact ionization, gate steps of 3 V: solved")


PROCESSED = [("PMOS", {}), ("NMOS", dict(silicide_resistive=True)),
             ("PMOS", dict(poly_depletion=True, silicide_resistive=True, vandort=True, dit=1e11, tat=True))]


# ---------------------------------------------------------------------------------------------------------------------
CAPACITOR = """GLOBAL    T=300 DopingScale=1e16 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=1.0 N.SPACES=2
Y.MESH    Y.TOP=0.105 DEPTH=0.1 N.SPACES=1
Y.MESH    DEPTH=0.005 N.SPACES=3
Y.MESH    DEPTH=0.02 H1=0.0003 H2=0.0015
Y.MESH    DEPTH=0.6  H1=0.0015 H2=0.02
Y.MESH    DEPTH=2.4 H1=0.02 H2=0.3
REGION    Label=Gate     IY.MAX=1 Material=Elec
REGION    Label=Oxide    IY.MIN=1 IY.MAX=4 Material=SiO2
REGION    Label=Silicon  IY.MIN=4 Material=Si
FACE      Label=Body     Location=BOTTOM
DOPING    Type=analytic
PROFILE   Type=Uniform  Ion=Donor N.PEAK=1E16 X.MIN=0.0 X.MAX=1.0 Y.TOP=0 Y.BOTTOM=4.0
CONTACT   Type=GateContact  ID=Gate WorkFunction=4.25
BOUNDARY  Type=OhmicContact ID=Body
BOUNDARY  Type=InsulatorInterface ID=Oxide_to_Silicon QF=0
{models}
METHOD    Type=Poisson NS=Basic LS=MUMPS
SOLVE
METHOD    Type=DDML1 NS=Basic LS=MUMPS Damping=Potential MaxIteration=60
SOLVE     Type=EQUILIBRIUM
{cards}
END
"""
CAPACITOR_TRAP = """PMI Region=Silicon Type=Trap string<type>=Interface string<interface>=Oxide_to_Silicon double<IF.Density>=1e11 \
string<chargetype>=Acceptor double<energy>=0.2 double<sigman>=1e-15 double<sigmap>=1e-15
MODEL Region=Silicon Trap=true"""
Q, KT, EPS = 1.602177e-19, 0.0258520, 8.854188e-14              # C, V, F/cm
COX = 3.9*EPS/5e-7


def capacitor(folder, name, models, voltages):
    """C(f), G(f) in F/cm2 and S/cm2, dQ/dV from Gauss's law in the oxide, and the surface carriers at each gate voltage"""
    cards, last = [], 0.0
    for k, v in enumerate(voltages):
        if v != last:
            cards.append(sweep("Gate", last, v, (v - last)/np.ceil(abs(v - last)/0.1 - 1e-9), f"ramp{k}"))
        cards += ["HOOK Load=vtk", sweep("Gate", v - 0.005, v + 0.005, 0.005, f"q{k}"), "HOOK UnLoad=vtk",
                  sweep("Gate", v, v, 1, f"back{k}"), ac("Gate", f"ac{k}", 1e-3, 1e8, 10**0.25)]
        last = v
    work = genius(folder, name, CAPACITOR.format(models=models, cards="\n".join(cards)))
    out = []
    for k in range(len(voltages)):
        head, data = table(work / f"ac{k}.dat")
        states = [genius_vtu.read(work / f"q{k}{i}.vtu") for i in range(4)]      # 0 = the state before the sweep
        charge = [genius_vtu.gate_charge(work / f"q{k}{i}.vtu", x_center=0.5) for i in (1, 3)]
        y, field = states[0]["points"][:, 1], states[0]["point"]
        silicon = field["elec_mobility[cm2/V/s]"] > 0
        surface = silicon & np.isclose(y, y[silicon].min(), atol=1e-7)
        out.append(dict(f=data[:, 0], C=1e8*column(head, data, r"C\(Gate,Gate"), G=1e8*column(head, data, r"G\(Gate,Gate"),
                        dqdv=(charge[1] - charge[0])/0.01, n=field["elec_density[cm-3]"][surface].mean(),
                        p=field["hole_density[cm-3]"][surface].mean()))
    return out


def test_capacitor(folder):
    """Low-frequency C against the gate charge, high-frequency minimum against depletion theory (1e16 n-type, 5 nm oxide)"""
    voltages = (1.0, 0.0, -0.2, -1.0)
    # A short lifetime. Only generation feeds this inversion layer (no source or drain). At the default 1e-7 s that is
    # 5e-15 S next to hole fluxes of 1 S in the same matrix rows, so below 1 Hz double precision leaves 10 % of scatter.
    lifetime = "PMI Region=Silicon Type=Band real<TAUN0>=1e-10 real<TAUP0>=1e-10"
    for v, r in zip(voltages, capacitor(folder, "capacitor", lifetime, voltages)):
        error = r["C"][0]/r["dqdv"] - 1
        assert abs(error) < 5e-3, f"capacitor at {v} V: C(1 mHz) = {r['C'][0]:.4e}, dQ/dV = {r['dqdv']:.4e} F/cm2"
        print(f"  capacitor at {v:g} V: C(1 mHz) within {abs(error):.1e} of dQ/dV")
    width = np.sqrt(4*11.7*EPS*KT*np.log(1e16/1.09e10)/(Q*1e16))
    theory, high = 1/(1/COX + width/(11.7*EPS)), r["C"][-9:]                     # the last bias, 1 to 100 MHz
    assert np.ptp(high) < 1e-3*high[0] and abs(high[0]/theory - 1) < 0.05, f"high-frequency minimum {high}, theory {theory:.4e} F/cm2"
    assert r["C"][0] > 5*high[0], "no inversion layer at 1 mHz"
    print(f"  capacitor in inversion: {high[0]:.3e} F/cm2 from 1 to 100 MHz, depletion theory {theory:.3e}; {r['C'][0]:.3e} at 1 mHz")


def test_interface_trap(folder):
    """One trap level in depletion: C_it = q N f(1-f)/kT and the rate s v (n + n1) + s v (p + p1), from the surface carriers"""
    from scipy.optimize import curve_fit
    for v, r in zip((-0.2, -0.4), capacitor(folder, "trap", CAPACITOR_TRAP, (-0.2, -0.4))):
        ni, speed = np.sqrt(r["n"]*r["p"]), 1e-15*1e7                            # Genius: thermal velocity 1e7 cm/s
        n1, p1 = ni*np.exp(0.2/KT), ni*np.exp(-0.2/KT)
        rate = speed*(r["n"] + n1 + r["p"] + p1)
        filled = speed*(r["n"] + p1)/rate
        cit = Q*1e11*filled*(1 - filled)/KT
        w = 2*np.pi*r["f"]
        loss = -(1/(1j*w/(r["G"] + 1j*w*r["C"]) - 1/COX)).imag                   # G/w of the silicon side
        (c, a), _ = curve_fit(lambda w, c, a: c*(w/a)/(1 + (w/a)**2), w, loss, p0=[2*loss.max(), w[np.argmax(loss)]])
        assert abs(c/cit - 1) < 0.02 and abs(a/rate - 1) < 0.02, (
            f"interface trap at {v} V: {c:.3e} F/cm2 at {a:.3e} 1/s, theory {cit:.3e} at {rate:.3e}")
        print(f"  interface trap at {v:g} V: {c:.3e} F/cm2 (theory {cit:.3e}), rate {a:.3e} 1/s (theory {rate:.3e})")


# ---------------------------------------------------------------------------------------------------------------------
DIODE = """GLOBAL    T=300 DopingScale=1e17 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=1.0 N.SPACES=2
Y.MESH    DEPTH=0.4 H1=0.002 H2=0.02
Y.MESH    DEPTH=0.6 H1=0.02 H2=0.05
REGION    Label=Silicon  Material=Si
FACE      Label=Anode    Location=TOP
FACE      Label=Cathode  Location=BOTTOM
DOPING    Type=analytic
PROFILE   Type=Uniform  Ion=Donor N.PEAK=1E16 X.MIN=0.0 X.MAX=1.0 Y.TOP=0 Y.BOTTOM=1.1
BOUNDARY  Type=SchottkyContact ID=Anode WorkFunction=4.75
BOUNDARY  Type=OhmicContact ID=Cathode
METHOD    Type=Poisson NS=Basic LS=MUMPS
SOLVE
METHOD    Type=DDML1 NS=Basic LS=MUMPS Damping=Potential MaxIteration=60
SOLVE     Type=EQUILIBRIUM
"""
BIPOLAR = """GLOBAL    T=300 DopingScale=1e19 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=3.0 N.SPACES=30
Y.MESH    DEPTH=0.5 N.SPACES=25
Y.MESH    DEPTH=1.0 H1=0.02 H2=0.1
REGION    Label=Silicon  Material=Si
FACE      Label=Base     X.MIN=0.3 X.MAX=0.8 Location=TOP
FACE      Label=Emitter  X.MIN=1.4 X.MAX=2.4 Location=TOP
FACE      Label=Collector Location=BOTTOM
DOPING    Type=analytic
PROFILE   Type=Uniform  Ion=Donor N.PEAK=1E16 X.MIN=0 X.MAX=3 Y.TOP=0 Y.BOTTOM=1.6
PROFILE   Type=analytic Ion=Donor N.PEAK=1E19 Y.TOP=1.5 Y.BOTTOM=1.6 Y.CHAR=0.15 X.MIN=0 X.MAX=3
PROFILE   Type=analytic Ion=Acceptor N.PEAK=1E18 Y.TOP=0 Y.BOTTOM=0.2 Y.CHAR=0.12 X.MIN=0.2 X.MAX=2.8 X.CHAR=0.1
PROFILE   Type=analytic Ion=Donor N.PEAK=5E19 Y.TOP=0 Y.BOTTOM=0 Y.CHAR=0.08 X.MIN=1.3 X.MAX=2.5 X.CHAR=0.05
BOUNDARY  Type=OhmicContact ID=Base
BOUNDARY  Type=OhmicContact ID=Emitter
BOUNDARY  Type=OhmicContact ID=Collector
METHOD    Type=Poisson NS=Basic LS=MUMPS
SOLVE
METHOD    Type=DDML1 NS=Basic LS=MUMPS Damping=Potential MaxIteration=60
SOLVE     Type=EQUILIBRIUM
"""


def wafer_fab(folder, name, head, card):
    """Runs a `test` card of a device file on a Genius deck; returns the folder and the measurement"""
    test = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + card).tests[0]
    assert device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + device_deck.test_card(test["kind"], test["values"])
                             ).tests[0]["values"] == test["values"], card
    cards = electrical.keep_models(head, electrical.measurement_cards(test["kind"], test["values"]))
    work = genius(folder, name, f"{head}\n{cards}\nEND\n")
    assert not electrical.collect_measurements(work, work / "ac.inp", "Completed")
    return work, json.loads((work / f"{test['values']['prefix']}.measurement.json").read_text(encoding="utf-8"))


def test_rf(folder):
    """`test ac`: fT against gm/(2 pi Cgg), S-parameters back to Y, and the low-frequency values against the first row"""
    # the uniform doping reaches below the mesh: an undoped last row charges through the body with a corner at 1 MHz
    head = re.sub(r"(Type=Uniform\s+Ion=Acceptor.*Y\.BOTTOM=)1\.0", r"\g<1>1.2", plain_transistor())
    head = head[:head.index("METHOD    Type=Poisson")] + DDML1 + "\n" + head[head.index("METHOD    Type=Poisson"):].rstrip()
    work, data = wafer_fab(folder, "rf", head, "test ac gate=NGate drain=NDrain source=NSource vgs=1.5 vds=1.5 width=200")
    result = data["result"]
    assert "note" not in result and result["points"] == 31 and result["current_sum_error"] < 1e-7, result
    body = 1 - (result["Cgs_F"] + result["Cgd_F"])/result["Cgg_F"]
    assert 0 < body < 0.2 and result["Cgs_F"] > 2*result["Cgd_F"], f"saturation: gate-body share {body:.2f}, {result}"
    assert 1 < result["fT_Hz"]/result["fT_gm_Hz"] < 1.15 and result["fmax_Hz"] > result["fT_Hz"], result
    names, columns = curves.read_table(work / "ac_ac.csv")
    row = dict(zip(names, np.array(columns)))
    s2p = np.loadtxt(work / "ac.s2p", comments=("!", "#"))
    assert np.allclose(s2p[[0, -1], 0], (1e6, 1e12)) and len(s2p) == 31, s2p[:, 0]
    S = (s2p[:, 1::2] + 1j*s2p[:, 2::2]).reshape(-1, 2, 2).transpose(0, 2, 1)                    # S11 S21 S12 S22
    I = np.eye(2)
    Y = np.array([(I - s) @ np.linalg.inv(I + s) for s in S])/50/200
    for i, j in np.ndindex(2, 2):
        want = row[f"Re Y{i+1}{j+1} [S]"] + 1j*row[f"Im Y{i+1}{j+1} [S]"]
        assert np.allclose(Y[:, i, j], want, rtol=1e-3, atol=1e-10), f"Y{i+1}{j+1} from the S-parameters"
    assert np.linalg.svd(S)[1][:, 0].max() > 1, "no gain at any frequency"
    print(f"  test ac: fT {result['fT_Hz']/1e9:.2f} GHz (gm/2piCgg {result['fT_gm_Hz']/1e9:.2f}), fmax {result['fmax_Hz']/1e9:.1f} GHz, "
          "S-parameters give Y back")


def test_cv_frequency(folder):
    """`test cv freq=`: both curves from one run; the AC field in the oxide window against the whole gate's current"""
    head = CAPACITOR.format(models="", cards="").replace("\nEND\n", "")
    work, data = wafer_fab(folder, "cv", head, "test cv gate=Gate body=Body vg.start=-1.2 vg.stop=1 vg.step=0.1 freq=1e6")
    names, columns = curves.read_table(work / "cv_cv.csv")
    v, _, static, signal = np.array(columns)
    assert names[2:] == ["C [fF/um2]", "C at 1 MHz [fF/um2]"] and len(v) == 23, names
    head, table_ = table(work / "cv_ac.dat")
    gate = np.array(sorted(zip(column(head, table_, r"Vdc\(Gate"), 1e15*column(head, table_, r"C\(Gate,Gate"))))
    assert np.allclose(gate[:, 0], v) and np.allclose(gate[:, 1], signal, rtol=1e-3), "window and whole gate differ"
    assert np.allclose(static[v > 0.25], signal[v > 0.25], rtol=0.01), "accumulation: the frequency must not matter"
    assert static[0] > 10*signal[0] and np.ptp(signal[v < -0.95]) < 0.02*signal[0], "inversion: 1 MHz has to stay at the minimum"
    assert abs(data["result"]["C_min_ac_fF_um2"]/signal.min() - 1) < 1e-4 and len(data["curves"]) == 2, data["result"]
    print(f"  test cv freq=1e6: {signal[0]:.3f} fF/um2 in inversion, quasi-static {static[0]:.3f}; equal in accumulation")


def test_density_gradient(folder):
    """No small-signal equation for the quantum potential: the AC solver has to say so (13 % wrong until 2026-12-31)"""
    try:
        genius(folder, "quantum", plain_transistor(model("DG.Elec=true")) + ac("NGate", "ac") + "\nEND\n")
    except AssertionError as error:
        log = (folder / "quantum" / "ac.inp.log").read_text(errors="replace")
        assert "does not work with the density gradient" in log, str(error)
        print("  density gradient: the AC solver stops with an error")
    else:
        raise AssertionError("the AC solver ran with the density gradient")


def test_diode(folder):
    compare(folder, "Schottky diode, 0.3 V", DIODE, dict(Anode=0.3, Cathode=0.0))


def test_bipolar(folder):
    _, f, Y = compare(folder, "bipolar transistor", BIPOLAR, dict(Collector=2.0, Base=0.7, Emitter=0.0), step=0.1)
    gain = Y[0, 1]/Y[1, 1]                                  # short-circuit current gain dIc/dIb
    assert gain[0].real > 10 and abs(gain[-1]) < 1, f"current gain {np.abs(gain)}"
    print(f"  bipolar transistor: current gain {gain[0].real:.0f} at 1 Hz, {abs(gain[3]):.1f} at 1 GHz, {abs(gain[4]):.2f} at 10 GHz")


def main():
    with tempfile.TemporaryDirectory(prefix="ac_") as td, ThreadPoolExecutor(6) as pool:
        folder = Path(td)
        for kind, t in TYPES.items():
            (folder / kind).mkdir()
        silicon = [pool.submit(silicide.run_suprem, PROCESS.format(**t), folder / kind) for kind, t in TYPES.items()]
        plain = [pool.submit(compare, folder, name, deck, bias, **options) for name, (deck, bias, options) in PLAIN.items()]
        theory = [pool.submit(test, folder) for test in (test_capacitor, test_interface_trap, test_diode, test_bipolar, test_rf, test_cv_frequency,
                                                                  test_density_gradient)]
        for job in silicon + plain + theory:
            job.result()
        for job in [pool.submit(processed, folder, case) for case in PROCESSED] + [pool.submit(coarse_ionization, folder)]:
            job.result()
    print("AC tests passed")


if __name__ == "__main__":
    main()
