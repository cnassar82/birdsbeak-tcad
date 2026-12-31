#!/usr/bin/env python3
"""Density gradient (METHOD Type=QDDM, `physics quantum=`) in 2D MOS structures.

1. n+ gate / oxide / p-silicon capacitors, 1.5-8 nm and 1e17-2e18 cm^-3, against a Schroedinger-Poisson solution
   (schroedinger_poisson.py): the gate voltage the quantum solution needs beyond the classical one of the same code,
   and the electrons in strong inversion. Nothing is fitted.
2. A small NMOS with a metal and a polysilicon gate: quantum holes change nothing, the threshold does not depend on the
   statistics (59 mV off with Fermi=true in v0.6.0), no current at 0 V, and the electron quasi-Fermi level is flat.
   The exported mobility is that of the channel, not of the edges across it (2 to 17 times too low in v0.6.0).
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "workbench"), str(ROOT / "suprem4/tests")]
import genius_vtu  # noqa: E402
import schroedinger_poisson  # noqa: E402
from test_genius_ac_mosfet import sweep  # noqa: E402
from test_genius_gate_current import currents, transistor  # noqa: E402
from test_genius_leakage import column, genius  # noqa: E402

CAPACITOR = """GLOBAL    T=300 DopingScale=1e18 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=0.02 N.SPACES=2
X.MESH    WIDTH=0.48 H1=0.01 H2=0.12
Y.MESH    Y.TOP={top:.9g} DEPTH=0.01 N.SPACES=1
Y.MESH    DEPTH={oxide:.9g} N.SPACES=4
Y.MESH    DEPTH=0.0045 N.SPACES=30
Y.MESH    DEPTH=0.0105 H1=0.00015 H2=0.001
Y.MESH    DEPTH={deep:.9g} H1=0.001 H2=0.02
REGION    Label=Gate     IY.MAX=1 Material=Elec
REGION    Label=Oxide    IY.MIN=1 IY.MAX=5 Material=SiO2
REGION    Label=Silicon  IY.MIN=5 Material=Si
FACE      Label=Body     Location=BOTTOM
FACE      Label=Source   Location=LEFT Y.MIN=0 Y.MAX=0.015
DOPING    Type=analytic
PROFILE   Type=Uniform  Ion=Acceptor N.PEAK={doping:g} X.MIN=0 X.MAX=1 Y.TOP=0 Y.BOTTOM=10
PROFILE   Type=Uniform  Ion=Donor N.PEAK=1E20 X.MIN=0 X.MAX=0.011 Y.TOP=0 Y.BOTTOM=0.015
CONTACT   Type=GateContact  ID=Gate WorkFunction=4.17
BOUNDARY  Type=OhmicContact ID=Source
BOUNDARY  Type=OhmicContact ID=Body
BOUNDARY  Type=InsulatorInterface ID=Oxide_to_Silicon QF=0
MODEL     Region=Silicon Fermi=true
METHOD    Type=Poisson NS=Basic LS=MUMPS
SOLVE     Type=EQUILIBRIUM
METHOD    Type=DDML1 NS=Basic LS=MUMPS Damping=Potential MaxIteration=60
SOLVE     Type=EQUILIBRIUM
{quantum}{solve}
END
"""
QUANTUM = """METHOD    Type=QDDM NS=Basic LS=MUMPS Damping=Potential MaxIteration=60
MODEL     Region=Silicon Fermi=true DG.Elec=true
SOLVE     Type=EQUILIBRIUM
"""
CASES = ((1e17, 1.5), (1e17, 8), (5e17, 3), (2e18, 1.5), (2e18, 3))          # cm^-3, nm
VOLTS = np.round(np.arange(0.1, 2.51, 0.1), 3)
CHARGES = (1e12, 3e12, 1e13)                                                      # electrons, cm^-2


def silicon_nodes(field):
    region = [k for k, (_, material) in field["regions"].items() if material == "Si"]
    cells = np.where(np.isin(field["cell"]["region"], region))[0]
    nodes, ends = field["cells"]["connectivity"], field["cells"]["offsets"]
    starts = np.concatenate([[0], ends[:-1]])
    return np.unique(np.concatenate([nodes[starts[c]:ends[c]] for c in cells]))


def electrons(path):
    """Electrons per cm^2 under the gate, far from the n+ contact that supplies them"""
    field = genius_vtu.read(path)
    nodes = silicon_nodes(field)
    x, y = field["points"][nodes, 0].astype(float), field["points"][nodes, 1].astype(float)
    far = x > x.max() - 1e-6
    order = np.argsort(y[far])
    y, n = y[far][order], field["point"]["elec_density[cm-3]"][nodes][far][order]
    gaps = np.diff(y)
    return float((n*(np.append(gaps, 0) + np.append(0, gaps))/2).sum())*1e-4


def capacitor(folder, doping, oxide, quantum):
    width = 1e4*np.sqrt(2*11.7*8.854e-14/1.602e-19/doping)
    solve = "\n".join(sweep("Gate", v - 0.1, v, 0.1, f"s{k}") + f"\nEXPORT    VTKFile=v{k}.vtu" for k, v in enumerate(VOLTS))
    deck = CAPACITOR.format(top=-oxide*1e-3 - 0.01, oxide=oxide*1e-3, deep=max(4*width, 0.15), doping=doping,
                            quantum=QUANTUM if quantum else "", solve=solve)
    work, log, code = genius(folder, f"cap {doping:g} {oxide} {quantum}", deck)
    assert code == 0 and "SOLVE failed" not in log, f"{doping:g} {oxide} nm: exit {code}\n{log[-900:]}"
    return np.array([electrons(work / f"v{k}.vtu") for k in range(len(VOLTS))])


def capacitors(folder, pool):
    runs = {(case, q): pool.submit(capacitor, folder, *case, q) for case in CASES for q in (False, True)}
    for doping, oxide in CASES:
        bulk, gradient = (runs[(doping, oxide), q].result() for q in (False, True))
        volts = np.arange(0.1, 2.51, 0.05)
        reference = [schroedinger_poisson.curve(doping, oxide, volts, classical=c)[0] for c in (True, False)]

        def shift(v, classical, quantum, charge):
            return 1e3*(np.interp(np.log(charge), np.log(quantum), v) - np.interp(np.log(charge), np.log(classical), v))
        inside = [c for c in CHARGES if c < min(gradient[-1], reference[1][-1])]
        dg = [shift(VOLTS, bulk, gradient, c) for c in inside]
        sp = [shift(volts, *reference, c) for c in inside]
        ratio = gradient[-1]/reference[1][-1]
        print(f"  {doping:.0e} cm^-3, {oxide} nm: quantum shift", ", ".join(f"{a:.0f} ({b:.0f}) mV at {c:.0e}" for a, b, c in zip(dg, sp, inside)),
              f"cm^-2; electrons at 2.5 V {ratio:.3f} of the reference in brackets")
        assert len(inside) >= 2 and np.abs(np.subtract(dg, sp)).max() < 12, (dg, sp)
        assert 0.95 < ratio < 1.05, ratio


def channel_mobility(path):
    """Mobility (cm^2/Vs) where the electrons in the middle of the channel are densest"""
    field = genius_vtu.read(path)
    nodes = silicon_nodes(field)
    middle = nodes[np.abs(field["points"][nodes, 0] - 0.5) < 0.02]
    return float(field["point"]["elec_mobility[cm2/V/s]"][middle[np.argmax(field["point"]["elec_density[cm-3]"][middle])]])


def threshold(work):
    current = np.abs(column(work / "gate.dat", "I(Drain) [A]"))
    return float(np.interp(np.log(1e-7), np.log(np.maximum(current, 1e-30)), column(work / "gate.dat", "Vapp(Gate) [V]")))


def small_transistor(folder, pool):
    solve = "\n".join(["EXPORT VTKFile=eq.vtu", sweep("Drain", 0, 0.05, 0.05, "drain"), sweep("Gate", 0, 1, 0.1, "gate"), "EXPORT VTKFile=on.vtu"])

    def run(kind, fermi, quantum):
        deck = transistor(kind, quantum, solve)
        assert deck.count("MODEL Region=Silicon Fermi=false") == 1
        deck = deck.replace("MODEL Region=Silicon Fermi=false", f"MODEL Region=Silicon Fermi={fermi}")
        if quantum:
            deck = re.sub(r"(METHOD\s+Type=)DDML1", r"\1QDDM", deck)
        work, log, code = genius(folder, f"{kind} {fermi} {quantum}", deck)
        assert code == 0 and "SOLVE failed" not in log, f"{kind} {fermi} {quantum}: exit {code}\n{log[-900:]}"
        return work
    carriers = {"classical": "", "electrons": "DG.Elec=true", "holes": "DG.Hole=true", "both": "DG.Elec=true DG.Hole=true"}
    jobs = {("metal", f, name): pool.submit(run, "metal", f, words) for name, words in carriers.items() for f in ("true", "false")}
    jobs["poly", "true", "electrons"] = pool.submit(run, "poly", "true", carriers["electrons"])
    vt, mobility = {}, {}
    for key, job in jobs.items():
        work = job.result()
        vt[key], mobility[key] = threshold(work), channel_mobility(work / "on.vtu")
        zero, gate = currents(work, "drain")[:, 0], currents(work, "gate")
        assert np.abs(zero).max() < 2e-14, f"{key}: current at 0 V {zero}"
        assert np.abs(gate.sum(axis=0)).max() < 1e-13, f"{key}: the currents add up to {gate.sum(axis=0)}"
        field = genius_vtu.read(work / "eq.vtu")
        spread = float(np.ptp(field["point"]["elec_quasi_Fermi[eV]"][silicon_nodes(field)]))
        assert spread < 1e-3, f"{key}: electron quasi-Fermi level not flat, {spread} eV"
        if key[0] == "poly":
            print(f"  polysilicon gate: threshold {vt[key]:.4f} V, {np.abs(zero).max():.0e} A/um at 0 V")
    for name in carriers:
        print(f"  {name}: threshold {vt['metal', 'true', name]:.4f} V with Fermi statistics, {vt['metal', 'false', name]:.4f} V with Boltzmann")
        assert abs(vt["metal", "true", name] - vt["metal", "false", name]) < 2e-3, name
    for f in ("true", "false"):
        assert abs(vt["metal", f, "holes"] - vt["metal", f, "classical"]) < 1e-3
        assert abs(vt["metal", f, "both"] - vt["metal", f, "electrons"]) < 1e-3
        assert 0.07 < vt["metal", f, "electrons"] - vt["metal", f, "classical"] < 0.13
        ratio = mobility["metal", f, "electrons"]/mobility["metal", f, "classical"]
        print(f"  Fermi={f}: exported channel mobility {ratio:.2f} times the classical one ({mobility['metal', f, 'classical']:.0f} cm^2/Vs)")
        assert 0.7 < ratio < 1.8, ratio


def main():
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(4) as pool:
        capacitors(Path(folder), pool)
        small_transistor(Path(folder), pool)
    print("PASS Genius density gradient: MOS capacitors against Schroedinger-Poisson, statistics, polysilicon gate")


if __name__ == "__main__":
    main()
