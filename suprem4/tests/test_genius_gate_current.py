#!/usr/bin/env python3
"""Current through the gate insulator in Genius: measured oxides, and the bookkeeping of the solver.

Measured: gate current density of n+ poly / oxide / p-Si transistors in inversion (1.46 to 2.0 nm) and accumulation (2.5 nm),
of p+ poly / oxide / n-Si transistors separated into channel holes and gate valence electrons (1.85 and 2.16 nm), and at
9 MV/cm of 5.26 nm oxide. What fits and what does not: suprem4/doc/gate_tunneling_validation.md
Bookkeeping, for a gate that is a conductor, polysilicon, a line of the mesh or a resistive metal: no current at zero bias, the
contacts' currents add up to zero, exact derivatives, one and two processes, small-signal conductance = DC slope.
"""

from __future__ import annotations

import re
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "workbench"), str(ROOT / "suprem4/tests")]
import genius_vtu  # noqa: E402
import test_genius_ac_mosfet as small  # noqa: E402
from contact_export import DeviceModels, leakage_cards  # noqa: E402
from test_genius_ac_mosfet import DDML1, VAN_DORT, column, sweep, table  # noqa: E402
from test_genius_leakage import MOS, TIGHT  # noqa: E402
from test_genius_leakage import genius as run_genius  # noqa: E402

# A/cm2 at VG. N. Yang et al., IEEE Trans. Electron Devices 46, 1464 (1999), VS = VD = VB = 0; read from the figure in
# S. Markov's thesis (Univ. of Glasgow, 2009). Oxide thickness in nm
INVERSION = {1.46: {1: 4.05, 1.5: 26.4, 2: 91.3, 2.4: 209}, 1.55: {1: 2.02, 1.5: 13.4, 2: 49.2, 2.4: 108},
             1.79: {1: .0771, 1.5: .569, 2: 2.17, 2.4: 5.38}, 2.0: {1: .0123, 1.5: .0964, 2: .406, 2.4: 1.01}}
# A/cm2 at the oxide field in MV/cm. J. Wu et al., Int. Reliability Physics Symp. 1999, p. 389; same thesis
# 5.26 nm: S. Nagano et al., J. Appl. Phys. 75, 3530 (1994). Below 8 MV/cm that sample leaks more than tunneling explains
FIELD = {5.26: {9: 9.28e-5}}
ACCUMULATION = {2.5: {2: 9.09e-6, 3: 3.42e-5, 5: 3.14e-4}}
# A/cm2 at -VG. K.-N. Yang et al., IEEE Trans. Electron Devices 47, 2161 (2000), Fig. 3: source/drain and substrate current.
# Below 1 V the simulated hole current is up to 7 times too high; the prefactor 0.46 was fitted to the points here
HOLES = {1.85: {1: 1.61e-3, 1.25: 3.88e-3, 1.5: 7.53e-3, 2: 1.94e-2, 2.5: 4.01e-2},
         2.16: {1: 3.21e-5, 1.25: 7.29e-5, 1.5: 1.46e-4, 2: 4.01e-4, 2.25: 5.49e-4}}
VALENCE = {1.85: {2.25: .0401, 2.5: .103}, 2.16: {2: 4.01e-4, 2.25: 1.41e-3, 2.5: 4.40e-3}}

COLUMN = """GLOBAL    TExternal=300 DopingScale=1e18 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=0.01 N.SPACES=3
X.MESH    WIDTH=0.39 H1=0.004 H2=0.08
Y.MESH    Y.TOP={top:.9g} DEPTH=0.04 H1=0.006 H2=0.0002
Y.MESH    DEPTH={t:.9g} N.SPACES=4
Y.MESH    DEPTH=0.03 H1=0.0002 H2=0.002
Y.MESH    DEPTH=0.4 H1=0.002 H2=0.03
REGION    Label=Ox    Y.MIN={ox:.9g} Y.MAX=0 Material=SiO2
REGION    Label=Sub   Y.MIN=0 Material=Si
REGION    Label=Poly  Y.MAX={ox:.9g} Material=PolySi
FACE      Label=Gate  Location=TOP
FACE      Label=Source Location=LEFT Y.MIN=0 Y.MAX=0.02
FACE      Label=Body  Location=BOTTOM
DOPING    Type=analytic
PROFILE   Type=Uniform Ion={sub} N.PEAK={bulk} X.MIN=0 X.MAX=1 Y.TOP=0 Y.BOTTOM=1
PROFILE   Type=Uniform Ion={gate} N.PEAK={poly} X.MIN=0 X.MAX=1 Y.TOP={top:.9g} Y.BOTTOM={ox:.9g}
{source}
BOUNDARY  Type=OhmicContact ID=Gate
BOUNDARY  Type=OhmicContact ID=Source
BOUNDARY  Type=OhmicContact ID=Body
MODEL     Region=Sub Fermi=true {words}
MODEL     Region=Poly Fermi=true
{pmi}
METHOD    Type=Poisson NS=Basic LS=MUMPS
SOLVE     Type=Equilibrium
{DDML1}
SOLVE     Type=Equilibrium
{hook}SOLVE     Type=DCSWEEP VScan=Gate VStart=0 VStep={step} VStop={stop} out.prefix=iv
END
"""


def words(**models):
    """The MODEL words of a physics card, as Wafer Fab writes them."""
    return " ".join(leakage_cards("x", [], DeviceModels(**models))[1])


def capacitor(folder, name, t, stop, nmos=True, off=(), model="direct"):
    """(gate voltage, oxide field in MV/cm or None, gate current density in A/cm2); off: tunneling channels without current"""
    d = t*1e-3
    # the source supplies the inversion layer. The field is higher above it: none where the channel accumulates
    source = nmos == (stop > 0)
    deck = COLUMN.format(t=d, ox=-d, top=-d - 0.04, step=np.copysign(0.1, stop), stop=stop, DDML1=DDML1, words=words(gate_tunneling=model),
                         sub="Acceptor" if nmos else "Donor", gate="Donor" if nmos else "Acceptor",
                         bulk="5E17" if nmos else "4E17", poly="1E20" if nmos else "4.2E19", hook="" if source else "HOOK      Load=vtk\n",
                         pmi="".join(f"PMI Region=Ox Type=Band real<{x}.alpha>=0\n" for x in off),
                         source=f"PROFILE   Type=Uniform Ion={'Donor' if nmos else 'Acceptor'} N.PEAK=1E20 X.MIN=0 X.MAX=0.01 Y.TOP=0 Y.BOTTOM=0.02")
    if not source:
        deck = "\n".join(line for line in deck.splitlines() if "Source" not in line and "X.MAX=0.01 Y.TOP=0" not in line)
    work = small.genius(folder, name, deck, VAN_DORT)
    head, data = table(work / "iv.dat")
    field = None
    if not source:
        field = []
        for f in re.findall(r'file="([^"]+)"', (work / "iv.pvd").read_text()):
            u = genius_vtu.read(work / f)
            region = next(k for k, (_, material) in u["regions"].items() if material == "SiO2")
            con, off_ = u["cells"]["connectivity"], u["cells"]["offsets"]
            start = np.r_[0, off_[:-1]]
            ids = np.unique(np.concatenate([con[start[k]:off_[k]] for k in np.where(u["cell"]["region"] == region)[0]]))
            ids = ids[u["points"][ids, 0] < 1e-6]
            psi = u["point"]["potential[V]"][ids][np.argsort(u["points"][ids, 1])]
            field.append(abs(psi[-1] - psi[0])/(t*1e-1))
        field = np.array(field)
    return np.abs(column(head, data, r"Vapp\(Gate")), field, np.abs(column(head, data, r"I\(Gate"))/(0.4*1e-8)


def measured(folder, pool):
    jobs = {("inversion", t): pool.submit(capacitor, folder, f"n{t}", t, 2.4) for t in INVERSION}
    jobs |= {("accumulation", t): pool.submit(capacitor, folder, f"a{t}", t, -3.2) for t in ACCUMULATION}
    jobs |= {("holes", t): pool.submit(capacitor, folder, f"h{t}", t, -2.5, False, ("CBET", "VBET")) for t in HOLES}
    jobs |= {("gate valence electrons", t): pool.submit(capacitor, folder, f"v{t}", t, -2.5, False, ("CBET", "VBHT")) for t in VALENCE}
    jobs |= {(m, t): pool.submit(capacitor, folder, f"{m}{t}", t, -6.8, model=m) for t in FIELD for m in ("direct", "fn")}
    limits = {"inversion": (INVERSION, 0.4, 1.3), "accumulation": (ACCUMULATION, 0.7, 2.2), "holes": (HOLES, 0.4, 2.3),
              "gate valence electrons": (VALENCE, 0.4, 1.8), "direct": (FIELD, 0.7, 2.2), "fn": (FIELD, 0.7, 2.2)}
    for kind, (data, low, high) in limits.items():
        for t, points in data.items():
            v, field, j = jobs[kind, t].result()
            axis = v if field is None else field
            order = np.argsort(axis)
            ratio = {x: float(np.exp(np.interp(x, axis[order], np.log(j[order] + 1e-99))))/m for x, m in points.items()}
            print(f"  {kind}, {t} nm: simulated/measured", ", ".join(f"{r:.2f} at {x} {'V' if field is None else 'MV/cm'}" for x, r in ratio.items()))
            assert all(low < r < high for r in ratio.values()), f"{kind} {t} nm outside {low} to {high}"


# ---------------------------------------------------------------------------------------------------------------------
SWEEP = "\n".join([sweep("Gate", 0, 2, 0.5, "gate"), sweep("Drain", 0, 3, 0.5, "high"), sweep("Gate", 2, -2, -0.5, "back")])


def transistor(kind, model, solve=SWEEP):
    """The transistor of test_genius_leakage with a 2 nm oxide and one kind of gate"""
    d = MOS.format(cards=f"PMI Region=Silicon Type=Mobility Model=IALM\nMODEL Region=Silicon Fermi=false {model}", wf=4.17)
    conductor = "REGION    Label=Gate     X.MIN=0.35 X.MAX=0.65 IY.MAX=2 Material=Elec"
    contact = "CONTACT   Type=GateContact  ID=Gate WorkFunction=4.17"
    face = "FACE      Label={}     Location=TOP X.MIN=0.35 X.MAX=0.65\nFACE      Label=Body"
    assert conductor in d and contact in d
    if kind == "poly":
        d = d.replace(conductor, conductor.replace("Gate", "Poly").replace("Elec", "PolySi")).replace("FACE      Label=Body", face.format("Gate"))
        d = d.replace(contact, "PROFILE   Type=Uniform Ion=Donor N.PEAK=1E20 X.MIN=0.34 X.MAX=0.66 Y.TOP=0.02 Y.BOTTOM=0.0421\n"
                               "BOUNDARY  Type=OhmicContact ID=Gate\nMODEL Region=Poly Fermi=true")
    elif kind == "line":
        d = d.replace("Y.MESH    Y.TOP=0.022 DEPTH=0.02 N.SPACES=2\nY.MESH    DEPTH=0.002 N.SPACES=2", "Y.MESH    Y.TOP=0.002 DEPTH=0.002 N.SPACES=2")
        d = d.replace("IY.MAX=4", "IY.MAX=2").replace(conductor + "\n", "").replace("FACE      Label=Body", face.format("Gate"))
        d = d.replace("CONTACT   Type=GateContact", "BOUNDARY  Type=GateContact")
    elif kind == "resistive":
        d = d.replace("GLOBAL ", "GLOBAL ResistiveMetal=true ").replace(conductor, conductor.replace("Label=Gate ", "Label=Metal").replace("Elec", "Al"))
        d = d.replace("FACE      Label=Body", face.format("Gate"))
        d = d.replace(contact, "BOUNDARY  Type=SolderPad ID=Gate\nPMI Region=Metal Type=Basic real<AFFINITY>=4.17")
    return d[:d.index("SOLVE     Type=DCSWEEP")] + solve + "\nEND\n"


def currents(work, file):
    head, data = table(work / f"{file}.dat")
    return np.array([column(head, data, rf"I\({c}") for c in ("Gate", "Source", "Drain", "Body")])


def bookkeeping(folder, pool):
    both = words(gate_tunneling="direct", hot_carrier=True)
    assert "Tunneling.SelfConsistent=true" in both
    check, vd = {"GENIUS_GATE_CURRENT": "check"}, {"GENIUS_VANDORT": "1"}
    runs = {kind: pool.submit(run_genius, folder, kind, transistor(kind, both), check) for kind in ("metal", "poly", "line", "resistive")}
    runs["fn"] = pool.submit(run_genius, folder, "fn", transistor("metal", words(gate_tunneling="fn")), check)
    runs["poly, van Dort"] = pool.submit(run_genius, folder, "poly vd", transistor("poly", both), vd)
    # 4 V on 2 nm: the field took the whole barrier of the hot carriers away and the solver stopped
    runs["hot carriers, 4 V"] = pool.submit(run_genius, folder, "hot", transistor("metal", words(hot_carrier=True), "\n".join(
        [sweep("Drain", 0, 3, 0.5, "drain"), sweep("Gate", 0, 4, 0.5, "gate")])))
    alone = pool.submit(run_genius, folder, "poly alone", transistor("poly", "Dir.Tunneling=true"))
    two = pool.submit(small.genius, folder, "poly two", transistor("poly", both), None, 2)
    result = {}
    for name, job in runs.items():
        work, log, code = job.result()
        assert code == 0 and "SOLVE failed" not in log, f"{name}: exit {code}\n{log[-900:]}"
        gate = result[name] = currents(work, "gate")
        if name.startswith("hot"):
            assert np.isfinite(gate).all() and 0 < gate[0][-1] < 1e-7, gate[0]
            continue
        total = {f: currents(work, f) for f in ("gate", "high", "back")}
        # the n+ contacts round at about 1e-15 A, the contact of a resistive metal at 1e-13 A
        rest = max(np.abs(i.sum(axis=0)).max() for i in total.values())
        assert rest < (5e-13 if name == "resistive" else 3e-14), f"{name}: the currents add up to {rest:.1e} A"
        assert abs(gate[0][0]) < 5e-15 and gate[0][-1] > 1e-12 and total["back"][0][-1] < -1e-15, f"{name}: gate current {gate[0]} {total['back'][0]}"
        worst = [float(x) for x in re.findall(r"worst derivative error\D*([\d.]+e?[-+]?\d*)", log)]
        assert name.endswith("Dort") or len(worst) > 20 and np.median(worst) < 1e-6, f"{name}: derivatives {worst[-5:]}"
        print(f"  {name}: {gate[0][-1]:.2e} A/um at VGS = 2 V, {gate[0][0]:.0e} at 0 V, sum of the contacts {rest:.0e}",
              f"derivatives within {np.median(worst):.0e}" if worst else "")
    assert np.allclose(result["resistive"][0][1:], result["metal"][0][1:], rtol=2e-2), "resistive metal against ideal gate"
    assert np.allclose(currents(two.result(), "gate")[0][1:], result["poly"][0][1:], rtol=1e-4), "two processes"
    _, log, code = alone.result()
    assert code != 0 and "Tunneling.SelfConsistent" in log, f"polysilicon without the self-consistent solution must stop:\n{log[-500:]}"

    def conductance(kind):
        """dI(gate)/dV(gate) at VGS = 1.5 V, VDS = 0.1 V from the small-signal solver and from the DC current"""
        h = small.H
        cards = [sweep("Drain", 0, 0.1, 0.1, "d"), sweep("Gate", 0, 1.5, 0.25, "g"), f"{DDML1} {TIGHT}",
                 sweep("Gate", 1.5 - h, 1.5 + h, h, "dc_Gate"), sweep("Gate", 1.5, 1.5, 1, "back"), small.ac("Gate", "ac_Gate")]
        work = small.genius(folder, "ac " + kind, transistor(kind, both, "\n".join(cards)), VAN_DORT)
        names = ("Gate", "Source", "Drain", "Body")
        _, Y = small.admittance(work, names, ["Gate"])
        return Y[:, 0, 0].real, small.slopes(work, names, ["Gate"])[:, 0], np.abs(Y.sum(axis=0)).max()/np.abs(Y).max()
    for kind, job in {k: pool.submit(conductance, k) for k in ("metal", "poly", "line")}.items():
        G, slope, rest = job.result()
        print(f"  {kind}, small signal: dIg/dVg {G[0]:.4e} S/um, DC slope {slope[0]:.4e}")
        assert abs(G[0]/slope[0] - 1) < 2e-3 and rest < 1e-7, f"{kind}: {G} {slope} {rest:.1e}"


def main():
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(4) as pool:
        measured(Path(tmp), pool)
        bookkeeping(Path(tmp), pool)
    print("gate current: pass")


if __name__ == "__main__":
    main()
