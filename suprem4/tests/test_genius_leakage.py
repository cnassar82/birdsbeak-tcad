#!/usr/bin/env python3
"""Leakage models in Genius and their switches on the physics card.

1. Trap-assisted tunneling (MODEL TAT=hurkx) against the reverse current of a measured diode: Klaassen, Solid-State
   Electronics 34 (1991), fig. 4 (the diode of Hurkx, 1989). The substrate doping (not given in the paper) and the lifetime
   are fitted at 295 K, 0.1-1.9 V; the currents at 338 K and 392 K are predictions with the same values.
2. No current at zero bias, the same current with the density-gradient solver, and unchanged numbers with TAT=no.
3. With lattice heating (DDML2) the same current, and AC with the temperature equation the same admittance as without. The
   solver without the model (HALL) and the removed word II=nonlocal stop with an error. (BBT=nonlocal and TAT=nonlocal:
   test_genius_nonlocal_tunneling.)
4. Every leakage switch of the physics card (contact_export.leakage_cards) changes the current it names on a small
   transistor, and only when it is on. The gate currents are zero with every contact at 0 V, for three work functions, with
   the van Dort and the quantum correction; hot carriers give none at VDS = 0.

Uses PREFIX/lib/genius (BIRDSBEAK_PREFIX) or Genius-TCAD-Open/build/install.
"""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "workbench"), str(ROOT / "suprem_viewer"), str(ROOT / "suprem4/tests")]
from contact_export import DeviceModels, leakage_cards  # noqa: E402
from curves import read_table  # noqa: E402
from electrical import table_column  # noqa: E402
from test_genius_3d_prism import find_genius  # noqa: E402

# reverse voltage [V]: current density [A/cm2], read from the figure
MEASURED = {295: {0.1: 1.50e-9, 0.5: 7.54e-9, 0.9: 1.755e-8, 1.3: 3.71e-8, 1.9: 1.028e-7},
            338: {0.1: 3.71e-8, 0.5: 1.198e-7, 0.9: 2.35e-7, 1.3: 4.10e-7, 1.9: 7.72e-7},
            392: {0.1: 1.05e-6, 0.5: 2.22e-6, 0.9: 3.26e-6, 1.3: 4.52e-6, 1.9: 7.17e-6}}
NA, TAU = 5.79e17, 3.3e-5       # fitted at 295 K

DIODE = """GLOBAL    TExternal={T} DopingScale=1e18 Z.Width=1.0
MESH      Type=S_Quad4
X.MESH    WIDTH=1.0  N.SPACES=2
Y.MESH    DEPTH=0.08 N.SPACES=4
Y.MESH    DEPTH=0.02 N.SPACES=10
Y.MESH    DEPTH=0.16 N.SPACES=80
Y.MESH    DEPTH=0.2  N.SPACES=6
Y.MESH    DEPTH=1    N.SPACES=5
Y.MESH    DEPTH=8    N.SPACES=8
REGION    Label=Silicon Material=Si
FACE      Label=Cathode Location=TOP
FACE      Label=Anode   Location=BOT
DOPING    Type=Analytic
PROFILE   Type=Uniform Ion=Donor    N.PEAK=2e19 X.MIN=0 X.MAX=1 Y.min=0 Y.max=0.1
PROFILE   Type=Uniform Ion=Acceptor N.PEAK={NA} X.MIN=0 X.MAX=1 Y.min=0.1 Y.max=10
BOUNDARY  ID=Anode   Type=Ohmic
BOUNDARY  ID=Cathode Type=Ohmic
METHOD    Type=Poisson NS=Basic
SOLVE
{cards}
METHOD    Type={solver} NS=Basic LS=MUMPS MaxIteration=60 toler.relax=1e4 {tolerance}
SOLVE     Type=EQUILIBRIUM
{solve}
END
"""
# leakage far below the default tolerances; at 1e19 cm-3 rounding stops such a solve
TIGHT = "elec.continuity.tol=1e-15 hole.continuity.tol=1e-18"
REVERSE = "SOLVE     Type=DCSWEEP VScan=Cathode VStart=0 VStep=0.1 VStop=1.9 out.prefix=iv"
AC = """SOLVE     Type=DCSWEEP VScan=Cathode VStart=0 VStep=0.1 VStop=1.0 out.prefix=iv
METHOD    Type=DDMAC LS=MUMPS
SOLVE     Type=ACSWEEP ACScan=Cathode VAC=0.001 F.Start=1e3 F.Multiple=10 F.Stop=1e3 out.prefix=ac"""
MOS = """GLOBAL    T=300 DopingScale=1e18 Z.Width=1.0
MESH      Type=S_Tri3
X.MESH    WIDTH=0.35 N.SPACES=8
X.MESH    WIDTH=0.3  N.SPACES=20
X.MESH    WIDTH=0.35 N.SPACES=8
Y.MESH    Y.TOP=0.022 DEPTH=0.02 N.SPACES=2
Y.MESH    DEPTH=0.002 N.SPACES=2
Y.MESH    DEPTH=0.02 N.SPACES=14
Y.MESH    DEPTH=0.18 N.SPACES=14
Y.MESH    DEPTH=0.8  N.SPACES=6
REGION    Label=Silicon  Material=Si
REGION    Label=Oxide    IY.MAX=4 Material=Ox
REGION    Label=Source   X.MAX=0.25 IY.MAX=4 Material=Elec
REGION    Label=Drain    X.MIN=0.75 IY.MAX=4 Material=Elec
REGION    Label=Gate     X.MIN=0.35 X.MAX=0.65 IY.MAX=2 Material=Elec
FACE      Label=Body     Location=BOTTOM
DOPING    Type=analytic
PROFILE   Type=Uniform  Ion=Acceptor N.PEAK=1E18 X.MIN=0.0 X.MAX=1.0 Y.TOP=0 Y.BOTTOM=1.0
PROFILE   Type=analytic Ion=Donor N.PEAK=1E20 Y.CHAR=0.04 X.MIN=0.0  X.MAX=0.34 X.CHAR=0.02
PROFILE   Type=analytic Ion=Donor N.PEAK=1E20 Y.CHAR=0.04 X.MIN=0.66 X.MAX=1.0  X.CHAR=0.02
CONTACT   Type=GateContact  ID=Gate WorkFunction={wf}
BOUNDARY  Type=OhmicContact ID=Body
BOUNDARY  Type=InsulatorInterface ID=Oxide_to_Silicon QF=0
CONTACT   Type=OhmicContact ID=Source
CONTACT   Type=OhmicContact ID=Drain
METHOD    Type=Poisson NS=Basic LS=MUMPS
SOLVE
{cards}
METHOD    Type=DDML1 NS=Basic LS=MUMPS Damping=Potential MaxIteration=60
SOLVE     Type=EQUILIBRIUM
SOLVE     Type=DCSWEEP VScan=Gate VStart=0 VStep=0.5 VStop=2 out.prefix=gate
SOLVE     Type=DCSWEEP VScan=Drain VStart=0 VStep=0.5 VStop=3 out.prefix=high
SOLVE     Type=DCSWEEP VScan=Gate VStart=2 VStep=-0.5 VStop=0 out.prefix=leak
END
"""


def genius(folder, name, deck, env=None):
    """(folder of the run, log, exit code)"""
    exe, home = find_genius()
    work = folder / re.sub(r"\W+", "_", name)
    work.mkdir()
    (work / "d.inp").write_text(deck, encoding="utf-8")
    full = {k: v for k, v in os.environ.items() if k not in ("DISPLAY", "GENIUS_VANDORT", "GENIUS_ASSEMBLY")}
    full.update(GENIUS_DIR=str(home), HWLOC_COMPONENTS="-gl", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                OMPI_MCA_orte_tmpdir_base=str(work), **(env or {}))
    r = subprocess.run([str(exe), "-i", "d.inp"], cwd=work, env=full, capture_output=True, text=True, timeout=100)
    return work, r.stdout + r.stderr, r.returncode


def column(path, name):
    head, data = read_table(path)
    return np.array(table_column(head, data, name))


def admittance(result):
    """dI/dV of the anode at the AC solve's one frequency, A/V per um: G + i w C."""
    work, log, code = result
    assert code == 0 and "SOLVE failed" not in log, f"AC: exit {code}\n{log[-800:]}"
    head, data = read_table(work / "ac.dat")
    g, c = (data[next(i for i, name in enumerate(head) if name.startswith(f"{part}(") and "Anode" in name)][0] for part in "GC")
    return abs(g) + 2j * np.pi * data[0][0] * abs(c)


def cards(**models):
    """The deck cards of a physics card, as Wafer Fab writes them."""
    m = DeviceModels(mobility="IALM", **models)
    pmi, words = leakage_cards("Silicon", ["Oxide_to_Silicon"], m)
    fermi = f"Fermi={'true' if m.fermi else 'false'}"
    return "\n".join(["PMI Region=Silicon Type=Mobility Model=IALM", *pmi, " ".join(["MODEL Region=Silicon", fermi, *words])])


def diode_cards(model, extra=""):
    return f"PMI Region=Silicon Type=Band Model=Default real<TAUN0>={TAU} real<TAUP0>={TAU}\nMODEL Region=Silicon {model} {extra}"


def diodes(folder, pool):
    tat, plain = "TAT=hurkx", ""
    runs = {(t, tat): dict(T=t, cards=diode_cards(tat)) for t in MEASURED}
    runs |= {(295, plain): dict(T=295, cards=diode_cards(plain)), (295, "TAT=no"): dict(T=295, cards=diode_cards("TAT=no")),
             (295, "QDDM"): dict(T=295, cards=diode_cards(tat, "DG.Elec=true"), solver="QDDM"),
             (295, "DDML2"): dict(T=295, cards=diode_cards(tat), solver="DDML2"),
             (295, "HALL"): dict(T=295, cards=diode_cards(tat), solver="HALL"),
             (295, "AC"): dict(T=295, cards=diode_cards(tat), solve=AC),
             (295, "AC Tl"): dict(T=295, cards=diode_cards(tat, "EB.Level=Tl"), solve=AC),
             (295, "M.TAT=0.5"): dict(T=295, cards=f"PMI Region=Silicon Type=Band Model=Default real<TAUN0>={TAU} real<TAUP0>={TAU} real<M.TAT>=0.5\nMODEL Region=Silicon {tat}")}
    runs |= {(295, w): dict(T=295, cards=diode_cards(w)) for w in ("II=nonlocal",)}
    # Auger alone in a forward junction with 1e19 cm-3 on the p side: the electron lifetime is about 0.1 us there. The electrons
    # are only about 5 % of the current (the rest are holes into the thin n+ layer), so the total moves by about 1 %
    forward = "SOLVE     Type=DCSWEEP VScan=Cathode VStart=0 VStep=-0.1 VStop=-0.8 out.prefix=iv"
    runs |= {(300, f"auger {a}"): dict(T=300, NA=1e19, cards=cards(srh=False, auger=a), solve=forward, tolerance="") for a in (True, False)}
    results = dict(zip(runs, pool.map(
        lambda k: genius(folder, f"diode {k}", DIODE.format(**{"NA": NA, "solver": "DDML1", "solve": REVERSE, "tolerance": TIGHT, **runs[k]})), runs)))

    def current(key):
        work, log, code = results[key]
        assert code == 0 and "SOLVE failed" not in log, f"diode {key}: exit {code}\n{log[-800:]}"
        return column(work / "iv.dat", "Vapp(Cathode) [V]"), np.abs(column(work / "iv.dat", "I(Anode) [A]")) * 1e8

    for t, points in MEASURED.items():
        v, j = current((t, tat))
        assert j[0] < 1e-3 * j[1], f"{t} K: {j[0]:.1e} A/cm2 at 0 V"
        ratio = np.array([j[np.argmin(abs(v - x))] / m for x, m in points.items()])
        mean = float(np.exp(np.log(ratio).mean()))
        print(f"  {t} K {'(fitted) ' if t == 295 else '(predicted)'} simulated/measured at {', '.join(map(str, points))} V:",
              " ".join(f"{r:.2f}" for r in ratio))
        low, high, near = (0.85, 1.15, 0.08) if t == 295 else (0.55, 1.4, 0.15)
        assert low < ratio.min() and ratio.max() < high and abs(mean - 1) < near, f"{t} K: {ratio}"
    v, on = current((295, tat))
    _, off = current((295, plain))
    assert np.array_equal(off, current((295, "TAT=no"))[1]), "TAT=no changes the current"
    assert off[-1] < 0.02 * on[-1], "without tunneling the diode must leak far less"
    quantum = current((295, "QDDM"))[1]
    assert np.allclose(quantum[1:], on[1:], rtol=0.02), f"density gradient: {quantum[1:] / on[1:]}"
    heated = current((295, "DDML2"))[1]
    assert np.allclose(heated[2:], on[2:], rtol=0.02), f"lattice heating: {heated[1:] / on[1:]}"
    y = {k: admittance(results[(295, k)]) for k in ("AC", "AC Tl")}
    slope = (on[11] - on[9]) / 0.2 * 1e-8           # the DC curve at 1.0 V, A/V per um
    assert abs(y["AC"].real / slope - 1) < 0.03, f"AC conductance {y['AC'].real:.3e}, slope of the DC curve {slope:.3e}"
    assert abs(y["AC Tl"] / y["AC"] - 1) < 0.02, f"AC with the lattice temperature: {y}"
    for key, text in (((295, "HALL"), "TAT=hurkx works with"),
                      ((295, "II=nonlocal"), "[ii]")):
        work, log, code = results[key]
        assert code != 0 and text in log and not (work / "iv.dat").is_file(), f"{key} must stop with an error:\n{log[-600:]}"
    heavier = current((295, "M.TAT=0.5"))[1]
    assert off[-1] < heavier[-1] < 0.7 * on[-1], f"M.TAT=0.5 must reduce TAT: {heavier[-1]:.2e} vs {on[-1]:.2e}"
    with_auger, without = (current((300, f"auger {a}"))[1][-1] for a in (True, False))
    assert with_auger > 1.005 * without, f"auger=off does not change a forward junction: {with_auger:.4e} {without:.4e}"
    print(f"  forward junction at 0.8 V: {with_auger:.1f} A/cm2 with Auger recombination, {without:.1f} without")
    print(f"  no current at 0 V; TAT=no unchanged; density gradient and lattice heating within 2 %; AC conductance {y['AC'].real / slope:.3f} of the DC slope; HALL and II=nonlocal stop with an error")


def switches(folder, pool):
    base = {}
    runs = {"default": base, "srh=off": dict(srh=False), "srh_tau=1e-9": dict(srh_tau=1e-9), "auger=off": dict(auger=False), "tat=on": dict(tat=True),
            "bbt=hurkx": dict(bbt="hurkx"), "bbt=local": dict(bbt="local"), "impact=on": dict(impact=True),
            "surface_recomb=1e6": dict(surface_recomb=1e6), "gate_tunneling=direct": dict(gate_tunneling="direct"),
            "gate_tunneling=fn": dict(gate_tunneling="fn"), "hot_carrier=on": dict(hot_carrier=True)}
    jobs = {k: dict(cards=cards(**m), wf=4.17) for k, m in runs.items()}
    for w in (4.6, 5.2):
        jobs[f"direct, {w} eV"] = dict(cards=cards(gate_tunneling="direct"), wf=w)
    # the correction moves the band edges: the levels on both sides of the oxide must still agree at zero bias
    gate_all = cards(gate_tunneling="direct", hot_carrier=True)
    jobs["direct + hot, van Dort"] = dict(cards=gate_all, wf=4.17, env={"GENIUS_VANDORT": "1"})
    # van Dort and Fermi with TAT: no large spurious body current at VDS = 0 (including accumulation VGS = -2 V)
    jobs["tat, van Dort"] = dict(cards=cards(tat=True), wf=4.17, env={"GENIUS_VANDORT": "1"},
                                 extra="\nSOLVE Type=DCSWEEP VScan=Drain VStart=3 VStep=-1 VStop=0 out.prefix=ret\n"
                                       "SOLVE Type=DCSWEEP VScan=Gate VStart=0 VStep=-0.5 VStop=-2 out.prefix=acc")
    jobs["tat, Fermi"] = dict(cards=cards(tat=True, fermi=True), wf=4.17)

    def go(k):
        j = jobs[k]
        deck = MOS.format(cards=j["cards"], wf=j["wf"])
        if j.get("extra"):
            deck = deck.replace("\nEND", j["extra"] + "\nEND")
        return genius(folder, "mos " + k, deck, j.get("env"))
    results = dict(zip(jobs, pool.map(go, jobs)))
    for k, (_, log, code) in results.items():
        assert code == 0 and "SOLVE failed" not in log, f"{k}: exit {code}\n{log[-900:]}"

    def last(k, contact, file):
        return float(column(results[k][0] / f"{file}.dat", f"I({contact}) [A]")[-1])
    ib = {k: abs(last(k, "Body", "leak")) for k in runs}         # VGS = 0, VDS = 3 V: the junction and its corner
    ig = {k: column(results[k][0] / "gate.dat", "I(Gate) [A]") for k in jobs}
    hot = {k: column(results[k][0] / "high.dat", "I(Gate) [A]") for k in jobs}
    print("  body current at VDS = 3 V [A/um]:", ", ".join(f"{k} {ib[k]:.1e}" for k in runs))
    reference = ib["default"]
    assert ib["srh=off"] < 0.1 * reference, "srh=off must remove the generation current"
    for k in ("srh_tau=1e-9", "tat=on", "bbt=hurkx", "bbt=local", "impact=on"):
        assert ib[k] > 1.2 * reference, f"{k} does not raise the body current: {ib[k]:.2e} against {reference:.2e}"
    assert ib["surface_recomb=1e6"] > 1.05 * reference, f"surface_recomb: {ib['surface_recomb=1e6']:.3e} against {reference:.3e}"
    for k in runs:
        gate = "gate_tunneling" in k or "hot" in k
        assert gate or (not ig[k].any() and not hot[k].any()), f"{k} gives a gate current"
    print("  gate current at VGS = 2 V, VDS = 0 [A/um]:", ", ".join(f"{k} {ig[k][-1]:.1e}" for k in jobs if ig[k].any()))
    assert ig["gate_tunneling=direct"][-1] > 1e-10 and 0 < ig["gate_tunneling=fn"][-1] < ig["gate_tunneling=direct"][-1]
    for k in jobs:
        if "direct" in k:
            assert abs(ig[k][0]) < 2e-4 * np.abs(ig[k]).max(), f"{k}: gate current {ig[k][0]:.2e} A/um with every contact at 0 V"
    assert not ig["hot_carrier=on"].any(), "hot carriers without a drain voltage"
    assert hot["hot_carrier=on"][0] == 0 and hot["hot_carrier=on"][-1] > 0, f"hot-carrier current {hot['hot_carrier=on']}"
    # van Dort + TAT must not generate spurious body current at VDS = 0 in accumulation (was 2.2e-12 A/um)
    ib_vd_acc = abs(last("tat, van Dort", "Body", "acc"))
    ib_vd_leak = abs(last("tat, van Dort", "Body", "leak"))
    ib_fermi_leak = abs(last("tat, Fermi", "Body", "leak"))
    assert ib_vd_acc < 1e-13, f"tat + van Dort accumulation current at VDS=0: {ib_vd_acc:.2e} A/um"
    assert 0.5 * ib["tat=on"] < ib_vd_leak < 1.6 * ib["tat=on"], f"tat + van Dort leak {ib_vd_leak:.2e} vs {ib['tat=on']:.2e}"
    assert 0.7 * ib["tat=on"] < ib_fermi_leak < 1.3 * ib["tat=on"], f"tat + Fermi leak {ib_fermi_leak:.2e} vs {ib['tat=on']:.2e}"
    print("  hot-carrier gate current at VDS = 0 ... 3 V [A/um]:", " ".join(f"{x:.1e}" for x in hot["hot_carrier=on"]))


def main():
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(4) as pool:
        diodes(Path(tmp), pool)
        switches(Path(tmp), pool)
    print("leakage models: pass")


if __name__ == "__main__":
    main()
