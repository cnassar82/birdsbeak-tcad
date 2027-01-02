#!/usr/bin/env python3
"""Self-heating and tests in time of Genius, through the cards and result code of the Wafer Fab tests.

Heat: all the electrical power leaves through the thermal resistance at the backside, in both solvers that have a lattice
temperature. Time: the terminal currents add up to zero with displacement currents in every insulator, a slow pulse gives the
charge back, a particle strike collects the charge it created, light stops when its source is off, and the output of an
inverter lies on the load line of its transistor. A 3D device behaves as the 2D one it was made from.
"""

from __future__ import annotations

import json
import re
import shutil
import sys
import tempfile
import traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "workbench"), str(ROOT / "suprem4/tests")]
import device_deck  # noqa: E402
import electrical  # noqa: E402
import genius_vtu  # noqa: E402
import implant_study  # noqa: E402
import thermal  # noqa: E402
import time_tests  # noqa: E402
import test_genius_assembly as mos  # noqa: E402
from extrude_3d import extrude_tif2d_to_tif3d  # noqa: E402
from test_genius_ac_mosfet import DDML1, ac, admittance, column, genius, model, sweep, table  # noqa: E402

REGIONS = ("NSilicon", "NOxide", "NSource", "NDrain")
CONTACTS = ("NGate", "NDrain", "NSource", "NSubstrate")
MOSFET = mos.DECK.format(mesh="S_Tri3", models=mos.IALM + model("Fermi=false"), doping=mos.DEFAULT_DOPING, export="", sweeps="")
MOSFET = MOSFET[:MOSFET.index("METHOD    Type=Poisson")] + mos.IALM + model("Fermi=false") + f"\n{DDML1}\n"
MOSFET = MOSFET.replace("Y.BOTTOM=1.0", "Y.BOTTOM=1.2")          # the mesh is deeper: an undoped last row charges for microseconds
MOSFET = re.sub(r"(?m)^(BOUNDARY .*ID=NSubstrate|CONTACT .*)$", r"\1 Res=0 Cap=0 Ind=0", MOSFET)

DIODE = """GLOBAL TExternal=300 DopingScale=1e18 Z.Width=1.0
MESH Type=S_Quad4
X.MESH WIDTH=1.6 N.SPACES=8 h2=0.06
X.MESH WIDTH=0.8 N.SPACES=12
X.MESH WIDTH=1.6 N.SPACES=8 h1=0.06
Y.MESH DEPTH=0.2 N.SPACES=6
Y.MESH DEPTH=0.4 N.SPACES=14
Y.MESH DEPTH=3.4 N.SPACES=24
REGION Label=Silicon Material=Si
FACE Label=Cathode Location=TOP
FACE Label=Anode Location=BOT
DOPING Type=Analytic
PROFILE Type=Uniform Ion=Donor N.PEAK=1e19 X.MIN=0 X.MAX=4 Y.min=0 Y.max=0.2
PROFILE Type=Uniform Ion=Acceptor N.PEAK=1e14 X.MIN=0 X.MAX=4 Y.min=0.2 Y.max=60
PROFILE Type=Uniform Ion=Acceptor N.PEAK=1e18 X.MIN=0 X.MAX=4 Y.min=3.95 Y.max=60
BOUNDARY ID=Anode Type=OhmicContact Res=0 Cap=0 Ind=0
BOUNDARY ID=Cathode Type=OhmicContact Res=0 Cap=0 Ind=0 reflection=false
PMI Region=Silicon Type=Band Model=Default real<TAUN0>={tau} real<TAUP0>={tau}
MODEL Region=Silicon Fermi=false
""" + DDML1 + "\n"

# metal gate on oxide with nitride beside it, and source and drain metal through both
CORNER_REGIONS = {"NSilicon": "Si", "NOxide": "Ox", "Nitride": "Nit", "Nitride2": "Nit", "NGate": "Elec", "NSource": "Elec", "NDrain": "Elec"}
CORNER = """GLOBAL    TExternal=300 DopingScale=1e18 Z.Width=1.0
IMPORT    TIFFile="device.tif"
CONTACT   Type=GateContact  ID=NGate WorkFunction=4.17 Res=0 Cap=0 Ind=0
CONTACT   Type=OhmicContact ID=NSource Res=0 Cap=0 Ind=0
CONTACT   Type=OhmicContact ID=NDrain Res=0 Cap=0 Ind=0
BOUNDARY  Type=OhmicContact ID=NSubstrate Res=0 Cap=0 Ind=0
"""


def corner_mesh(path, coarse=False):
    """TIF file of the structure: gate metal down to 10 nm of oxide, nitride on both sides of it, source and drain metal on the silicon"""
    xs = np.concatenate([np.linspace(0, 0.3, 5), np.linspace(0.3, 0.5, 6)[1:], np.linspace(0.5, 1.5, 15)[1:],
                         np.linspace(1.5, 1.7, 6)[1:], np.linspace(1.7, 2, 5)[1:]])
    ys = np.concatenate([np.linspace(-0.11, -0.01, 5), [-0.005], np.geomspace(0.01, 0.61, 19) - 0.01])
    if coarse:
        xs = np.array([0, 0.15, 0.3, 0.4, 0.45, 0.5, 0.6, 0.8, 1, 1.2, 1.4, 1.5, 1.55, 1.6, 1.7, 1.85, 2])
        ys = np.array([-0.11, -0.06, -0.01, -0.005, 0, 0.001, 0.003, 0.007, 0.015, 0.03, 0.06, 0.1, 0.17, 0.3, 0.45, 0.6])
    names = list(CORNER_REGIONS)

    def region(x, y):
        if y > 0:
            return "NSilicon"
        if x < 0.3 or x > 1.7:
            return "NSource" if x < 1 else "NDrain"
        if y > -0.01:
            return "NOxide"
        return "NGate" if 0.5 < x < 1.5 else "Nitride" if x < 1 else "Nitride2"

    node = lambda i, j: j*len(xs) + i + 1  # noqa: E731
    last, triangles = len(ys) - 1, []
    for j in range(last):
        for i in range(len(xs) - 1):
            k = names.index(region((xs[i] + xs[i + 1])/2, (ys[j] + ys[j + 1])/2)) + 1
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            triangles += [(k, a, b, c), (k, a, c, d)]
    sides = {}
    for number, (_, *corners) in enumerate(triangles, 1):
        for k in range(3):
            sides.setdefault(tuple(sorted(set(corners) - {corners[k]})), []).append(number)
    # the outline of every region: edges between two of them or on the outside
    around = {side: {triangles[n - 1][0] for n in found} for side, found in sides.items()}
    edges = {side: k for k, side in enumerate((s for s, found in sides.items() if len(found) == 1 or len(around[s]) == 2), 1)}
    lines = ["h TIF V1.2.1 corner"] + [f"c {node(i, j)} {x:.9g} {y:.9g} 0" for j, y in enumerate(ys) for i, x in enumerate(xs)]
    lines += [f"e {k} {a} {b} 0" for (a, b), k in edges.items()]
    for k, name in enumerate(names, 1):
        lines += [f"r {k} {CORNER_REGIONS[name]} {name}"] + [f"b {number}" for side, number in edges.items() if k in around[side]]
    bottom = node(0, last)
    lines += [f"i {len(names) + 1} Vacuum NSubstrate 0"] + [f"j {number}" for side, number in edges.items() if min(side) >= bottom]
    for number, (k, *corners) in enumerate(triangles, 1):          # the neighbour across from each corner, -1024 outside
        near = [next((n for n in sides[tuple(sorted(set(corners) - {c}))] if n != number), -1024) for c in corners]
        lines.append(" ".join(map(str, ["t", number, k, *corners, *near])))
    lines.append("s 2 Accept Donor")
    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            if y >= -1e-12:
                donor = 1e20*np.exp(-(max(y, 0)/0.06)**2)*np.exp(-(max(min(x, 2 - x) - 0.45, 0)/0.05)**2)
                lines.append(f"n {node(i, j)} Si 1e17 {donor:.6e}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run(folder, name, head, card, physics="", regions=REGIONS, sink="NSubstrate", export="", mesh=None, width=1.0):
    """Runs a `test` card of a device file with its physics card; {prefix: (folder, measurement)}"""
    deck = device_deck.parse(f"physics {physics}\nCONTACT Type=OhmicContact ID=x\n{card}")
    test, out = deck.tests[0], {}
    again = device_deck.parse("CONTACT Type=OhmicContact ID=x\n" + device_deck.test_card(test["kind"], test["values"])).tests[0]
    assert again["values"] == test["values"], card
    values = time_tests.aimed(test["kind"], test["values"], mesh) if mesh else test["values"]
    for prefix, content in implant_study.test_contents(test["kind"], values, test["cards"], head, "", deck.models, regions,
                                                       sink, export=export, width=width):
        if mesh:
            (folder / f"{name}_{prefix}").mkdir()
            shutil.copy(mesh, folder / f"{name}_{prefix}")
        work = genius(folder, f"{name}_{prefix}", content)
        log = work / "run.log"
        log.write_text((work / "ac.inp.log").read_text(errors="replace"), encoding="utf-8")
        assert not electrical.collect_measurements(work, work / "ac.inp", "Completed")
        out[prefix] = work, json.loads((work / f"{prefix}.measurement.json").read_text(encoding="utf-8"))
    return out


def only(results):
    (found,) = results.values()
    return found[0], found[1], found[1].get("result", {})


# ---------------------------------------------------------------------------------------------------------------------
def test_heat(folder, pool):
    """P·Rth at the backside, the same temperature from both solvers, and less current than at 300 K"""
    card = "test output drain=NDrain gate=NGate source=NSource vgs=2 vds.stop=2 vds.step=0.25"
    cases = {"cold": "", "lattice": "self_heating=lattice rth=3e5", "ideal": "self_heating=lattice", "energy": "self_heating=energy rth=3e5"}
    # EBML3 with the lattice temperature alone has to give what DDML2 gives; with the carrier temperatures only a low drain voltage is run
    jobs = {name: pool.submit(run, folder, "heat_" + name, MOSFET, card if name != "energy" else card.replace("stop=2", "stop=0.2").replace("0.25", "0.1"),
                              physics) for name, physics in cases.items()}
    found = {name: only(job.result()) for name, job in jobs.items()}
    drain = {}
    for name, (work, _, result) in found.items():
        head, data = table(next(work.glob("output_vg0*[0-9].dat")))
        drain[name] = column(head, data, r"I\(NDrain")
        if name == "cold":
            assert "Tmax_K" not in result, result
            continue
        vtu = genius_vtu.read(work / "output_final.vtu")
        x, y = vtu["points"][:, 0], vtu["points"][:, 1]
        T = np.asarray(vtu["point"]["temperature[K]"], dtype=float)
        bottom = np.flatnonzero(np.isclose(np.abs(y), np.abs(y).max()))
        bottom = bottom[np.argsort(x[bottom])]
        backside = np.trapezoid(T[bottom], x[bottom])/np.ptp(x) - 300
        power = data[-1, head.index("Power [W]")]
        rth = max(3e5 if "rth" in cases[name] else 0, thermal.IDEAL_RTH)
        print(f"  heat, {name}: {power*1e3:.3f} mW, backside {backside:.3f} K above the ambient (P Rth {power*rth:.3f}), peak {result['DeltaT_K']:.2f} K")
        assert abs(T.max() - result["Tmax_K"]) < 0.02, f"{name}: Tmax {result['Tmax_K']} K in the table, {T.max()} K in the solution"
        assert abs(backside - power*rth) < 5e-3*power*rth + 2e-3, f"{name}: the heat that leaves is not the electrical power"
    assert np.all(drain["lattice"][3:] < drain["cold"][3:]) and drain["lattice"][-1] < 0.98*drain["cold"][-1], drain
    assert drain["lattice"][-1] < drain["ideal"][-1] < drain["cold"][-1], drain
    assert found["energy"][2]["DeltaT_K"] > 0.1, found["energy"][2]
    # the other lattice temperature solver
    text = (found["lattice"][0] / "ac.inp").read_text(encoding="utf-8").replace("Type=DDML2", "Type=EBML3")
    work = genius(folder, "heat_ebml3", text)
    head, data = table(next(work.glob("output_vg0*[0-9].dat")))
    assert np.allclose(column(head, data, r"I\(NDrain")[1:], drain["lattice"][1:], rtol=2e-3), "DDML2 and EBML3 differ"
    assert abs(data[-1, head.index("Tmax [K]")] - found["lattice"][2]["Tmax_K"]) < 0.1


def test_temperatures(folder):
    """`temps=`: one run per ambient temperature, and the report over them"""
    results = run(folder, "temps", MOSFET, "test transfer drain=NDrain gate=NGate source=NSource vds=0.05 vgs.stop=2 vgs.step=0.1 temps=300,400")
    assert list(results) == ["transfer_300K", "transfer_400K"], list(results)
    electric = folder / "electrical"
    for prefix, (work, _) in results.items():
        target = electric / prefix / "case-001"
        target.parent.mkdir(parents=True)
        work.rename(target)
    report = json.loads(Path(thermal.summary(electric, "transfer", [300.0, 400.0])).read_text(encoding="utf-8"))
    result = report["result"]
    print(f"  temps=300,400: dVT/dT {result['dVT_lin_dT_mV_K']:.2f} mV/K, activation energy of Ioff {result.get('Ea_eV', 0):.2f} eV")
    assert result["points"] == 2 and -4 < result["dVT_lin_dT_mV_K"] < -0.3, result
    assert len(report["curves"]) == 2 and all((electric / "transfer_temps/case-001" / c["file"]).is_file() for c in report["curves"])


def test_pulse(folder):
    """The current after the edge is the DC current, the gate takes its charge back, and no charge is lost"""
    work, _, result = only(run(folder, "pulse", MOSFET, "test transient contact=NGate sense=NDrain v.low=0 v.high=2 bias=1 t.rise=5e-10 "
                               "t.hold=1e-9 t.fall=5e-10 t.stop=6e-9"))
    head, data = table(work / "transient.dat")
    dt = np.diff(np.concatenate([[0], data[:, 0]]))
    gate = column(head, data, r"I\(NGate")
    back = abs((gate*dt).sum())/result["Q_drive_C"]
    dc = genius(folder, "pulse_dc", MOSFET + "METHOD Type=Poisson NS=Basic LS=MUMPS\nSOLVE\n" + DDML1 + "\nSOLVE Type=EQUILIBRIUM\n"
                + sweep("NGate", 0, 2, 0.25, "g") + "\n" + sweep("NDrain", 0, 1, 0.25, "d") + "\nEND\n")
    names, values = table(dc / "d.dat")
    steady = column(names, values, r"I\(NDrain")[-1]
    print(f"  pulse: gate charge {result['Q_drive_C']*1e15:.3f} fC/um, {back:.1e} of it left at the end, on-current {result['I_on_A']/steady:.5f} of DC, "
          f"currents add up within {result['kcl_error']:.1e}")
    assert abs(result["I_on_A"]/steady - 1) < 2e-3 and back < 5e-3 and result["kcl_error"] < 1e-6, result
    assert 0 < result["t_on_s"] < 5e-10 and result["Q_drive_C"] > 0 and result["E_J"] > 0, result


def corner(folder, method, ranks=1):
    """Metal between two insulators holds their common corner at its own potential, and its displacement current counts once"""
    (folder / f"corner_{method}_{ranks}").mkdir()
    corner_mesh(folder / f"corner_{method}_{ranks}" / "device.tif")
    head = CORNER + mos.IALM + "MODEL Region=NSilicon Fermi=false" + (" EB.Level=Tl" if method == "EBML3" else "") + "\n"
    if method == "EBML3":
        head += "".join(f"MODEL Region={name} EB.Level=Tl\n" for name in CORNER_REGIONS if name != "NSilicon")
    # DDML2 has no small-signal equations: the AC solver takes the EBML3 ones
    small = "" if method == "DDML2" else "\n" + ac("NGate", "ac_NGate").replace("DDML1", method)
    start = f"METHOD Type=Poisson NS=Basic LS=MUMPS\nSOLVE\n{DDML1}\nSOLVE Type=EQUILIBRIUM\n{DDML1.replace('DDML1', method)}\nSOLVE Type=EQUILIBRIUM\n"
    work = genius(folder, f"corner_{method}_{ranks}", head + start + sweep("NDrain", 0, 1, 0.25, "d") + small + """
VSOURCE Type=VDC ID=VD Tdelay=0 Vconst=1
ATTACH Electrode=NDrain VApp=VD
VSOURCE Type=VPULSE ID=VG Tdelay=1e-12 Tr=1e-11 Tf=1e-11 Pw=1e-9 Pr=1 Vlo=0 Vhi=2
ATTACH Electrode=NGate VApp=VG
SOLVE Type=TRANSIENT TS=BDF2 TStart=0 TStep=2e-13 TStepMax=1e-12 TStop=1.1e-11 out.prefix=t
EXPORT VTKFile=end.vtu
END
""", ranks=ranks)
    names, data = table(work / "t.dat")
    current = np.array([data[:, i] for i, name in enumerate(names) if re.match(r"I\([^)]*\) \[A\]$", name)])
    kcl = np.abs(current.sum(axis=0)).max()/np.abs(current).max()
    vtu = genius_vtu.read(work / "end.vtu")
    p, V = vtu["points"], np.asarray(vtu["point"]["potential[V]"], dtype=float)
    con, off, region = vtu["cells"]["connectivity"], vtu["cells"]["offsets"], vtu["cell"]["region"]
    first = np.concatenate([[0], off[:-1]])
    worst = 0
    for number, (name, _) in vtu["regions"].items():
        if name in ("NGate", "NSource", "NDrain"):
            nodes = np.unique(np.concatenate([con[first[k]:off[k]] for k in np.flatnonzero(region == number)]))
            # the contact on silicon has the potential of the silicon
            nodes = nodes[p[nodes, 1] < p[nodes, 1].max() - 1e-6] if name != "NGate" else nodes
            worst = max(worst, float(np.ptp(V[nodes])))
    signal = 0
    if small:
        _, Y = admittance(work, CONTACTS, ["NGate"])
        signal = (np.abs(Y.sum(axis=0))/np.abs(Y).max(axis=0)).max()
    print(f"  metal between two insulators, {method} on {ranks}: potential in the metal within {worst*1e3:.1e} mV, currents add up within {kcl:.1e}, small signal {signal:.1e}")
    assert worst < 1e-3, f"{method}: {worst} V between the nodes of a metal"
    assert kcl < 1e-6 and signal < 1e-6, f"{method}: {kcl:.1e} of the largest current is missing, {signal:.1e} of the small signal"


def test_strike(folder, pool):
    """Every pair of the track is collected in a diode with a long lifetime, whatever the time steps and the way to say LET"""
    card = "test see contact=Cathode bias=5 let=0.1 x=2 radius=0.1 t.stop=4e-8"
    jobs = [pool.submit(run, folder, name, DIODE.format(tau="1e-5"), card + words, regions=("Silicon",), sink="Anode")
            for name, words in (("see", ""), ("see_steps", " dt.max=2e-9 t.peak=2e-11"))]
    made, collected = [], []
    for job in jobs:
        _, _, result = only(job.result())
        # 0.1 MeV cm2/mg in 4 um of silicon: 23.2 MeV/cm * 4e-4 cm / 3.6 eV
        track = 0.1*1e6*2.32e3*1e-4*4/3.6*1.602e-19
        made.append(result["Q_created_C"])
        collected.append(result["collected"])
        print(f"  strike: created {result['Q_created_C']/track:.4f} of LET x length / 3.6 eV, collected {result['collected']:.4f} of it, "
              f"currents add up within {result['kcl_error']:.1e}")
        # 5 % of the track is in the n+ layer below the contact: some of its holes recombine there
        assert abs(result["Q_created_C"]/track - 1) < 0.005 and 0.95 < result["collected"] < 1 and result["kcl_error"] < 1e-6, result
    assert abs(made[0]/made[1] - 1) < 1e-6 and abs(collected[0]/collected[1] - 1) < 1e-3, (made, collected)


def test_light(folder):
    """The photocurrent is less than the absorbed light, the pulse starts and ends in the dark"""
    work, _, result = only(run(folder, "light", DIODE.format(tau="1e-5"), "test optical contact=Cathode bias=2 wavelength=0.5 intensity=1 t.on=2e-8",
                               regions=("Silicon",), sink="Anode"))
    head, data = table(work / "optical.dat")
    current = np.abs(column(head, data, r"I\(Cathode"))
    print(f"  light, 0.5 um: absorbed {result['absorbed']:.3f}, quantum efficiency {result['QE']:.3f}, rise {result.get('t_rise_s', 0)*1e9:.2f} ns, "
          f"end of the run {current[-1]/result['I_photo_A']:.1e} of the photocurrent")
    # silicon at 0.5 um: reflects 0.38 to 0.39, and 4 um absorb 99 % of the rest
    assert 0.58 < result["absorbed"] < 0.63 and 0.3 < result["QE"] <= result["absorbed"], result
    assert "t_rise_s" in result and abs(current.max()/result["I_photo_A"] - 1) < 0.02, result
    assert current[0] < 0.02*result["I_photo_A"] and current[-1] < 0.02*result["I_photo_A"], "light after its source is off"


def test_recovery(folder):
    """A diode switched from forward to reverse: a reverse current until the stored charge is gone"""
    head = DIODE.format(tau="1e-9")
    _, _, result = only(run(folder, "recovery", head, "test transient contact=Anode sense=Anode v.low=-1 v.high=0.8 t.rise=1e-10 t.hold=2e-8 t.fall=1e-10 "
                            "t.stop=4e-8", regions=("Silicon",), sink="Anode"))
    stored = result["I_on_A"]*1e-9*2
    print(f"  diode recovery: forward {result['I_on_A']*1e6:.1f} uA, reverse peak {result['I_rr_A']*1e6:.1f} uA, {result['Q_rr_C']*1e15:.1f} fC in {result['t_rr_s']*1e9:.2f} ns")
    assert result["I_rr_A"] > 0 and 0 < result["Q_rr_C"] < stored and result["t_rr_s"] > 0 and result["kcl_error"] < 1e-6, result


def test_inverter(folder):
    """Every point of the transfer curve is on the load line: the transistor alone carries the load's current at that output voltage"""
    work, data, result = only(run(folder, "inverter", MOSFET, "test inverter drain=NDrain gate=NGate source=NSource vdd=2 load=5e5 cap=2e-15 vin.step=0.1 t.edge=5e-11"))
    head, values = table(work / "inverter.dat")
    vin, current = column(head, values, r"Vapp\(NGate"), column(head, values, r"I\(NDrain")
    vout = 2 - 5e5*current
    k = int(np.argmin(np.abs(vout - 1)))
    dc = genius(folder, "inverter_dc", MOSFET + "METHOD Type=Poisson NS=Basic LS=MUMPS\nSOLVE\n" + DDML1 + "\nSOLVE Type=EQUILIBRIUM\n"
                + sweep("NGate", 0, vin[k], 0.1, "g") + "\n" + sweep("NDrain", 0, vout[k] - 0.01, 0.1, "d0") + "\n"
                + sweep("NDrain", vout[k] - 0.01, vout[k] + 0.01, 0.01, "d") + "\nEND\n")
    names, sheet = table(dc / "d.dat")
    v, i = column(names, sheet, r"Vapp\(NDrain"), column(names, sheet, r"I\(NDrain")
    line = 2 - 5e5*i
    crossing = float(np.interp(0, (v - line), v))
    print(f"  inverter: VOH {result['VOH_V']:.3f} V, VOL {result['VOL_V']:.3f} V, VM {result['VM_V']:.3f} V, gain {result['gain_max']:.1f}, "
          f"{(vout[k] - crossing)*1e6:.1f} uV from the load line, delays {result['tpHL_s']*1e12:.0f} and {result['tpLH_s']*1e12:.0f} ps")
    assert abs(vout[k] - crossing) < 1e-3, f"{vout[k]} V in the inverter, {crossing} V on the load line"
    assert result["VOL_V"] < 0.3 < 1.9 < result["VOH_V"] and result["gain_max"] > 1 and result["tpLH_s"] > result["tpHL_s"] > 0, result
    # 5e5 ohm x 2 fF = 1 ns and the junction: ln 2 of it at least
    assert result["tpLH_s"] > 0.69e-9 and [r["label"] for r in data["reports"]] == ["Switching"], result


def test_extruded(folder, pool):
    """The same transistor in 2D and 0.4 um wide in 3D: the same temperature, charge of a pulse and charge of a strike"""
    width, small = 0.4, folder / "extruded"
    small.mkdir()
    flat, deep = small / "device.tif", small / "device.tif3d"
    corner_mesh(flat, coarse=True)
    extrude_tif2d_to_tif3d(flat, deep, [0, width/2, width], drop_elec_regions=False, body_contact_name="NSubstrate")
    head = CORNER + mos.IALM + "MODEL Region=NSilicon Fermi=false\n" + DDML1 + "\n"
    deeper = head.replace('TIFFile="device.tif"', 'TIF3DFile="device.tif3d"').replace(" Z.Width=1.0", "")
    cards = {"heat": ("test output drain=NDrain gate=NGate source=NSource vgs=2 vds.stop=1 vds.step=0.5", "self_heating=lattice rth=3e5"),
             "pulse": ("test transient contact=NGate sense=NDrain v.high=2 bias=1", ""),
             "strike": ("test see contact=NDrain gate=NGate bias=1 let=0.1 t.stop=1e-10 angle=20", "")}
    jobs = {(name, dim): pool.submit(run, small, f"{name}{dim}", *((head, card, physics) if dim == 2 else (deeper, card, physics)),
                                     regions=tuple(CORNER_REGIONS), mesh=flat if dim == 2 else deep, width=1.0 if dim == 2 else width)
            for name, (card, physics) in cards.items() for dim in (2, 3)}
    found = {key: only(job.result())[2] for key, job in jobs.items()}
    rise = [found["heat", dim]["DeltaT_K"] for dim in (2, 3)]
    charge = [found["pulse", 2]["Q_drive_C"], found["pulse", 3]["Q_drive_C"]/width]
    created = [found["strike", dim]["Q_created_C"] for dim in (2, 3)]
    part = [found["strike", dim]["collected"] for dim in (2, 3)]
    print(f"  2D and 3D: {rise[0]:.2f} and {rise[1]:.2f} K, gate charge {charge[0]*1e15:.4f} and {charge[1]*1e15:.4f} fC/um, "
          f"strike created {created[0]*1e15:.4f} and {created[1]*1e15:.4f} fC, collected {part[0]:.3f} and {part[1]:.3f}")
    assert abs(rise[1]/rise[0] - 1) < 0.03 and abs(charge[1]/charge[0] - 1) < 5e-3, (rise, charge)
    assert abs(created[1]/created[0] - 1) < 1e-4 and abs(part[1] - part[0]) < 0.08, (created, part)
    assert all(found[name, 3]["kcl_error"] < 1e-6 for name in ("pulse", "strike")), found


def main():
    with tempfile.TemporaryDirectory(prefix="tt_") as td, ThreadPoolExecutor(6) as pool, ThreadPoolExecutor(12) as tests:
        folder = Path(td)
        jobs = [tests.submit(test_heat, folder, pool), tests.submit(test_strike, folder, pool), tests.submit(test_extruded, folder, pool)]
        jobs += [tests.submit(test, folder) for test in (test_temperatures, test_pulse, test_light, test_recovery, test_inverter)]
        jobs += [tests.submit(corner, folder, *case) for case in (("DDML1",), ("DDML1", 2), ("DDML2",), ("EBML3",))]
        failed = [error for job in jobs if (error := job.exception())]
    for error in failed:
        where = traceback.extract_tb(error.__traceback__)[-1]
        print(f"  FAILED {where.name}, line {where.lineno}: {type(error).__name__}: {str(error)[:600]}")
    if failed:
        sys.exit(f"{len(failed)} of {len(jobs)} checks failed")
    print("PASS self-heating and tests in time")


if __name__ == "__main__":
    main()
