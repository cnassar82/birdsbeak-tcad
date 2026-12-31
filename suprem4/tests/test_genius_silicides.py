#!/usr/bin/env python3
"""End-to-end Genius and Wafer Fab verification for CoSi2, NiSi, NiSi2, resistive silicides, and SchottkyContact."""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workbench"))
sys.path.insert(0, str(ROOT / "suprem_viewer"))

import contact_export  # noqa: E402
import curves  # noqa: E402
import device_deck  # noqa: E402
import genius_specs  # noqa: E402
import tcad_paths  # noqa: E402
from electrical import classical_start  # noqa: E402
from make_genius_contacts import ContactSpec, find_body_edges, parse_suprem  # noqa: E402

SUPREM4 = ROOT / "suprem4/bin/suprem4"


def run_suprem(deck: str, work: Path) -> None:
    p = work / "process.in"
    p.write_text(deck, encoding="utf-8")
    res = subprocess.run([str(SUPREM4), str(p)], cwd=work, capture_output=True, text=True, timeout=120)
    assert res.returncode == 0, f"SUPREM-IV failed:\n{res.stdout}\n{res.stderr}"


def run_genius(inp: Path) -> str:
    gbin, gdir = tcad_paths.genius()
    assert gbin and gbin.is_file(), "Genius binary not found"
    env = dict(os.environ, GENIUS_DIR=str(gdir), HWLOC_COMPONENTS="-gl",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    res = subprocess.run([str(gbin), "-i", inp.name], cwd=inp.parent, capture_output=True, text=True, timeout=60, env=env)
    assert res.returncode == 0, f"Genius failed (rc={res.returncode}):\n{res.stdout}\n{res.stderr}"
    return res.stdout + "\n" + res.stderr


def parse_iv_last(dat_path: Path, electrode: str) -> tuple[float, float]:
    """Return (V, I) from the last data row of a Genius .dat file."""
    headers = []
    rows = []
    for line in dat_path.read_text(encoding="utf-8").splitlines():
        m = re.match(r"^#\s+\d+\s+(.+)$", line)
        if m:
            headers.append(m.group(1).strip())
        elif line.strip() and not line.lstrip().startswith("#"):
            rows.append([float(x) for x in line.split()])
    assert headers and rows, f"empty Genius .dat file: {dat_path}"
    el = electrode.lower()
    vi = next(i for i, h in enumerate(headers) if re.search(rf"\bvapp\({re.escape(el)}[\)\[]", h.lower()))
    ii = next(i for i, h in enumerate(headers) if re.search(rf"\bi\({re.escape(el)}[\)\[]", h.lower()))
    return rows[-1][vi], rows[-1][ii]


def test_parsers_and_specs():
    """Unit test device_deck and genius_specs for SchottkyContact, silicide_resistive, and new materials."""
    text = """
physics mobility=IALM silicide_resistive=on
CONTACT Type=SchottkyContact ID=anode WorkFunction=4.82 Material=cosi2 Label=anode
CONTACT Type=OhmicContact ID=cathode Label=backside
test diode v.forward=0.8 v.reverse=-2.0
"""
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "schottky.inp"
        p.write_text(text, encoding="utf-8")
        dd = device_deck.parse(text, p)
        assert dd.models.silicide_resistive is True
        assert dd.contacts[0]["kind"] == "schottky"
        assert dd.contacts[0]["work_function"] == 4.82
        assert dd.contacts[0]["material"] == 13  # CoSi2

    # Verify all new materials parse in CONTACT Material=
    for mat_name, mat_id in (("cobalt", 12), ("cosi2", 13), ("nickel", 14), ("nisi", 15), ("nisi2", 16), ("cosi", 17)):
        c = device_deck.contact({"Type": "OhmicContact", "ID": "s", "Material": mat_name}, 1)
        assert c["material"] == mat_id

    # Verify Wafer Fab form helper builds SchottkyContact card
    card = genius_specs.contact_card({"id": "anode", "type": "SchottkyContact", "workfunction": "4.83", "material": "nisi2"})
    assert "Type=SchottkyContact" in card and "WorkFunction=4.83" in card and "Material=nisi2" in card
    print("  PASS device_deck & genius_specs parsing for SchottkyContact, silicide_resistive, CoSi2/NiSi/NiSi2")


def test_schottky_diode_genius():
    """End-to-end CoSi2 Schottky diode on n-Si: rectifying forward vs reverse IV in Genius."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        run_suprem("""
line x loc=0.0 spac=0.1 tag=left
line x loc=1.0 spac=0.1 tag=right
line y loc=0.0 spac=0.01 tag=top
line y loc=0.2 spac=0.02
line y loc=1.0 spac=0.1 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize phosphorus conc=1e16 orient=100
deposit cobalt thick=0.010 divisions=2
diffuse time=0.5 temp=700 nitrogen
etch cobalt all
structure outfile=sdiode.str
quit
""", work)
        nodes, tris, regions, codes, rows = parse_suprem(work / "sdiode.str", auto_name_electrodes=False)
        cosi2_reg = next(r.idx for r in regions.values() if r.mat_id == 13)
        _, numbers, owners = contact_export.build_edges(tris)
        body_edges = find_body_edges(nodes, regions, owners, numbers, 1e-6)
        contacts = [
            ContactSpec("anode", "schottky", "region", region=cosi2_reg, work_function=4.82),
            ContactSpec("cathode", "ohmic", "boundary", edges=body_edges),
        ]
        models = contact_export.DeviceModels(mobility="IALM", damping=True)
        deck, _ = contact_export.export_device(work, work / "sdiode.str", nodes, tris, regions, codes, rows, contacts, models)
        # Replace END with forward and reverse DC sweeps (use classical_start as Wafer Fab does)
        txt = classical_start(deck.read_text(encoding="utf-8")).replace(
            "\nEND\n",
            "\nSOLVE Type=DCSWEEP VScan=anode VStart=0 VStep=0.05 VStop=0.6 out.prefix=fwd\n"
            "SOLVE Type=EQUILIBRIUM\n"
            "SOLVE Type=DCSWEEP VScan=anode VStart=0 VStep=-0.2 VStop=-2.0 out.prefix=rev\n"
            "END\n",
        )
        deck.write_text(txt, encoding="utf-8")
        run_genius(deck)
        vf, ifwd = parse_iv_last(deck.parent / "fwd.dat", "anode")
        vr, irev = parse_iv_last(deck.parent / "rev.dat", "anode")
        ratio = abs(ifwd) / max(abs(irev), 1e-30)
        assert abs(vf - 0.6) < 1e-3 and abs(vr + 2.0) < 1e-3
        assert ifwd > 1e-6, f"forward Schottky current too small: {ifwd:.3e} A/um"
        assert ratio > 1e4, f"expected strong rectification (>1e4), got If={ifwd:.3e}, Ir={irev:.3e}, ratio={ratio:.2e}"
        print(f"  PASS Genius CoSi2 Schottky diode: If(0.6V)={ifwd:.3e} A/um, Ir(-2V)={irev:.3e} A/um (ratio={ratio:.1e})")


def test_resistive_silicide_bars_genius():
    """Silicide bars with ResistiveMetal=true: resistivity at 300 K and, with the temperature coefficient, at 400 K."""
    results = {}
    for mat_name, mat_id, expected_rho, tcr in (("cosi2", 13, 15.0, 3.7e-3), ("nisi", 15, 15.0, 2.2e-3), ("nisi2", 16, 45.0, 1.3e-3),
                                                ("cosi", 17, 142.0, 0.0)):
        with tempfile.TemporaryDirectory() as td:
            work = Path(td)
            # 10 um long, 0.05 um thick silicide bar on oxide with left/right Al pads
            run_suprem(f"""
line x loc=0.0 spac=0.25 tag=left
line x loc=1.0 spac=0.25
line x loc=9.0 spac=0.5
line x loc=10.0 spac=0.25 tag=right
line y loc=0.0 spac=0.01 tag=top
line y loc=0.05 spac=0.01 tag=mid
line y loc=0.25 spac=0.05 tag=bot
region oxide xlo=left xhi=right ylo=mid yhi=bot
region {mat_name} xlo=left xhi=right ylo=top yhi=mid
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize
deposit aluminum thick=0.05 divisions=2
etch aluminum start x=1.0 y=-0.2
etch continue x=9.0 y=-0.2
etch continue x=9.0 y=0.005
etch done x=1.0 y=0.005
structure outfile=bar.str
quit
""", work)
            nodes, tris, regions, codes, rows = parse_suprem(work / "bar.str", auto_name_electrodes=False)
            al_regs = sorted(
                [r.idx for r in regions.values() if r.mat_id == 6],
                key=lambda idx: min(nodes[n].x for t in tris if t.region == idx for n in t.nodes),
            )
            assert len(al_regs) == 2, f"expected 2 Al pads on {mat_name} bar, got {len(al_regs)}"
            contacts = [
                ContactSpec("left", "ohmic", "region", region=al_regs[0]),
                ContactSpec("right", "ohmic", "region", region=al_regs[1]),
            ]
            models = contact_export.DeviceModels(silicide_resistive=True, damping=True)
            deck, tif = contact_export.export_device(work, work / "bar.str", nodes, tris, regions, codes, rows, contacts, models)
            assert "ResistiveMetal=true" in deck.read_text(encoding="utf-8")
            tif_txt = tif.read_text(encoding="utf-8")
            genius_name = {"cosi2": "CoSi2", "nisi": "NiSi", "nisi2": "NiSi2", "cosi": "CoSi"}[mat_name]
            assert f" {genius_name} " in tif_txt, f"expected {genius_name} in TIF"
            txt = deck.read_text(encoding="utf-8").replace(
                "\nEND\n",
                "\nSOLVE Type=DCSWEEP VScan=right VStart=0 VStep=0.1 VStop=0.1 out.prefix=iv\nEND\n",
            )
            deck.write_text(txt, encoding="utf-8")
            run_genius(deck)
            v, i_cur = parse_iv_last(deck.parent / "iv.dat", "right")
            r_sim = abs(v / i_cur)  # Ohm for Z.Width=1 um; R_sheet = rho / t = rho(uOhm*cm)/(0.05e-4 cm) * (L/W)
            # L = 8 um between pads, W = 1 um, t = 0.05 um -> R_theory = rho(Ohm*um) * 8 / 0.05
            r_theory = (expected_rho * 1e-2) * 8.0 / 0.05
            results[mat_name] = (r_sim, r_theory)
            assert 0.85 * r_theory <= r_sim <= 1.15 * r_theory, (
                f"{mat_name} bar resistance {r_sim:.2f} Ohm vs theory {r_theory:.2f} Ohm"
            )
            assert "TExternal=300" in txt
            deck.write_text(txt.replace("TExternal=300", "TExternal=400"), encoding="utf-8")
            run_genius(deck)
            v, i_cur = parse_iv_last(deck.parent / "iv.dat", "right")
            rise = abs(v / i_cur) / r_sim - 1
            assert abs(rise - 100 * tcr) < 0.01, f"{mat_name}: resistance {100 * rise:+.1f} % at 400 K (expected {1e4 * tcr:+.1f} %)"
            print(f"  PASS Genius resistive {genius_name} bar: R={r_sim:.2f} Ohm (theory {r_theory:.2f} Ohm), {100 * rise:+.1f} % at 400 K")

    # NiSi2 (45 uOhm*cm) must be ~3x more resistive than CoSi2 (15 uOhm*cm) and NiSi (15 uOhm*cm)
    ratio = results["nisi2"][0] / results["cosi2"][0]
    assert 2.9 <= ratio <= 3.1, f"expected NiSi2/CoSi2 resistance ratio ~3.0, got {ratio:.2f}"


def _diode(work: Path, ion: str, conc: str, models, solve: str, pad: bool = True) -> tuple[Path, str]:
    """CoSi2 (10 nm Co) on uniformly doped silicon, 1 x 1 um, exported by the workbench; returns the run folder and the deck."""
    if not (work / "d.str").exists():
        run_suprem(f"""
line x loc=0.0 spac=0.25 tag=left
line x loc=1.0 spac=0.25 tag=right
line y loc=0.0 spac=0.002 tag=top
line y loc=0.2 spac=0.02
line y loc=1.0 spac=0.1 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize {ion} conc={conc} orient=100
deposit cobalt thick=0.010 divisions=2
diffuse time=0.5 temp=700 nitrogen
etch cobalt all
deposit aluminum thick=0.1 divisions=2
structure outfile=d.str
quit
""", work)
    nodes, tris, regions, codes, rows = parse_suprem(work / "d.str", auto_name_electrodes=False)
    pad_reg = next(r.idx for r in regions.values() if r.mat_id == 6)
    _, numbers, owners = contact_export.build_edges(tris)
    contacts = [
        ContactSpec("anode", "schottky", "region", region=pad_reg, work_function=4.82),
        ContactSpec("cathode", "ohmic", "boundary", edges=find_body_edges(nodes, regions, owners, numbers, 1e-6)),
    ]
    deck, _ = contact_export.export_device(work, work / "d.str", nodes, tris, regions, codes, rows, contacts, models)
    txt = classical_start(deck.read_text(encoding="utf-8")).replace("\nEND\n", "\n" + solve + "\nEND\n")
    deck.write_text(txt, encoding="utf-8")
    run_genius(deck)
    return deck.parent, txt


def _sweep(v: float, name: str, steps: int = 4) -> str:
    return f"SOLVE Type=DCSWEEP VScan=anode VStart=0 VStep={v / steps:.6g} VStop={v:.6g} out.prefix={name}"


def test_schottky_barrier_physics_genius():
    """Resistive silicide against an ideal electrode, no current at 0 V on n and p, tunnelling on heavy doping."""
    model = lambda **kw: contact_export.DeviceModels(mobility="IALM", damping=True, **kw)  # noqa: E731
    for ion, conc, v in (("phosphorus", "1e16", 0.3), ("boron", "1e16", -0.1)):
        with tempfile.TemporaryDirectory() as td:
            work, cur = Path(td), {}
            for resistive in (False, True):
                out, txt = _diode(work, ion, conc, model(silicide_resistive=resistive),
                                  "SOLVE Type=DCSWEEP VScan=anode VStart=0 VStep=0.1 VStop=0 out.prefix=zero\n" + _sweep(v, "fwd"))
                assert not resistive or "MetalSchottkyInterface" in txt, "resistive silicide: no Schottky interface card"
                cur[resistive] = parse_iv_last(out / "fwd.dat", "anode")[1]
                leak = abs(parse_iv_last(out / "zero.dat", "anode")[1])
                assert leak < 1e-9 * abs(cur[resistive]), f"{ion}: {leak:.1e} A/um at 0 V (forward {cur[resistive]:.1e})"
            assert abs(cur[True] / cur[False] - 1) < 0.03, f"{ion}: resistive {cur[True]:.3e}, ideal {cur[False]:.3e} A/um"
            print(f"  PASS CoSi2 on {ion} {conc}: no current at 0 V, resistive/ideal = {cur[True] / cur[False]:.4f} at {v} V")
    with tempfile.TemporaryDirectory() as td:
        work, cur = Path(td), {}
        for tunnel in (False, True):
            out, txt = _diode(work, "phosphorus", "1e19", model(schottky_tunneling=tunnel), _sweep(-0.1, "rev"))
            assert ("Tunneling=false" in txt) is (not tunnel)
            cur[tunnel] = abs(parse_iv_last(out / "rev.dat", "anode")[1])
        # field emission makes the contact on 1e19 cm-3 orders of magnitude more conductive than thermionic emission
        assert cur[True] > 30 * cur[False], f"tunnelling {cur[True]:.2e}, thermionic only {cur[False]:.2e} A/um"
        print(f"  PASS CoSi2 on n 1e19 at -0.1 V: {cur[False]:.2e} A/um without, {cur[True]:.2e} A/um with tunnelling")


def test_schottky_source_drain_doping_genius():
    """CoSi2 on source/drain doping, with the Poisson start the workbench puts in front.

    These solves used to diverge: the Poisson solver kept the full barrier, and the barrier followed the
    nodal carriers, so the Newton iterations cycled.  1-2e20/cm3 contacts measure some 1e-8 to 1e-7 Ohm cm2.
    """
    def run(case):
        ion, conc, fermi, tunnel = case
        with tempfile.TemporaryDirectory() as td:
            models = contact_export.DeviceModels(mobility="IALM", damping=True, fermi=fermi, schottky_tunneling=tunnel)
            out, txt = _diode(Path(td), ion, conc, models, _sweep(-0.05, "rev", 2))
            assert "Type=Poisson" in txt, "the workbench deck should start with a Poisson solve"
            v, i = parse_iv_last(out / "rev.dat", "anode")
            return abs(v / i) * 1e-8  # 1 um2 contact; the silicon underneath is included

    cases = [("phosphorus", "1e20", True, True), ("boron", "1e20", True, True),
             ("phosphorus", "3e19", True, True), ("boron", "3e19", True, True),
             ("phosphorus", "2e20", False, False), ("boron", "2e20", False, True)]
    with ThreadPoolExecutor(3) as pool:
        rho = dict(zip(cases, pool.map(run, cases)))
    for ion in ("phosphorus", "boron"):
        high, low = rho[(ion, "1e20", True, True)], rho[(ion, "3e19", True, True)]
        assert 3e-8 < high < 3e-7, f"{ion} 1e20: {high:.2e} Ohm cm2"
        assert 1e-7 < low < 2e-6 and low > high, f"{ion} 3e19: {low:.2e} Ohm cm2"
        print(f"  PASS CoSi2 on {ion}: {low:.1e} Ohm cm2 at 3e19, {high:.1e} at 1e20 (silicon included)")


def test_schottky_capacitance_genius():
    """AC sweeps of the diode at 0 and -1 V (Genius aborted here until 2026-12-30): C-V gives the doping back."""
    ac = "METHOD Type=DDMAC LS=MUMPS\nSOLVE Type=ACSWEEP ACScan=anode VAC=0.001 F.Start=1e6 F.Multiple=10 F.Stop=1e6 out.prefix=ac{}"
    with tempfile.TemporaryDirectory() as td:
        out, txt = _diode(Path(td), "phosphorus", "1e16", contact_export.DeviceModels(mobility="IALM", damping=True),
                          ac.format(0) + "\nMETHOD Type=DDML1 NS=Basic LS=MUMPS MaxIteration=80 Damping=Potential\n" + _sweep(-1.0, "dc", 10) + "\n" + ac.format(1))
        cap = []
        for k in (0, 1):
            lines = (out / f"ac{k}.dat").read_text(encoding="utf-8").splitlines()
            head = [m.group(1) for m in (re.match(r"^#\s+\d+\s+(.+)$", x) for x in lines) if m]
            row = [float(x) for x in next(x for x in lines if x.strip() and not x.startswith("#")).split()]
            cap.append(row[next(i for i, h in enumerate(head) if re.match(r"c\(anode,anode[\[)]", h, re.I))])
        eps, q, area = 11.7 * 8.854e-14, 1.602e-19, 1e-8          # F/cm, C, cm2 (1 x 1 um)
        doping = 2 / (q * eps * area**2) / (1 / cap[1] ** 2 - 1 / cap[0] ** 2)
        assert abs(doping / 1e16 - 1) < 0.1, f"C-V doping {doping:.3e} cm-3 (1e16 in the silicon), C = {cap} F"
        print(f"  PASS ACSWEEP: C(0 V)={cap[0]:.3e} F, C(-1 V)={cap[1]:.3e} F, doping from C-V {doping:.2e} (1e16)")

    # High-doping AC check: boundary CV carrier storage must preserve positive capacitance and AC KCL
    with tempfile.TemporaryDirectory() as td:
        out, _ = _diode(Path(td), "phosphorus", "1e19",
                        contact_export.DeviceModels(mobility="IALM", damping=True, schottky_tunneling=True),
                        ac.format("19"))
        lines = (out / "ac19.dat").read_text(encoding="utf-8").splitlines()
        head = [m.group(1) for m in (re.match(r"^#\s+\d+\s+(.+)$", x) for x in lines) if m]
        row = [float(x) for x in next(x for x in lines if x.strip() and not x.startswith("#")).split()]
        col = lambda pat: row[next(i for i, h in enumerate(head) if re.match(pat, h, re.I))]  # noqa: E731
        c_aa = col(r"c\(anode,anode[\[)]")
        c_ac = col(r"c\(anode,cathode[\[)]")
        g_aa = col(r"g\(anode,anode[\[)]")
        g_ac = col(r"g\(anode,cathode[\[)]")
        kcl_c = abs(c_aa + c_ac) / max(abs(c_aa), 1e-30)
        kcl_g = abs(g_aa + g_ac) / max(abs(g_aa), 1e-30)
        assert c_aa > 0 and kcl_c < 1e-4 and kcl_g < 1e-4, (
            f"1e19 AC KCL/C failure: C(a,a)={c_aa:.3e}, C(a,c)={c_ac:.3e} (err={kcl_c:.2e}), G err={kcl_g:.2e}"
        )
        print(f"  PASS ACSWEEP 1e19 (tunnelling): C(a,a)={c_aa:.3e} F > 0, KCL err C={kcl_c:.1e}, G={kcl_g:.1e}")


def test_fusi_gate_device_mesh():
    """Verify regrid device inserts 1 nm structured channel rows under a CoSi2 FUSI gate."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        run_suprem("""
line x loc=0.0 spac=0.05 tag=left
line x loc=0.5 spac=0.05 tag=right
line y loc=0.0 spac=0.01 tag=top
line y loc=0.3 spac=0.05 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize boron conc=1e17 orient=100
deposit oxide thick=0.008 divisions=2
deposit cosi2 thick=0.05 divisions=2
regrid device
structure outfile=fusi.str
quit
""", work)
        nodes, tris, regions, _, _ = parse_suprem(work / "fusi.str", auto_name_electrodes=False)
        si_ys = sorted({round(nodes[n].y, 6) for t in tris if regions[t.region].mat_id == 3 for n in t.nodes})
        first_step_nm = (si_ys[1] - si_ys[0]) * 1e3
        assert 0.7 <= first_step_nm <= 1.3, f"expected ~1 nm first silicon row under CoSi2 gate, got {first_step_nm:.2f} nm"
        print(f"  PASS regrid device under CoSi2 FUSI gate: first Si row = {first_step_nm:.2f} nm")


if __name__ == "__main__":
    print("Running Genius & Wafer Fab silicide verification tests...")
    test_parsers_and_specs()
    test_schottky_diode_genius()
    test_resistive_silicide_bars_genius()
    test_schottky_barrier_physics_genius()
    test_schottky_source_drain_doping_genius()
    test_schottky_capacitance_genius()
    test_fusi_gate_device_mesh()
    print("ALL GENIUS SILICIDE TESTS PASSED.")
