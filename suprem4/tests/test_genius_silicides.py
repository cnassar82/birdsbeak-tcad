#!/usr/bin/env python3
"""End-to-end Genius and Wafer Fab verification for TiSi2, CoSi2, NiSi, NiSi2, resistive silicides, and SchottkyContact."""

from __future__ import annotations

import math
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
from suprem_env import suprem_env  # noqa: E402
from test_genius_3d_prism import find_genius  # noqa: E402


def find_suprem() -> Path:
    """TCAD_SUPREM4, else the installation under test (BIRDSBEAK_PREFIX), else the build of this checkout: a checkout may have none"""
    installed = Path(os.environ.get("BIRDSBEAK_PREFIX") or "/nonexistent") / "bin/suprem4"
    return installed if not os.environ.get("TCAD_SUPREM4") and installed.is_file() else tcad_paths.suprem4()


def run_suprem(deck: str, work: Path) -> None:
    p = work / "process.in"
    p.write_text(deck, encoding="utf-8")
    exe = find_suprem()
    res = subprocess.run([str(exe), str(p)], cwd=work, capture_output=True, text=True, timeout=120, env=suprem_env(exe))
    assert res.returncode == 0, f"SUPREM-IV failed:\n{res.stdout}\n{res.stderr}"


def run_genius(inp: Path) -> str:
    gbin, gdir = find_genius()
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
                                                ("cosi", 17, 142.0, 0.0), ("tisi2", 10, 16.0, 3.8e-3)):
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
            genius_name = {"cosi2": "CoSi2", "nisi": "NiSi", "nisi2": "NiSi2", "cosi": "CoSi", "tisi2": "TiSi2"}[mat_name]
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


COBALT = "deposit cobalt thick=0.010 divisions=2\ndiffuse time=0.5 temp=700 nitrogen\netch cobalt all\n"
TITANIUM = "deposit titanium thick=0.030 divisions=3\ndiffuse time=0.25 temp=650 nitrogen\netch titanium all\n"


def _diode(work: Path, ion: str, conc: str, models, solve: str, metal: str = COBALT, wf: float = 4.82) -> tuple[Path, str]:
    """Silicide (default CoSi2 from 10 nm Co) on uniformly doped silicon, 1 x 1 um, exported by the workbench; returns the run folder and the deck."""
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
{metal}deposit aluminum thick=0.1 divisions=2
structure outfile=d.str
quit
""", work)
    nodes, tris, regions, codes, rows = parse_suprem(work / "d.str", auto_name_electrodes=False)
    pad_reg = next(r.idx for r in regions.values() if r.mat_id == 6)
    _, numbers, owners = contact_export.build_edges(tris)
    contacts = [
        ContactSpec("anode", "schottky", "region", region=pad_reg, work_function=wf),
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


def test_tisi2_contacts_genius():
    """TiSi2 grown from titanium: no current at 0 V, resistive film = ideal electrode, and the currents of its
    barriers.  Until 2026-12-30 Genius had 0.97 eV for its affinity, and the resistive film did not converge."""
    def run(case):
        ion, conc, v, resistive = case
        with tempfile.TemporaryDirectory() as td:
            models = contact_export.DeviceModels(mobility="IALM", damping=True, silicide_resistive=resistive)
            out, txt = _diode(Path(td), ion, conc, models, "SOLVE Type=DCSWEEP VScan=anode VStart=0 VStep=0.1 VStop=0 out.prefix=zero\n"
                              + _sweep(v, "iv"), TITANIUM, 4.77)
            assert not resistive or ("MetalSchottkyInterface" in txt and "4.77" in txt), "resistive TiSi2: interface or work function missing"
            return parse_iv_last(out / "iv.dat", "anode")[1], abs(parse_iv_last(out / "zero.dat", "anode")[1])

    cases = [(ion, conc, v, r) for ion, conc, v in (("phosphorus", "1e16", 0.2), ("boron", "1e16", -0.2), ("phosphorus", "1e20", -0.05),
                                                    ("boron", "1e20", -0.05)) for r in (False, True)]
    with ThreadPoolExecutor(3) as pool:
        got = dict(zip(cases, pool.map(run, cases)))
    for ion, conc, v, _ in cases[::2]:
        (ideal, zero), (film, zero_film) = got[(ion, conc, v, False)], got[(ion, conc, v, True)]
        assert max(zero, zero_film) < 1e-9 * abs(ideal), f"TiSi2 on {ion} {conc}: {zero:.1e}, {zero_film:.1e} A/um at 0 V"
        assert abs(film / ideal - 1) < 0.03, f"TiSi2 on {ion} {conc}: resistive {film:.3e}, ideal {ideal:.3e} A/um"
        print(f"  PASS TiSi2 on {ion} {conc}: {ideal:.2e} A/um at {v} V, resistive/ideal = {film / ideal:.4f}, no current at 0 V")
    # thermionic emission over 0.60 eV less 10-30 mV of image force: 110 T^2 exp(-phi/kT) (exp(V/kT) - 1), 1 um2
    kt = 0.025852
    theory = lambda phi: 110 * 300**2 * math.exp(-phi / kt) * math.expm1(0.2 / kt) * 1e-8  # noqa: E731
    cur = got[("phosphorus", "1e16", 0.2, False)][0]
    assert theory(0.60) < cur < theory(0.56), f"TiSi2/n-Si at 0.2 V: {cur:.2e} A/um, theory {theory(0.60):.1e} to {theory(0.56):.1e}"


def test_tisi2_transistor_genius():
    """TiSi2 on source, drain and poly gate of a transistor: solved as a resistive film it must give the current of the
    ideal electrode, with and without gate depletion.

    Until 2026-12-30 the export stopped at the poly gate, and with gate depletion the threshold was up to 50 mV off:
    the ohmic interface between a film and silicon had no band-gap narrowing.
    """
    from implant_study import label_region
    pad = "".join(f"etch aluminum start x={a} y=-1.0\netch continue x={b} y=-1.0\netch continue x={b} y=0.3\netch done x={a} y=0.3\n"
                  for a, b in ((-0.4, -0.12), (0.12, 0.4)))
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        run_suprem("""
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
initialize boron conc=2e17 orient=100
deposit oxide thick=0.01 divisions=2
deposit poly thick=0.2 divisions=5 phosphorus conc=2e20
etch poly right p1.x=0.2
etch poly left p1.x=-0.2
etch oxide right p1.x=0.2
etch oxide left p1.x=-0.2
implant arsenic dose=2e13 energy=20 pearson
deposit oxide thick=0.08 divisions=4
etch oxide dry thick=0.085
implant arsenic dose=3e15 energy=40 pearson
diffuse time=0.5 temp=950 nitrogen
""" + TITANIUM + "deposit aluminum thick=0.08 divisions=2\n" + pad + "structure outfile=m.str\nquit\n", root)
        nodes, tris, regions, codes, rows = parse_suprem(root / "m.str", auto_name_electrodes=False)
        x_of = lambda idx: sum(nodes[n].x for t in tris if t.region == idx for n in t.nodes)  # noqa: E731
        pads = sorted((r.idx for r in regions.values() if r.mat_id == 6), key=x_of)
        assert len(pads) == 3 and sum(r.mat_id == 10 for r in regions.values()) == 3, "expected TiSi2 and a pad on source, gate and drain"
        film = contact_export.active_conductors(contact_export.DeviceModels(silicide_resistive=True))
        gate = label_region(nodes, tris, regions, {"name": "gate", "label": "G", "material": None}, {"G": {"x_um": (-0.05, 0.05)}}, film)
        _, numbers, owners = contact_export.build_edges(tris)

        def run(case):
            resistive, depletion = case
            top = {"kind": "ohmic"} if depletion else {"kind": "gate", "work_function": 4.17}
            contacts = [ContactSpec("source", "ohmic", "region", region=pads[0]), ContactSpec("drain", "ohmic", "region", region=pads[2]),
                        ContactSpec("gate", target="region", region=pads[1] if depletion else gate, **top),
                        ContactSpec("body", "ohmic", "boundary", edges=find_body_edges(nodes, regions, owners, numbers, 1e-6))]
            models = contact_export.DeviceModels(mobility="IALM", damping=True, fermi=True, silicide_resistive=resistive, poly_depletion=depletion)
            work = root / f"{resistive}{depletion}"
            work.mkdir()
            deck, _ = contact_export.export_device(work, root / "m.str", nodes, tris, regions, codes, rows, contacts, models)
            deck.write_text(classical_start(deck.read_text(encoding="utf-8")).replace("\nEND\n", """
SOLVE Type=DCSWEEP VScan=drain VStart=0 VStep=0.025 VStop=0.05 out.prefix=d
SOLVE Type=DCSWEEP VScan=gate VStart=0 VStep=0.25 VStop=0.5 out.prefix=low
SOLVE Type=DCSWEEP VScan=gate VStart=0.5 VStep=0.25 VStop=1.5 out.prefix=high
END
"""), encoding="utf-8")
            run_genius(deck)
            return [parse_iv_last(deck.parent / name, "drain")[1] for name in ("low.dat", "high.dat")]

        cases = [(r, d) for d in (False, True) for r in (False, True)]
        with ThreadPoolExecutor(3) as pool:
            cur = dict(zip(cases, pool.map(run, cases)))
    for depletion in (False, True):
        ideal, solved = cur[(False, depletion)], cur[(True, depletion)]
        ratio = [b / a for a, b in zip(ideal, solved)]
        what = "gate depletion" if depletion else "ideal gate"
        assert all(abs(r - 1) < 0.02 for r in ratio), f"TiSi2 transistor, {what}: resistive/ideal current {ratio} at 0.5 and 1.5 V"
        print(f"  PASS TiSi2 transistor, {what}: {ideal[1]:.2e} A/um at 1.5 V, resistive/ideal {ratio[0]:.3f} at 0.5 V, {ratio[1]:.3f} at 1.5 V")


def test_contact_current_and_mesh_genius():
    """The current of a contact on 1e19 cm-3 must not depend on the mesh.

    Two errors of the surface field, both fixed 2026-12-30: the end nodes of a contact counted the side wall of the
    silicide as contact area (1 nm rows: 8 times too resistive), and on rows thicker than the depletion layer the
    barrier lowering went in twice (16 nm rows: 30 times too conductive).
    """
    def run(case):
        row, kind = case
        with tempfile.TemporaryDirectory() as td:
            work = Path(td)
            run_suprem(f"""
line x loc=0.0 spac={2 * row} tag=left
line x loc={8 * row} spac={2 * row} tag=right
line y loc=0.0 spac={row} tag=top
line y loc={max(0.02, 2 * row)} spac={row}
line y loc=0.6 spac=0.03 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize phosphorus conc=1e19 orient=100
deposit tisi2 thick=0.025 divisions=2
structure outfile=d.str
quit
""", work)
            nodes, tris, regions, codes, rows = parse_suprem(work / "d.str", auto_name_electrodes=False)
            silicide = next(r.idx for r in regions.values() if r.mat_id == 10)
            _, numbers, owners = contact_export.build_edges(tris)
            top = {"work_function": 4.77} if kind == "schottky" else {}
            contacts = [ContactSpec("anode", kind, "region", region=silicide, **top),
                        ContactSpec("cathode", "ohmic", "boundary", edges=find_body_edges(nodes, regions, owners, numbers, 1e-6))]
            models = contact_export.DeviceModels(mobility="IALM", damping=True, fermi=True)
            deck, _ = contact_export.export_device(work, work / "d.str", nodes, tris, regions, codes, rows, contacts, models)
            deck.write_text(classical_start(deck.read_text(encoding="utf-8")).replace("\nEND\n", "\n" + _sweep(-0.01, "iv", 2) + "\nEND\n"),
                            encoding="utf-8")
            run_genius(deck)
            v, i = parse_iv_last(deck.parent / "iv.dat", "anode")
            return abs(v / i) * 8 * row * 1e-8

    sizes = (0.0005, 0.001, 0.004, 0.016)
    cases = [(row, kind) for row in sizes for kind in ("schottky", "ohmic")]
    with ThreadPoolExecutor(3) as pool:
        res = dict(zip(cases, pool.map(run, cases)))
    rho = [res[(row, "schottky")] - res[(row, "ohmic")] for row in sizes]
    text = ", ".join(f"{r:.1e} on {row * 1e3:g} nm" for r, row in zip(rho, sizes))
    assert max(rho[:3]) < 1.4 * min(rho[:3]), f"contact resistivity on fine rows: {text}"
    assert rho[1] / 5 < rho[3] < rho[1] * 5, f"contact resistivity on rows thicker than the depletion layer: {text}"
    assert 6e-5 < rho[1] < 4e-4, f"contact resistivity {rho[1]:.1e} Ohm cm2 (1.3e-4 from the 1D tunnelling integral)"
    print(f"  PASS contact resistivity of TiSi2 on n 1e19 (Ohm cm2): {text} rows")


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


def test_resistive_tisi2_exposed_and_buried_gate_genius():
    """Resistive TiSi2 flows without Al pads (CMOS161/CMOS180 style) and with a buried gate under ILD (RIT 100 nm style)."""
    from implant_study import label_region
    base = """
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
initialize boron conc=2e17 orient=100
deposit oxide thick=0.01 divisions=2
deposit poly thick=0.2 divisions=5 phosphorus conc=2e20
etch poly right p1.x=0.2
etch poly left p1.x=-0.2
etch oxide right p1.x=0.2
etch oxide left p1.x=-0.2
implant arsenic dose=2e13 energy=20 pearson
deposit oxide thick=0.08 divisions=4
etch oxide dry thick=0.085
implant arsenic dose=3e15 energy=40 pearson
diffuse time=0.5 temp=950 nitrogen
""" + TITANIUM
    labels = {"S": {"x_um": (-0.55, -0.45)}, "G": {"x_um": (-0.05, 0.05)}, "D": {"x_um": (0.45, 0.55)}}
    sweep = """
SOLVE Type=DCSWEEP VScan=drain VStart=0 VStep=0.025 VStop=0.05 out.prefix=d
SOLVE Type=DCSWEEP VScan=gate VStart=0 VStep=0.5 VStop=1.5 out.prefix=iv
END
"""
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        # 1. Directly exposed TiSi2 on S, G, D (no Al), with gate depletion
        run_suprem(base + "structure outfile=exposed.str\n"
                   # 2. Buried poly+TiSi2 gate under ILD oxide, with contact cuts and Al pads on S/D only
                   "deposit oxide thick=0.15 divisions=3\n"
                   "etch oxide start x=-0.58 y=-0.6\netch continue x=-0.38 y=-0.6\netch continue x=-0.38 y=0.05\netch done x=-0.58 y=0.05\n"
                   "etch oxide start x=0.38 y=-0.6\netch continue x=0.58 y=-0.6\netch continue x=0.58 y=0.05\netch done x=0.38 y=0.05\n"
                   "deposit aluminum thick=0.08 divisions=2\n"
                   "etch aluminum start x=-0.35 y=-0.6\netch continue x=0.35 y=-0.6\netch continue x=0.35 y=0.05\netch done x=-0.35 y=0.05\n"
                   "structure outfile=buried.str\nquit\n", root)

        for name, depletion in (("exposed", True), ("buried", False)):
            nodes, tris, regions, codes, rows = parse_suprem(root / f"{name}.str", auto_name_electrodes=False)
            _, numbers, owners = contact_export.build_edges(tris)
            body = find_body_edges(nodes, regions, owners, numbers, 1e-6)
            ids = {}
            for resistive in (False, True):
                models = contact_export.DeviceModels(mobility="IALM", damping=True, fermi=True,
                                                     silicide_resistive=resistive, poly_depletion=depletion)
                conds = contact_export.active_conductors(models)
                s_reg = label_region(nodes, tris, regions, {"name": "source", "label": "S", "material": None}, labels, conds)
                g_reg = label_region(nodes, tris, regions, {"name": "gate", "label": "G", "material": None}, labels, conds)
                d_reg = label_region(nodes, tris, regions, {"name": "drain", "label": "D", "material": None}, labels, conds)
                contacts = [
                    ContactSpec("source", "ohmic", "region", region=s_reg),
                    ContactSpec("drain", "ohmic", "region", region=d_reg),
                    ContactSpec("gate", "gate", "region", region=g_reg, work_function=4.17),
                    ContactSpec("body", "ohmic", "boundary", edges=body),
                ]
                work = root / f"{name}_{resistive}"
                work.mkdir()
                deck, _ = contact_export.export_device(work, root / f"{name}.str", nodes, tris, regions, codes, rows, contacts, models)
                txt = deck.read_text(encoding="utf-8")
                if resistive:
                    assert "ResistiveMetal=true" in txt
                if resistive and name == "buried":
                    assert "CONTACT  Type=GateContact  ID=gate" in txt
                deck.write_text(classical_start(txt).replace("\nEND\n", sweep), encoding="utf-8")
                run_genius(deck)
                ids[resistive] = parse_iv_last(deck.parent / "iv.dat", "drain")[1]
            ratio = ids[True] / ids[False]
            assert 0.98 <= ratio <= 1.02, f"{name} resistive/ideal Id ratio {ratio:.4f}"
            print(f"  PASS resistive TiSi2 ({name}): Id(1.5V)={ids[False]:.2e} A/um, resistive/ideal={ratio:.4f}")


PARTS = {
    "specs": (test_parsers_and_specs, test_fusi_gate_device_mesh, test_schottky_diode_genius, test_schottky_capacitance_genius),
    "bars": (test_resistive_silicide_bars_genius, test_tisi2_contacts_genius, test_tisi2_transistor_genius, test_resistive_tisi2_exposed_and_buried_gate_genius),
    "contacts": (test_schottky_barrier_physics_genius, test_schottky_source_drain_doping_genius, test_contact_current_and_mesh_genius),
}

if __name__ == "__main__":
    # optional: names of parts to run (they do not depend on each other)
    print("Running Genius & Wafer Fab silicide verification tests...")
    for part in sys.argv[1:] or PARTS:
        for test in PARTS[part]:
            test()
    print("ALL GENIUS SILICIDE TESTS PASSED.")
