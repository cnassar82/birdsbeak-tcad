#!/usr/bin/env python3
"""Physics and geometry verification for TiSi2, CoSi2, NiSi and NiSi2 in SUPREM-IV."""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SUPREM4 = ROOT / "suprem4/bin/suprem4"
sys.path.insert(0, str(ROOT / "suprem_viewer"))
from make_genius_contacts import parse_suprem  # noqa: E402


def run_deck(deck: str, work: Path, env_extra: dict | None = None) -> str:
    in_path = work / "deck.in"
    in_path.write_text(deck, encoding="utf-8")
    env = None
    if env_extra:
        import os
        env = dict(os.environ)
        env.update(env_extra)
    proc = subprocess.run(
        [str(SUPREM4), str(in_path)],
        cwd=work,
        capture_output=True,
        text=True,
        timeout=120,
        env=env,
    )
    if proc.returncode != 0:
        raise AssertionError(f"SUPREM-IV failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    return proc.stdout + "\n" + proc.stderr


def material_area(str_path: Path, mat_id: int) -> float:
    nodes, tris, regions, _, _ = parse_suprem(str_path, auto_name_electrodes=False)
    area = 0.0
    for tri in tris:
        if regions[tri.region].mat_id != mat_id:
            continue
        a, b, c = (nodes[i] for i in tri.nodes)
        area += 0.5 * abs((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y))
    return area


def material_y_bounds(str_path: Path, mat_id: int) -> tuple[float, float]:
    nodes, tris, regions, _, _ = parse_suprem(str_path, auto_name_electrodes=False)
    ys = [nodes[n].y for t in tris if regions[t.region].mat_id == mat_id for n in t.nodes]
    assert ys, f"material {mat_id} not found in {str_path}"
    return min(ys), max(ys)


def dopant_dose(str_path: Path, imp_code: int, mat_ids: set[int]) -> float:
    nodes, tris, regions, codes, rows = parse_suprem(str_path, auto_name_electrodes=False)
    assert imp_code in codes, f"impurity {imp_code} missing from {str_path}"
    col = codes.index(imp_code)
    val_map = {(r.node_index_zero_based + 1, r.material_id): r.values[col] for r in rows}
    total = 0.0
    for tri in tris:
        mid = regions[tri.region].mat_id
        if mid not in mat_ids:
            continue
        a, b, c = (nodes[i] for i in tri.nodes)
        area = 0.5 * abs((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y))
        avg = sum(val_map.get((i, mid), 0.0) for i in tri.nodes) / 3.0
        total += area * avg * 1e-8  # um^2 -> cm^2, times cm^-3 -> cm^-1 (integrated over x in um -> *1e4)
    return total


def test_cosi2_kinetics_and_contraction():
    """Co (15 nm) at 700 C 30 s: complete conversion through CoSi -> ~52.8 nm CoSi2, ~54.6 nm Si consumed, net contraction."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        width = 1.0  # um
        deck = """
line x loc=0.0 spac=0.1 tag=left
line x loc=1.0 spac=0.1 tag=right
line y loc=0.0 spac=0.005 tag=top
line y loc=0.15 spac=0.01
line y loc=0.5 spac=0.05 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize boron conc=1e15 orient=100
structure outfile=start.str
deposit cobalt thick=0.015 divisions=3
diffuse time=0.5 temp=700 nitrogen
etch cobalt all
structure outfile=after_cosi2.str
quit
"""
        log = run_deck(deck, work)
        si_before = material_area(work / "start.str", 3)
        si_after = material_area(work / "after_cosi2.str", 3)
        cosi2_area = material_area(work / "after_cosi2.str", 13)
        co_left = material_area(work / "after_cosi2.str", 12)
        si_consumed_nm = (si_before - si_after) / width * 1e3
        cosi2_thick_nm = cosi2_area / width * 1e3
        y_top, y_bot = material_y_bounds(work / "after_cosi2.str", 13)

        assert co_left == 0.0, f"unreacted Co should be stripped, got {co_left}"
        # 15 nm Co -> 3.64 * 15 = 54.6 nm Si consumed, 3.52 * 15 = 52.8 nm CoSi2
        assert abs(si_consumed_nm - 54.6) < 2.0, f"CoSi2 Si consumed {si_consumed_nm:.2f} nm (expected ~54.6 nm)\n{log}"
        assert abs(cosi2_thick_nm - 52.8) < 2.0, f"CoSi2 thick {cosi2_thick_nm:.2f} nm (expected ~52.8 nm)\n{log}"
        # Volume contraction: top of CoSi2 sits below y=0 (positive y is down)
        assert y_top > 0.0005, f"expected CoSi2 top contraction (>0.5 nm below y=0), got y_top={y_top*1e3:.2f} nm"
        print(f"  PASS CoSi2 exhaustion & contraction: thick={cosi2_thick_nm:.1f} nm, Si_used={si_consumed_nm:.1f} nm, y_top={y_top*1e3:.2f} nm")


def test_cosi_oxide_mask_and_partial_growth():
    """Co (25 nm) at 480 C 30 s: partial CoSi growth on the open silicon, none over the oxide mask, no CoSi2 yet."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        deck = """
line x loc=0.0 spac=0.05 tag=left
line x loc=0.5 spac=0.02
line x loc=1.0 spac=0.05 tag=right
line y loc=0.0 spac=0.005 tag=top
line y loc=0.15 spac=0.02
line y loc=0.4 spac=0.05 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize boron conc=1e15 orient=100
structure outfile=start.str
deposit oxide thick=0.05 divisions=2
etch oxide right p1.x=0.5
deposit cobalt thick=0.025 divisions=3
diffuse time=0.5 temp=480 nitrogen
etch cobalt all
structure outfile=masked.str
quit
"""
        run_deck(deck, work)
        # x = sqrt(2 nm^2 + K 30 s), K(480 C) = 1.0 exp(-1.9 eV / kT) = 1.94e-13 cm2/s: 24.2 nm
        thick_nm = material_area(work / "masked.str", 17) / 0.5 * 1e3
        assert 21.0 < thick_nm < 28.0, f"expected partial CoSi growth of about 24 nm, got {thick_nm:.1f} nm"
        assert material_area(work / "masked.str", 13) == 0.0, "CoSi2 must not nucleate at 480 C in 30 s"
        # the reaction front is isotropic: under the mask edge no farther than it is deep
        nodes, tris, regions, _, _ = parse_suprem(work / "masked.str", auto_name_electrodes=False)
        min_x = min(nodes[n].x for t in tris if regions[t.region].mat_id == 17 for n in t.nodes)
        assert min_x > 0.5 - 1.3e-3 * thick_nm, f"CoSi should not grow under the oxide mask, found min_x={min_x:.3f}"
        print(f"  PASS CoSi partial kinetics & oxide masking: thick={thick_nm:.1f} nm, min_x={min_x:.3f} um")


COLUMN = """
line x loc=0.0 spac=0.1 tag=left
line x loc=0.2 spac=0.1 tag=right
line y loc=0.0 spac=0.002 tag=top
line y loc=0.2 spac=0.01
line y loc=1.0 spac=0.05 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
"""


def column(work: Path, steps: str, init: str = "boron conc=1e15") -> None:
    run_deck(COLUMN + f"initialize {init} orient=100\n" + steps + "quit\n", work)


def layer(path: Path, mat: int) -> float:
    return material_area(path, mat) / 0.2 * 1e3  # nm


def anneal(temp: float, seconds: float, steps: int = 1) -> str:
    return f"diffuse time={seconds / 60 / steps:.8g} temp={temp} nitrogen\n" * steps


def test_two_step_cobalt_and_split_anneals():
    """Two-step salicide process gives the full CoSi2; an anneal gives the same in one or in many steps."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        column(work, "deposit cobalt thick=0.015 divisions=3\n" + anneal(550, 30) + "etch cobalt all\nstructure outfile=a.str\n"
               + anneal(700, 30) + "structure outfile=b.str\n")
        cosi, cosi2 = layer(work / "a.str", 17), layer(work / "b.str", 13)
        assert abs(cosi - 30.3) < 1.5 and layer(work / "a.str", 13) == 0, f"first anneal: {cosi:.1f} nm CoSi (expected 30.3)"
        assert abs(cosi2 - 52.8) < 2.0 and layer(work / "b.str", 17) == 0, f"second anneal: {cosi2:.1f} nm CoSi2 (expected 52.8)"
        out = {}
        for name, metal, nm, temp, sec, mats in (("co", "cobalt", 30, 600, 60, (17, 13)), ("ni", "nickel", 60, 350, 300, (15,))):
            for n in (1, 20):
                f = f"{name}{n}.str"
                column(work, "structure outfile=s0.str\n" + f"deposit {metal} thick={nm * 1e-3} divisions=3\n" + anneal(temp, sec, n)
                       + f"etch {metal} all\nstructure outfile={f}\n")
                out[name, n] = [layer(work / f, m) for m in mats] + [layer(work / "s0.str", 3) - layer(work / f, 3)]
            for a, b in zip(out[name, 1], out[name, 20]):
                assert abs(a - b) < 2.0, f"{metal}: one step {out[name, 1]}, 20 steps {out[name, 20]} nm"
        print(f"  PASS two-step cobalt ({cosi:.1f} nm CoSi -> {cosi2:.1f} nm CoSi2) and split anneals "
              f"(Co {out['co', 1][1]:.1f}/{out['co', 20][1]:.1f}, Ni {out['ni', 1][0]:.1f}/{out['ni', 20][0]:.1f} nm in 1/20 steps)")


def test_kinetics_against_published_ramps():
    """2 C/min ramps: CoSi2 of Comrie 2013 (its nucleation was fitted to the onset), NiSi of Demeulemeester 2013 (fitted)."""
    for metal, mat, nm, t0, t1, step, full, meas, tol in (("cobalt", 13, 17.6, 460, 620, 8, 62.0, 548, 10),
                                                          ("nickel", 15, 85, 300, 420, 8, 193.3, 366, 6)):
        with tempfile.TemporaryDirectory() as td:
            work = Path(td)
            temps = list(range(t0, t1, step))
            column(work, f"deposit {metal} thick={nm * 1e-3} divisions=3\n" + "".join(
                f"diffuse time={step / 2} temp={t} t.final={t + step} nitrogen\nstructure outfile=r{t + step}.str\n" for t in temps))
            x = [(t + step, layer(work / f"r{t + step}.str", mat)) for t in temps]
            t50 = next(ta + (tb - ta) * (full / 2 - xa) / (xb - xa) for (ta, xa), (tb, xb) in zip(x, x[1:]) if xa < full / 2 <= xb)
            assert abs(t50 - meas) < tol, f"{metal}: half of the film at {t50:.0f} C (measured {meas} C)"
            print(f"  PASS {metal} ramp 2 C/min: half of the silicide at {t50:.0f} C (measured {meas} C)")


def test_thin_nickel():
    """3 nm Ni reacts to NiSi2 at 500 C (Tamura 2013), 6 nm to NiSi (critical thickness 4.8 nm, OSTI 1499543)."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        got = {}
        for nm in (3, 6):
            column(work, f"deposit nickel thick={nm * 1e-3} divisions=3\n" + anneal(500, 60) + "etch nickel all\nstructure outfile=s.str\n")
            got[nm] = (layer(work / "s.str", 15), layer(work / "s.str", 16))
        assert got[3][0] == 0 and abs(got[3][1] - 10.9) < 1.0, f"3 nm Ni: {got[3]} (NiSi, NiSi2; expected 0, 10.9 nm)"
        assert got[6][1] == 0 and abs(got[6][0] - 13.3) < 1.0, f"6 nm Ni: {got[6]} (NiSi, NiSi2; expected 13.3, 0 nm)"
        print(f"  PASS thin nickel: 3 nm -> {got[3][1]:.1f} nm NiSi2, 6 nm -> {got[6][0]:.1f} nm NiSi")


def test_dopants_at_the_silicide():
    """Arsenic is pushed ahead of the growing silicide; its dose is conserved in every step."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        column(work, "implant arsenic dose=1e15 energy=20 pearson\nstructure outfile=a.str\n"
               "deposit nickel thick=0.008 divisions=3\n" + anneal(450, 30) + "structure outfile=b.str\n" + anneal(750, 30) + "structure outfile=c.str\n")
        d0 = dopant_dose(work / "a.str", 2, {3})
        for f in ("b.str", "c.str"):
            d = dopant_dose(work / f, 2, {3, 15, 16})
            assert abs(d / d0 - 1) < 0.01, f"arsenic dose after {f}: {d / d0:.4f} of the implanted dose"
        kept = dopant_dose(work / "b.str", 2, {15}) / d0
        assert kept < 0.15, f"NiSi kept {kept:.2f} of the arsenic: the push-out is missing"
        print(f"  PASS arsenic at NiSi: dose conserved within 1 %, {100 * kept:.0f} % of it in the silicide")


def test_low_temperature_diffusion_in_cosi2():
    """Boron implanted into CoSi2 reaches the silicon at 600 C too (measured 0.85-1.5e14 of 1e15/cm2 after 30 s,
    ERL-96-36; the model gives about 4e13), and such an anneal does not lower the active arsenic in the silicon."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        cobalt = "deposit cobalt thick=0.012 divisions=3\n" + anneal(700, 60) + "etch cobalt all\n"
        column(work, cobalt + "implant boron dose=1e15 energy=7.5 montecarlo n.ions=5000 mc.seed=1\nstructure outfile=a.str\n"
               + anneal(600, 30) + "structure outfile=b.str\n", init="phosphorus conc=1e15")
        before, after = (dopant_dose(work / f, 5, {3}) for f in ("a.str", "b.str"))
        total = [dopant_dose(work / f, 5, {3, 13}) for f in ("a.str", "b.str")]
        assert after > 5 * before and abs(total[1] / total[0] - 1) < 0.02, f"boron in the silicon {before:.2e} -> {after:.2e}, total {total}"
        column(work, "implant arsenic dose=3e15 energy=30 pearson\n" + anneal(1050, 3) + cobalt + "structure outfile=a.str\n"
               + anneal(600, 30) + "structure outfile=b.str\n")
        active = [dopant_dose(work / f, 20, {3}) for f in ("a.str", "b.str")]
        assert abs(active[1] / active[0] - 1) < 0.01, f"active arsenic in the silicon {active[0]:.2e} -> {active[1]:.2e}"
        width = 0.2e-4
        print(f"  PASS 600 C 30 s with CoSi2: boron in the silicon {before / width:.1e} -> {after / width:.1e} /cm2, active arsenic kept")


def test_nisi_to_nisi2_two_phase_and_keywords():
    """Ni (10 nm) -> NiSi at 450 C (~22.2 nm, 18.3 nm Si) -> NiSi2 at 750 C (~36.3 nm, 36.6 nm total Si)."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        deck = """
line x loc=0.0 spac=0.1 tag=left
line x loc=1.0 spac=0.1 tag=right
line y loc=0.0 spac=0.005 tag=top
line y loc=0.15 spac=0.01
line y loc=0.5 spac=0.05 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize boron conc=1e15 orient=100
# Exercise exact keyword disambiguation: nisi vs nisi2 and /nisi vs /nisi2
boron nisi Dix.0=1.0e-6 Dix.E=1.8
boron nisi2 Dix.0=5.0e-6 Dix.E=2.0
boron silicon /nisi Seg.0=1.5 Seg.E=0.0
boron silicon /nisi2 Seg.0=1.5 Seg.E=0.0
structure outfile=start.str
deposit nickel thick=0.010 divisions=3
diffuse time=0.5 temp=450 nitrogen
etch nickel all
structure outfile=after_nisi.str
diffuse time=0.5 temp=750 nitrogen
structure outfile=after_nisi2.str
quit
"""
        log = run_deck(deck, work)
        si0 = material_area(work / "start.str", 3)
        si1 = material_area(work / "after_nisi.str", 3)
        nisi_1 = material_area(work / "after_nisi.str", 15)
        nisi2_1 = material_area(work / "after_nisi.str", 16)
        assert nisi2_1 == 0.0, f"NiSi2 should not form at 450 C on c-Si, got area={nisi2_1}"
        si_used_1 = (si0 - si1) * 1e3
        nisi_thick_1 = nisi_1 * 1e3
        assert abs(si_used_1 - 18.3) < 2.0, f"NiSi Si consumed {si_used_1:.1f} nm (expected ~18.3 nm)\n{log}"
        assert abs(nisi_thick_1 - 22.2) < 2.0, f"NiSi thick {nisi_thick_1:.1f} nm (expected ~22.2 nm)\n{log}"

        si2 = material_area(work / "after_nisi2.str", 3)
        nisi_2 = material_area(work / "after_nisi2.str", 15)
        nisi2_2 = material_area(work / "after_nisi2.str", 16)
        si_used_2 = (si0 - si2) * 1e3
        nisi2_thick_2 = nisi2_2 * 1e3
        assert nisi_2 == 0.0, f"NiSi should fully convert to NiSi2 at 750 C 30 s, left={nisi_2}"
        assert abs(si_used_2 - 36.6) < 2.5, f"NiSi2 total Si consumed {si_used_2:.1f} nm (expected ~36.6 nm)\n{log}"
        assert abs(nisi2_thick_2 - 36.3) < 2.5, f"NiSi2 thick {nisi2_thick_2:.1f} nm (expected ~36.3 nm)\n{log}"
        print(f"  PASS Ni -> NiSi ({nisi_thick_1:.1f} nm, Si={si_used_1:.1f} nm) -> NiSi2 ({nisi2_thick_2:.1f} nm, Si={si_used_2:.1f} nm)")


def test_nisi2_amorphous_low_temp():
    """Amorphized Si lowers NiSi -> NiSi2 nucleation threshold to 350 C (Lien, Nicolet & Lau 1984)."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        deck = """
line x loc=0.0 spac=0.1 tag=left
line x loc=1.0 spac=0.1 tag=right
line y loc=0.0 spac=0.005 tag=top
line y loc=0.15 spac=0.01
line y loc=0.5 spac=0.05 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize boron conc=1e15 orient=100
# High-dose As implant amorphizes surface Si (DAM > 1.15e22)
implant arsenic dose=3e15 energy=40 pearson
deposit nickel thick=0.010 divisions=3
# At 425 C 20 min: Ni -> NiSi, and because Si is amorphous, NiSi -> NiSi2 runs too
diffuse time=20 temp=425 nitrogen
etch nickel all
structure outfile=amorphous_nisi2.str
quit
"""
        run_deck(deck, work)
        nisi2_area = material_area(work / "amorphous_nisi2.str", 16)
        assert 0.005 < nisi2_area < 0.015, f"expected ~9 nm low-T NiSi2 on amorphous Si at 425 C 20 min, got {nisi2_area*1e3:.2f} nm"
        print(f"  PASS NiSi2 amorphous-Si low-T transformation (425 C): NiSi2 thick={nisi2_area*1e3:.1f} nm")


def test_dopant_conservation_and_mc_implant():
    """Dopant conservation across CoSi2 formation + MC BCA implant through CoSi2 and NiSi2."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        deck = """
line x loc=0.0 spac=0.1 tag=left
line x loc=1.0 spac=0.1 tag=right
line y loc=0.0 spac=0.005 tag=top
line y loc=0.15 spac=0.01
line y loc=0.5 spac=0.05 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize boron conc=1e15 orient=100
implant arsenic dose=2e15 energy=40 pearson
structure outfile=before.str
deposit cobalt thick=0.010 divisions=3
diffuse time=0.5 temp=700 nitrogen
etch cobalt all
structure outfile=after.str
# SADS-style Monte Carlo BCA implant through CoSi2
implant boron dose=1e15 energy=25 montecarlo n.ions=4000 mc.seed=7
structure outfile=after_mc.str
quit
"""
        run_deck(deck, work)
        d0 = dopant_dose(work / "before.str", 2, {3})
        d1 = dopant_dose(work / "after.str", 2, {3, 13})
        rel = abs(d1 - d0) / d0
        assert rel < 0.05, f"As dose not conserved across CoSi2 formation: {d0:.4e} -> {d1:.4e} ({rel*100:.2f}%)"
        b_total = dopant_dose(work / "after_mc.str", 5, {3, 13})
        assert b_total > 1e10, f"MC BCA boron implant through CoSi2 yielded empty profile: {b_total}"
        print(f"  PASS CoSi2 dopant conservation (rel err {rel*100:.2f}%) & MC BCA implant through CoSi2")


def test_pushout_isolation_and_masked_restart():
    """Push-out must not leak across oxide into an isolated poly gate, and .str restart must keep the masked metal budget."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        # 1. Oxide-encapsulated doped polysilicon gate next to silicided S/D silicon
        iso_deck = """
line x loc=0.0 spac=0.05 tag=left
line x loc=0.3 spac=0.025 tag=g1
line x loc=0.7 spac=0.025 tag=g2
line x loc=1.0 spac=0.05 tag=right
line y loc=0.0 spac=0.005 tag=top
line y loc=0.3 spac=0.05 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize arsenic conc=1e20 orient=100
deposit oxide thick=0.010 divisions=2
deposit poly thick=0.080 divisions=3 arsenic conc=1e20
etch poly start x=0.0 y=-0.2
etch continue x=0.3 y=-0.2
etch continue x=0.3 y=-0.005
etch done x=0.0 y=-0.005
etch poly start x=0.7 y=-0.2
etch continue x=1.0 y=-0.2
etch continue x=1.0 y=-0.005
etch done x=0.7 y=-0.005
deposit oxide thick=0.030 divisions=2
etch oxide start x=0.0 y=-0.2
etch continue x=0.25 y=-0.2
etch continue x=0.25 y=0.005
etch done x=0.0 y=0.005
etch oxide start x=0.75 y=-0.2
etch continue x=1.0 y=-0.2
etch continue x=1.0 y=0.005
etch done x=0.75 y=0.005
structure outfile=pre.str
deposit nickel thick=0.010 divisions=2
diffuse time=0.5 temp=450 nitrogen
etch nickel all
structure outfile=post.str
quit
"""
        run_deck(iso_deck, work)
        poly_before = dopant_dose(work / "pre.str", 2, {4})
        poly_after = dopant_dose(work / "post.str", 2, {4})
        assert poly_before > 0 and abs(poly_after / poly_before - 1) < 1e-4, (
            f"isolated poly gate As dose changed across oxide: {poly_before:.4e} -> {poly_after:.4e}"
        )

        # 2. Masked 2D .str restart (75% oxide / 25% open Si window)
        mask_init = """
line x loc=0.0 spac=0.05 tag=left
line x loc=0.25 spac=0.025 tag=win
line x loc=1.0 spac=0.05 tag=right
line y loc=0.0 spac=0.005 tag=top
line y loc=0.3 spac=0.05 tag=bot
region silicon xlo=left xhi=right ylo=top yhi=bot
bound exposed xlo=left xhi=right ylo=top yhi=top
bound backside xlo=left xhi=right ylo=bot yhi=bot
initialize boron conc=1e15 orient=100
deposit oxide thick=0.05 divisions=2
etch oxide start x=0.0 y=-0.1
etch continue x=0.25 y=-0.1
etch continue x=0.25 y=0.01
etch done x=0.0 y=0.01
deposit cobalt thick=0.015 divisions=2
"""
        run_deck(mask_init + "diffuse time=0.5 temp=550 nitrogen\netch cobalt all\ndiffuse time=0.5 temp=700 nitrogen\nstructure outfile=cont.str\nquit\n", work)
        run_deck(mask_init + "structure outfile=mid.str\nquit\n", work)
        run_deck("initialize infile=mid.str\ndiffuse time=0.5 temp=550 nitrogen\netch cobalt all\ndiffuse time=0.5 temp=700 nitrogen\nstructure outfile=split.str\nquit\n", work)
        a_cont = material_area(work / "cont.str", 13)
        a_split = material_area(work / "split.str", 13)
        assert a_cont > 0 and abs(a_split / a_cont - 1) < 0.12, (
            f"masked 2D .str restart CoSi2 area mismatch: cont={a_cont:.6f}, split={a_split:.6f}"
        )
        print(f"  PASS push-out poly isolation ({100*(poly_after/poly_before-1):+.4f} %) and masked .str restart (ratio={a_split/a_cont:.3f})")


def test_tisi2_growth():
    """TiSi2: the step of the CMOS161 and CMOS180 decks, Hung 1983 (its diffusivity is the model's), full reaction,
    split anneals, a second anneal after the strip, and restarts before and in the middle of an anneal."""
    ti = "deposit titanium thick=0.030 divisions=3\n"
    cases = {
        "deck": ti + anneal(650, 15) + "etch titanium all\n",
        "split": ti + anneal(650, 15, 20),
        "second": ti + anneal(650, 15) + "etch titanium all\n" + anneal(800, 30),
        # 550 C 10 min and 500 C 30 min: x2 = 2.1e4 and 4.2e3 A2/min times t (Hung et al., J. Appl. Phys. 54, 5076, Fig. 4)
        "hung550": "deposit titanium thick=0.060 divisions=3\n" + anneal(550, 600),
        "hung500": "deposit titanium thick=0.060 divisions=3\n" + anneal(500, 1800),
        # 20 nm Ti gives 48.8 nm (Ravindra et al., phys. stat. sol. (a) 140, 283 (1993))
        "full": "deposit titanium thick=0.020 divisions=3\n" + anneal(650, 600),
        "half": ti + anneal(650, 15),
        "whole": ti + anneal(650, 60),
        "deposited": ti,
        "used up": ti + anneal(650, 300),
    }
    with tempfile.TemporaryDirectory() as td:
        def run(item):
            name, steps = item
            work = Path(td) / name.replace(" ", "")
            work.mkdir()
            column(work, steps + "structure outfile=s.str\n")
            return name, layer(work / "s.str", 10)

        def restart(item):
            name, steps = item
            work = Path(td) / name
            run_deck("initialize infile=s.str\n" + steps + "structure outfile=r.str\nquit\n", work)
            return name, layer(work / "r.str", 10)

        with ThreadPoolExecutor(3) as pool:
            x = dict(pool.map(run, cases.items()))
            again = dict(pool.map(restart, {"half": anneal(650, 45), "deposited": anneal(650, 300)}.items()))
    assert abs(x["deck"] - 25.5) < 0.6, f"650 C 15 s: {x['deck']:.2f} nm (25.5 in the calibrated decks)"
    assert abs(x["split"] - x["deck"]) < 2.0, f"650 C 15 s in 20 steps: {x['split']:.1f} nm, in one: {x['deck']:.1f} nm"
    assert abs(x["second"] - x["deck"]) < 0.5, f"no titanium left, but {x['deck']:.1f} -> {x['second']:.1f} nm at 800 C"
    assert abs(x["hung550"] / 45.8 - 1) < 0.1 and abs(x["hung500"] / 35.5 - 1) < 0.1, f"Hung 1983: {x['hung550']:.1f}, {x['hung500']:.1f} nm (45.8, 35.5)"
    assert abs(x["full"] - 48.8) < 1.0, f"20 nm Ti: {x['full']:.1f} nm TiSi2 (48.8)"
    assert abs(again["half"] - x["whole"]) < 1.0, f"restart after 15 of 60 s: {again['half']:.1f} nm, without it {x['whole']:.1f} nm"
    assert abs(again["deposited"] - x["used up"]) < 1.0 and x["used up"] < 73.5, (
        f"restart after the deposit: {again['deposited']:.1f} nm, without it {x['used up']:.1f} nm (30 nm Ti can make 72.9)")
    print(f"  PASS TiSi2: {x['deck']:.1f} nm at 650 C 15 s ({x['split']:.1f} in 20 steps), {x['hung550']:.1f} nm at 550 C 10 min (measured 45.8), "
          f"{x['full']:.1f} nm from 20 nm Ti (48.8), restart {again['half']:.1f}/{x['whole']:.1f} nm")


def test_tisi2_dopants():
    """TiSi2 keeps the dose while it grows, and takes up boron from the silicon in a hot anneal: 1000 C 30 s must
    move more than 5 % of its own boron in.  The transport value was 1.7e6 times too low until 2026-12-30."""
    def run(dopant):
        code = {"boron": 5, "arsenic": 2}[dopant]
        with tempfile.TemporaryDirectory() as td:
            work = Path(td)
            column(work, "structure outfile=a.str\ndeposit titanium thick=0.030 divisions=3\n" + anneal(650, 15) + "etch titanium all\n"
                   "structure outfile=b.str\n" + anneal(1000, 30) + "structure outfile=c.str\n", init=f"{dopant} conc=1e20")
            dose = [dopant_dose(work / f, code, {3, 10}) for f in ("a.str", "b.str", "c.str")]
            return dose, [dopant_dose(work / f, code, {10}) for f in ("b.str", "c.str")]

    with ThreadPoolExecutor(2) as pool:
        got = dict(zip(("boron", "arsenic"), pool.map(run, ("boron", "arsenic"))))
    for dopant, (dose, sil) in got.items():
        assert abs(dose[1] / dose[0] - 1) < 0.005 and abs(dose[2] / dose[1] - 1) < 0.005, f"{dopant} dose {dose}"
    taken = {d: s[1] / s[0] - 1 for d, (_, s) in got.items()}
    assert taken["boron"] > 0.05 and taken["arsenic"] > 0.01, f"TiSi2 took up {taken} at 1000 C 30 s"
    print(f"  PASS TiSi2 dopants: dose kept, silicide gains {100 * taken['boron']:.0f} % boron and {100 * taken['arsenic']:.0f} % arsenic at 1000 C 30 s")


def test_cool_down_keeps_active_dopant():
    """A cool-down from 900 to 500 C with CoSi2 lost half of the active arsenic (2026-12-30): in one step it must give
    the same as with the part below 700 C as a step of its own."""
    cobalt = "deposit cobalt thick=0.010 divisions=2\n" + anneal(550, 30) + "etch cobalt all\n" + anneal(750, 30) + anneal(900, 30)
    ramps = {"one": "diffuse time=1 temp=900 t.final=500 nitrogen\n",
             "hot part only": "diffuse time=0.5 temp=900 t.final=700 nitrogen\n"}

    def run(ramp):
        with tempfile.TemporaryDirectory() as td:
            column(Path(td), cobalt + ramp + "structure outfile=s.str\n", init="arsenic conc=3e20")
            return dopant_dose(Path(td) / "s.str", 20, {3})

    with ThreadPoolExecutor(2) as pool:
        active = dict(zip(ramps, pool.map(run, ramps.values())))
    ratio = active["one"] / active["hot part only"]
    assert abs(ratio - 1) < 0.03, f"active arsenic after 900 -> 500 C: {ratio:.2f} of its value at 700 C"
    print(f"  PASS cool-down 900 -> 500 C with CoSi2 keeps the active arsenic of 700 C ({ratio:.3f})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=str(SUPREM4))
    args = ap.parse_args()
    SUPREM4 = Path(args.binary).resolve()
    print("Running SUPREM-IV silicide verification tests...")
    test_cosi2_kinetics_and_contraction()
    test_cosi_oxide_mask_and_partial_growth()
    test_two_step_cobalt_and_split_anneals()
    test_kinetics_against_published_ramps()
    test_thin_nickel()
    test_dopants_at_the_silicide()
    test_low_temperature_diffusion_in_cosi2()
    test_nisi_to_nisi2_two_phase_and_keywords()
    test_nisi2_amorphous_low_temp()
    test_dopant_conservation_and_mc_implant()
    test_pushout_isolation_and_masked_restart()
    test_tisi2_growth()
    test_tisi2_dopants()
    test_cool_down_keeps_active_dopant()
    print("ALL SUPREM-IV SILICIDE TESTS PASSED.")
