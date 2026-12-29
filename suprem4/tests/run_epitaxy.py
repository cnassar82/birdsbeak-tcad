#!/usr/bin/env python3
"""Verify the 1D and 2D SUPREM-IV `epitaxy` card.

Checks:
  1. 1D & 2D cold silicon epitaxy (thickness, divisions/dy, dose conservation, mesh audit).
  2. 1D & 2D high-temperature epitaxy over a heavily doped buried layer (interleaved growth +
     diffusion, updiffusion into the grown epi, in-situ doping, Athena/TSUPREM-4/process3d syntax).
  3. Linear temperature ramp (`temp`, `t.final`, `t.rate`) and `rate` + `time` thickness calculation.
  4. Rejection of invalid or contradictory parameter combinations.
"""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from inventory_audit import inventories
from mesh_audit import audit, read
from suprem_env import suprem_env

WAFER_1D = """option quiet
mode one.dim
line x loc=0 spac=0.01 tag=t
line x loc=1.0 spac=0.05 tag=b
region silicon xlo=t xhi=b
boundary exposed xlo=t xhi=t
boundary backside xlo=b xhi=b
initialize boron conc=1e15 orient=100
"""

WAFER_2D = """option quiet
line x loc=0 spac=0.1 tag=l
line x loc=0.4 spac=0.1 tag=r
line y loc=0 spac=0.01 tag=t
line y loc=0.8 spac=0.05 tag=b
region silicon xlo=l xhi=r ylo=t yhi=b
boundary exposed xlo=l xhi=r ylo=t yhi=t
boundary backside xlo=l xhi=r ylo=b yhi=b
initialize boron conc=1e15 orient=100
"""


def run_deck(binary, folder, deck):
    r = subprocess.run([str(binary)], input=deck, text=True, cwd=folder, env=suprem_env(binary),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
    (folder / "run.log").write_text(r.stdout)
    return r


def surface_depth(path, is_1d=False):
    pts, _, vals = read(path)
    axis = 0 if is_1d else 1
    return min(pts[pid][axis] for (pid, mat) in vals if mat == 3)


def max_conc_range(path, species, d_max, d_min=-1e9, is_1d=False):
    pts, _, vals = read(path)
    axis = 0 if is_1d else 1
    best = 0.0
    for (pid, mat), sp in vals.items():
        if mat != 3:
            continue
        d = pts[pid][axis]
        if d_min <= d <= d_max:
            best = max(best, sp.get(species, 0.0))
    return best


def test_1d_cold(binary, work):
    folder = work / "cold_1d"
    folder.mkdir()
    deck = (WAFER_1D
            + "structure outfile=before.str\n"
            + "epitaxy silicon thick=0.5 phosphorus=1e16 divisions=10\n"
            + "structure outfile=after.str\nquit\n")
    r = run_deck(binary, folder, deck)
    assert r.returncode == 0 and "ERROR" not in r.stdout, f"1D cold failed:\n{r.stdout}"
    y0, y1 = surface_depth(folder / "before.str", is_1d=True), surface_depth(folder / "after.str", is_1d=True)
    grown = y0 - y1
    assert abs(grown - 0.5) < 1e-4, f"1D cold grown={grown}, expected 0.5"
    p_top = max_conc_range(folder / "after.str", 3, -0.05, is_1d=True)
    assert abs(p_top / 1e16 - 1.0) < 1e-3, f"1D cold P={p_top:.3e}, expected 1e16"
    print(f"PASS 1D cold epitaxy: grown={grown:.4f} um, P={p_top:.3e} cm^-3")


def test_2d_cold_dy(binary, work):
    folder = work / "cold_2d"
    folder.mkdir()
    deck = (WAFER_2D
            + "structure outfile=before.str\n"
            + "epitaxy thick=0.4 boron=2e16 dy=0.05\n"
            + "structure outfile=after.str\nquit\n")
    r = run_deck(binary, folder, deck)
    assert r.returncode == 0 and "ERROR" not in r.stdout, f"2D cold failed:\n{r.stdout}"
    audit(folder / "after.str")
    y0, y1 = surface_depth(folder / "before.str"), surface_depth(folder / "after.str")
    grown = y0 - y1
    assert abs(grown - 0.4) < 1e-4, f"2D cold grown={grown}, expected 0.4"
    old = inventories(folder / "before.str", (5,), box=True)[3, 5]
    new = inventories(folder / "after.str", (5,), box=True)[3, 5]
    want = old + 2e16 * 0.4 * 0.4
    assert abs(new / want - 1.0) < 1e-5, f"2D cold B dose {new:.6e} vs {want:.6e}"
    print(f"PASS 2D cold epitaxy (dy=0.05): grown={grown:.4f} um, dose err={new / want - 1:+.1e}")


def test_1d_buried_layer_updiffusion(binary, work):
    folder = work / "buried_1d"
    folder.mkdir()
    deck = (WAFER_1D
            + "method fermi\n"
            + "implant arsenic dose=5e15 energy=60\n"
            + "diffuse time=10 temp=1050 nitrogen\n"
            + "structure outfile=before.str\n"
            + "epitaxy silicon thick=1.0 phosphorus=1e15 time=20 temp=1100 steps=8\n"
            + "structure outfile=after.str\nquit\n")
    r = run_deck(binary, folder, deck)
    assert r.returncode == 0 and "ERROR" not in r.stdout, f"1D buried layer failed:\n{r.stdout}"
    grown = surface_depth(folder / "before.str", is_1d=True) - surface_depth(folder / "after.str", is_1d=True)
    assert abs(grown - 1.0) < 1e-4, f"1D buried grown={grown}, expected 1.0"
    as_epi = max_conc_range(folder / "after.str", 2, -0.10, -0.35, is_1d=True)
    p_surf = max_conc_range(folder / "after.str", 3, -0.75, is_1d=True)
    assert as_epi > 1e17, f"expected As updiffusion into epi, got {as_epi:.3e}"
    assert abs(p_surf / 1e15 - 1.0) < 0.05, f"expected surface P ~ 1e15, got {p_surf:.3e}"
    print(f"PASS 1D buried-layer epitaxy: grown={grown:.4f} um, As(-0.1..-0.35)={as_epi:.3e}, P(surf)={p_surf:.3e}")


def test_2d_athena_rate_and_ramp(binary, work):
    folder = work / "athena_2d"
    folder.mkdir()
    deck = (WAFER_2D
            + "method fermi\n"
            + "implant boron dose=1e15 energy=20\n"
            + "structure outfile=before.str\n"
            + "epitaxy time=15 temperature=1050 rate=0.04 c.phosphor=5e15 divisions=12 steps=6\n"
            + "structure outfile=mid.str\n"
            + "epitaxy thick=0.2 temp=950 t.final=1050 t.rate=20 phosphorus=1e16 steps=4\n"
            + "structure outfile=after.str\nquit\n")
    r = run_deck(binary, folder, deck)
    assert r.returncode == 0 and "ERROR" not in r.stdout, f"2D Athena/ramp failed:\n{r.stdout}"
    audit(folder / "mid.str")
    audit(folder / "after.str")
    g1 = surface_depth(folder / "before.str") - surface_depth(folder / "mid.str")
    g2 = surface_depth(folder / "mid.str") - surface_depth(folder / "after.str")
    assert abs(g1 - 0.6) < 1e-4, f"2D rate*time grown={g1}, expected 0.6"
    assert abs(g2 - 0.2) < 1e-4, f"2D ramp grown={g2}, expected 0.2"
    b_epi = max_conc_range(folder / "mid.str", 5, -0.10, -0.35)
    p_top = max_conc_range(folder / "after.str", 3, -0.70)
    assert b_epi > 1e17, f"expected B updiffusion into 2D epi, got {b_epi:.3e}"
    assert 8.0e15 < p_top <= 1.01e16, f"expected top P in (8e15, 1e16], got {p_top:.3e}"
    p_dose = inventories(folder / "after.str", (3,), box=True)[3, 3]
    p_want = (5e15 * 0.6 + 1e16 * 0.2) * 0.4
    assert abs(p_dose / p_want - 1.0) < 0.02, f"2D P dose {p_dose:.4e} vs expected {p_want:.4e}"
    print(f"PASS 2D Athena rate + ramp epitaxy: g1={g1:.4f} um, g2={g2:.4f} um, B_epi={b_epi:.3e}, P_top={p_top:.3e}, P_dose_err={p_dose / p_want - 1:+.2%}")


def test_error_cases(binary, work):
    bad_cards = [
        ("missing_thick", "epitaxy phosphorus=1e15"),
        ("time_no_temp", "epitaxy thick=0.5 time=10"),
        ("temp_no_time", "epitaxy thick=0.5 temp=1050"),
        ("inconsistent_rate", "epitaxy thick=1.0 rate=0.1 time=5 temp=1050"),
        ("two_dopants", "epitaxy thick=0.5 boron=1e15 phosphorus=1e15"),
        ("alias_dup", "epitaxy thick=0.5 boron=1e15 c.boron=1e15"),
    ]
    for name, card in bad_cards:
        folder = work / f"bad_{name}"
        folder.mkdir()
        r = run_deck(binary, folder, WAFER_1D + card + "\nquit\n")
        assert r.returncode != 0, f"{name} should have failed but exited 0:\n{r.stdout}"
    print(f"PASS error rejection ({len(bad_cards)} invalid cases rejected)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    binary = parser.parse_args().binary.resolve()
    work = Path(tempfile.mkdtemp(prefix="suprem4_epitaxy_"))
    test_1d_cold(binary, work)
    test_2d_cold_dy(binary, work)
    test_1d_buried_layer_updiffusion(binary, work)
    test_2d_athena_rate_and_ramp(binary, work)
    test_error_cases(binary, work)
    print("ALL EPITAXY TESTS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
