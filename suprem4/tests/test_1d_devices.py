#!/usr/bin/env python3
"""End-to-end verification of 1D devices, simulations, Wafer Fab API, and SRP comparison.

Covers:
1. 1D MOS CAP (poly gate and bare gate oxide) — C-V, surface/sheet n,p vs VG, bias VTUs
2. 1D P-N junction diode — forward & reverse I-V, ideality n, Vf, rectification ratio
3. 1D NPN BJT with internal majority-only base — Gummel (Ie(base)==0, NF~1, beta) & IC-VCE
4. Wafer Fab API for unmasked 1D decks, Contact/Test forms, Results table, Node info
5. 1D SRP profile discovery, unit conversion, and 1D Poisson equilibrium carrier overlay
6. maskdeck 1D point rendering preserves is_1d=True
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [
    str(ROOT / "workbench"),
    str(ROOT / "suprem_viewer"),
    str(ROOT / "suprem_viewer" / "webapp"),
    str(ROOT / "suprem4" / "tools"),
]

import curves  # noqa: E402
import device_deck  # noqa: E402
import electrical  # noqa: E402
import fab_doe  # noqa: E402
import fab_results  # noqa: E402
import fab_run  # noqa: E402
import genius_specs  # noqa: E402
import maskdeck  # noqa: E402
import model  # noqa: E402
import new_project  # noqa: E402
import server  # noqa: E402


def wait_run(run: fab_run.FabRun, timeout: float = 120.0) -> None:
    deadline = time.monotonic() + timeout
    while run.active and time.monotonic() < deadline:
        time.sleep(0.2)
    assert not run.active, f"FabRun timed out after {timeout}s: {run.summary()}"
    summary = run.summary()
    assert not summary["errors"], f"FabRun failed: {summary}"


def test_maskdeck_1d_flag():
    deck = (
        "mask name=POLY gds=4/0 edge.spac=0.01\n"
        "maskgrid spac=0.1\n"
        "line y loc=0 spac=0.01 tag=top\n"
        "line y loc=2 spac=0.2 tag=bottom\n"
        "region silicon xlo=left xhi=right ylo=top yhi=bottom\n"
        "initialize boron conc=1e16\n"
    )
    layout = maskdeck.Layout(1.0, layers={"POLY": [(0.0, 1.0)]}, origin=0.0, source="test:1d", is_1d=True)
    rendered, _ = maskdeck.render(deck, layout)
    assert "# maskgrid: 1D column" in rendered, "maskdeck.render dropped layout.is_1d"
    print("  ok  maskdeck 1D column grid preserved")


def test_device_deck_and_forms():
    txt = """physics mobility=IALM qf=1e10
CONTACT Type=GateContact ID=gate WorkFunction=4.17 Label=top
CONTACT Type=OhmicContact ID=body Label=backside
test cv gate=gate body=body vg.start=-2 vg.stop=2 vg.step=0.2
"""
    parsed = device_deck.parse(txt, "cap.inp")
    assert parsed.contacts[0]["target"] == "top"
    assert parsed.contacts[1]["target"] == "backside"

    txt_bjt = """physics mobility=default
CONTACT Type=OhmicContact ID=emitter Label=top
CONTACT Type=OhmicContact ID=base Label=internal Depth=0.25 Side=both
CONTACT Type=OhmicContact ID=collector Label=backside
test gummel vce=2 vbe.stop=0.8
test icvce ib=1e-6,2e-6 vce.stop=5
"""
    parsed_bjt = device_deck.parse(txt_bjt, "bjt.inp")
    assert parsed_bjt.contacts[1]["target"] == "internal"
    assert parsed_bjt.contacts[1]["depth"] == 0.25
    assert parsed_bjt.contacts[1]["side"] == "both"

    txt_diode = """physics mobility=IALM
CONTACT Type=OhmicContact ID=anode Label=top
CONTACT Type=OhmicContact ID=cathode Label=backside
test diode anode=anode cathode=cathode v.forward=1.0 v.reverse=-5 v.step=0.05 reverse.step=0.5
"""
    parsed_d = device_deck.parse(txt_diode, "diode.inp")
    assert parsed_d.tests[0]["kind"] == electrical.DIODE

    # Forms & card builders
    card_c = genius_specs.contact_card({"id": "base", "type": "OhmicContact", "label": "internal", "depth": "0.3"})
    assert "Label=internal" in card_c and "Depth=0.3" in card_c
    card_d = genius_specs.test_card("diode", {"anode": "anode", "cathode": "cathode", "v_forward": "1.1", "v_reverse": "-4"})
    assert card_d.startswith("test diode") and "v.forward=1.1" in card_d and "v.reverse=-4" in card_d
    print("  ok  device_deck & genius_specs 1D contacts and diode/cv/bjt cards")


def test_1d_moscap_poly_and_bare_oxide(tmp: Path):
    # 1a. Poly-gate 1D MOS CAP via new_project + FabRunner (unmasked deck!)
    proj = tmp / "moscap_1d"
    deck = new_project.create_project(proj, template="1d_moscap")
    # Speed up the test sweep step while spanning accumulation to inversion
    gpath = proj / "genius" / "device.inp"
    gpath.write_text(
        "physics mobility=IALM qf=1e10\n"
        "CONTACT Type=GateContact ID=gate WorkFunction=4.17 Label=top\n"
        "CONTACT Type=OhmicContact ID=body Label=backside\n"
        "test cv gate=gate body=body vg.start=-2 vg.stop=2 vg.step=0.25\n"
        "test cv gate=gate body=body prefix=hf vg.start=-2 vg.stop=2 vg.step=0.5 freq=1e6\n",
        encoding="utf-8",
    )
    runner = fab_run.FabRunner()
    try:
        run, tree = runner.start(deck, fab_doe.Design(workers=2, electrical=True), "all")
        assert "electrical" in tree, "Unmasked 1D deck should have an electrical row"
        wait_run(run)
        enode = next(n for n in tree["nodes"] if n.get("kind") == "electrical")
        info = fab_run.node_info(deck, enode["key"], run)
        assert info["status"] == "ok" and len(info["tests"]) == 2
        t, hf = sorted(info["tests"], key=lambda test: test["prefix"])
        assert t["status"] == hf["status"] == "Completed"
        res = t["result"]
        # the same capacitor with an AC solve at each bias: no inversion charge at 1 MHz without a source
        hf_cols, hf_data = curves.read_table(Path(hf["report_path"]).parent / "hf_cv.csv")
        low, high = (electrical.table_column(hf_cols, hf_data, name) for name in ("C [fF/um2]", "C at 1 MHz [fF/um2]"))
        assert abs(high[0] / low[0] - 1) < 0.03 and high[-1] < 0.5 * low[-1], f"1 MHz C-V: {high}, quasi-static {low}"
        assert len(hf["bias_vtus"]) == 9 and hf["result"]["frequency_Hz"] == 1e6, hf["result"]
        assert res["C_max_fF_um2"] > res["C_min_fF_um2"] > 0, f"Bad C-V: {res}"
        assert "carriers_report_path" in t and Path(t["carriers_report_path"]).is_file()
        assert "bias_vtus" in t and len(t["bias_vtus"]) >= 10
        # Verify carriers vs VG: electrons increase from -2V to +2V, holes decrease
        cols, dat = curves.read_table(Path(t["report_path"]).parent / "cv_carriers.csv")
        vg = electrical.table_column(cols, dat, "Vgate [V]")
        ns = electrical.table_column(cols, dat, "n_surf [cm-3]")
        ps = electrical.table_column(cols, dat, "p_surf [cm-3]")
        assert ns[-1] > ns[0] * 1e6, f"Expected electron inversion: n(-2V)={ns[0]:.2e}, n(+2V)={ns[-1]:.2e}"
        assert ps[0] > ps[-1] * 1e6, f"Expected hole accumulation: p(-2V)={ps[0]:.2e}, p(+2V)={ps[-1]:.2e}"
        assert "V_mg_V" in res and "V_inv_V" in res, f"Expected V_mg_V and V_inv_V in {res}"
        # Results table includes C-V metrics
        tbl = fab_results.table(deck, deck.read_text(encoding="utf-8"), tree)
        col_ids = {c["id"] for c in tbl["columns"]}
        assert any("C_max_fF_um2" in cid for cid in col_ids), f"Missing C_max in results table: {col_ids}"
        print(f"  ok  1D MOS CAP (poly): Cmax={res['C_max_fF_um2']:.2f}, Cmin={res['C_min_fF_um2']:.2f} fF/um2, "
              f"Vmg={res['V_mg_V']:.2f}V, Vinv={res['V_inv_V']:.2f}V, bias_vtus={len(t['bias_vtus'])}")

        # 1b. Bare gate oxide (NO poly/metal deposited) with GateContact Label=top on SiO2
        proj2 = tmp / "moscap_bare_ox"
        deck2 = new_project.create_project(proj2, template="1d_moscap")
        lines = [ln for ln in deck2.read_text(encoding="utf-8").splitlines()
                 if not ln.lstrip().startswith(("deposit poly", "implant phosphorus", "diffuse time=20"))]
        deck2.write_text("\n".join(lines) + "\n", encoding="utf-8")
        (proj2 / "genius" / "device.inp").write_text(
            "physics mobility=IALM qf=1e10\n"
            "CONTACT Type=GateContact ID=gate WorkFunction=4.17 Label=top\n"
            "CONTACT Type=OhmicContact ID=body Label=backside\n"
            "test cv gate=gate body=body vg.start=-2 vg.stop=2 vg.step=0.5\n",
            encoding="utf-8",
        )
        run2, tree2 = runner.start(deck2, fab_doe.Design(workers=2, electrical=True), "all")
        wait_run(run2)
        enode2 = next(n for n in tree2["nodes"] if n.get("kind") == "electrical")
        info2 = fab_run.node_info(deck2, enode2["key"], run2)
        res2 = info2["tests"][0]["result"]
        assert res2["C_max_fF_um2"] > res2["C_min_fF_um2"] > 0, f"Bad bare-oxide C-V: {res2}"
        print(f"  ok  1D MOS CAP (bare oxide): Cmax={res2['C_max_fF_um2']:.2f}, Cmin={res2['C_min_fF_um2']:.2f} fF/um2")
    finally:
        runner.shutdown()


def test_new_project_1d_devices(tmp: Path):
    # What New project makes without a GDS file: the 1D points of its drawn transistor run as they are
    deck = new_project.create_project(tmp / "drawn")
    cap = deck.parent / "genius" / "gate_cap.inp"
    text = cap.read_text(encoding="utf-8")
    assert "vg.step=0.1" in text
    cap.write_text(text.replace("vg.step=0.1", "vg.step=0.5"), encoding="utf-8")      # fewer points: faster
    runner = fab_run.FabRunner()
    try:
        run, tree = runner.start(deck, fab_doe.Design(workers=2, electrical=True, devices=["gate_cap", "drain_diode"]), "all")
        wait_run(run)
        tests = [t for n in tree["nodes"] if n.get("kind") == "electrical"
                 for t in fab_run.node_info(deck, n["key"], run)["tests"]]
        assert [t["status"] for t in tests] == ["Completed"] * 2, tests
        cv = next(t["result"] for t in tests if "C_max_fF_um2" in t["result"])
        diode = next(t["result"] for t in tests if "If_max_A" in t["result"])
        assert 1.5 < cv["C_max_fF_um2"] < 2.5 and cv["C_min_fF_um2"] < 0.5 * cv["C_max_fF_um2"], cv     # 14-23 nm of oxide
        assert "note" not in diode and diode["If_max_A"] > 1e6 * abs(diode["Ir_A"]), diode   # the right way round
        print(f"  ok  new project, 1D devices: Cmax={cv['C_max_fF_um2']:.2f} fF/um2, "
              f"diode If/Ir={diode['If_max_A'] / abs(diode['Ir_A']):.1e}")
    finally:
        runner.shutdown()


def test_1d_diode(tmp: Path):
    proj = tmp / "diode_1d"
    deck = new_project.create_project(proj, template="1d_diode")
    runner = fab_run.FabRunner()
    try:
        run, tree = runner.start(deck, fab_doe.Design(workers=2, electrical=True), "all")
        assert "electrical" in tree
        wait_run(run)
        enode = next(n for n in tree["nodes"] if n.get("kind") == "electrical")
        info = fab_run.node_info(deck, enode["key"], run)
        t = info["tests"][0]
        assert t["status"] == "Completed"
        res = t["result"]
        assert 0.9 <= res["n_ideality"] <= 2.2, f"Unexpected diode ideality: {res}"
        assert 0.4 <= res["Vf_V"] <= 1.1, f"Unexpected diode Vf: {res}"
        assert res["If_max_A"] > res["Ir_A"] * 1e5, f"Expected strong rectification: {res}"
        assert res["Ron_ohm_um"] > 0
        print(f"  ok  1D P-N Diode: Vf={res['Vf_V']:.3f}V, n={res['n_ideality']:.3f}, "
              f"If={res['If_max_A']:.2e} A/um, Ir={res['Ir_A']:.2e} A/um")
    finally:
        runner.shutdown()


def test_1d_bjt_internal_base(tmp: Path):
    proj = tmp / "bjt_1d"
    deck = new_project.create_project(proj, template="1d_bjt")
    # Fast clean sweeps for both Gummel and IC-VCE
    (proj / "genius" / "device.inp").write_text(
        "physics mobility=default\n"
        "CONTACT Type=OhmicContact ID=emitter Label=top\n"
        "CONTACT Type=OhmicContact ID=base Label=internal\n"
        "CONTACT Type=OhmicContact ID=collector Label=backside\n"
        "test gummel vce=2 vbe.stop=0.85 vbe.step=0.05\n"
        "test icvce ib=1e-7,2e-7 vce.stop=5 vce.step=0.5\n",
        encoding="utf-8",
    )
    runner = fab_run.FabRunner()
    try:
        run, tree = runner.start(deck, fab_doe.Design(workers=2, electrical=True), "all")
        wait_run(run)
        enode = next(n for n in tree["nodes"] if n.get("kind") == "electrical")
        info = fab_run.node_info(deck, enode["key"], run)
        by_prefix = {t["prefix"]: t for t in info["tests"]}
        assert by_prefix["gummel"]["status"] == "Completed"
        assert by_prefix["icvce"]["status"] == "Completed"
        gres = by_prefix["gummel"]["result"]
        fres = by_prefix["icvce"]["result"]
        assert gres["beta_max"] > 5.0, f"Low BJT gain: {gres}"
        assert 0.95 <= gres["NF"] <= 1.2, f"Unexpected NF: {gres}"
        assert fres["beta"] > 5.0, f"Unexpected IC-VCE beta: {fres}"
        # Verify Ie(base) is identically zero (majority-only internal contact)
        cols, dat = curves.read_table(Path(by_prefix["gummel"]["report_path"]).parent / "gummel.dat")
        ie_base = electrical.table_column(cols, dat, "Ie(base) [A]")
        assert max(abs(v) for v in ie_base) == 0.0, f"Expected Ie(base)==0, got {ie_base}"
        print(f"  ok  1D NPN BJT (internal base): beta_max={gres['beta_max']:.1f}, NF={gres['NF']:.3f}, "
              f"IC-VCE beta={fres['beta']:.1f}, VA={fres.get('VA_V', float('nan')):.1f}V, Ie(base)=0")
    finally:
        runner.shutdown()


def test_fab_api_and_srp_profile(tmp: Path):
    app = server.App(token="test-token-1234567890")
    # 1. Create unmasked 1D project via FabAPI and check Electrical view routes
    r = app.h_fab_project_new({}, {"name": "cal_diode", "location": str(tmp), "template": "1d_diode"})
    deck = r["deck"]
    ginfo = app.h_fab_genius({}, {"path": deck})
    assert len(ginfo["devices"]) == 1 and ginfo["devices"][0]["dim"] == 1
    assert "device.inp" in ginfo["files"] and not ginfo["files"]["device.inp"]["problems"]
    cform = app.h_fab_genius_form({}, {"what": "contact", "labels": []})
    lbl_choices = [c["value"] for c in next(f for f in cform["fields"] if f["name"] == "label")["choices"]]
    assert {"top", "backside", "internal"}.issubset(set(lbl_choices))

    # 2. SRP discovery on ucbcmos161
    ucb_deck = ROOT / "decks" / "ucbcmos161" / "process.in"
    refs = app.h_reflist({"path": str(ucb_deck)}, {})
    names = {it["name"] for it in refs["items"]}
    assert "nmos_channel_srp.csv" in names and "nmos_sd_srp.csv" in names, f"SRP CSVs missing: {names}"
    ch = next(it for it in refs["items"] if it["name"] == "nmos_channel_srp.csv")
    assert ch["depth_origin"] == "silicon" and ch["srp"] is True

    # 3. SRP unit scaling (nm -> um) in overlay_series
    nm_csv = tmp / "sample_srp_nm.csv"
    nm_csv.write_text("Depth (nm),Carrier Conc (cm-3)\n50,1e17\n100,5e16\n200,1e16\n", encoding="utf-8")
    ov = model.overlay_series(nm_csv)
    assert len(ov) == 1 and ov[0]["x_unit"] == "nm"
    assert math.isclose(ov[0]["x"][0], 0.05) and math.isclose(ov[0]["x"][2], 0.2)

    # 4. 1D profile with equilibrium carriers (SRP carrier spilling)
    diode_str = next((tmp / "diode_1d" / "runs" / "fab" / "nodes").glob("*/final.str"), None)
    if diode_str is None:
        diode_str = next((tmp / "diode_1d" / "runs" / "fab" / "nodes").glob("*/*.str"))
    doc = app.store.open(diode_str)
    prof = doc.profile(["NetActive"], 0.5, 0.0, 0.5, 2.0, 200, carriers=True)
    assert "Carriers_eq (SRP)" in prof["series"]
    arr = prof["series"]["Carriers_eq (SRP)"]
    assert any(math.isfinite(float(v)) and abs(float(v)) > 1e15 for v in arr), "Expected finite SRP equilibrium carriers"
    print("  ok  FabAPI unmasked 1D, SRP discovery/units, and 1D Poisson equilibrium carrier profile")


def main():
    print("Running 1D devices & SRP calibration tests...")
    test_maskdeck_1d_flag()
    test_device_deck_and_forms()
    with tempfile.TemporaryDirectory(prefix="otcad-1d-test-") as td:
        tmp = Path(td)
        test_1d_moscap_poly_and_bare_oxide(tmp)
        test_new_project_1d_devices(tmp)
        test_1d_diode(tmp)
        test_1d_bjt_internal_base(tmp)
        test_fab_api_and_srp_profile(tmp)
    print("PASS: all 1D device, simulation, Wafer Fab API, and SRP tests passed.")


if __name__ == "__main__":
    main()
