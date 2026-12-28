#!/usr/bin/env python3
"""The layout editor's server side (workbench/gds_edit.py, fab/layout*): what the page does not edit
survives a save, edits land in the GDS file, and conflicting or broken edits leave the file alone."""
from __future__ import annotations

import json
from math import pi
from pathlib import Path
import sys
import tempfile
import threading
import urllib.error
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
for folder in ("workbench", "suprem4/tools", "suprem_viewer/webapp"):
    sys.path.insert(0, str(ROOT / folder))


def _awkward(path):
    """A layout with everything the page cannot draw: a path, an array of instances, properties, many points."""
    import gdstk
    library = gdstk.Library("CHIP", unit=1e-6, precision=1e-9)
    kid = library.new_cell("KID")
    kid.add(gdstk.rectangle((0, 0), (1, 1), layer=3))
    top = library.new_cell("TOP")
    round_ = gdstk.ellipse((0, 0), 5, tolerance=1e-4, layer=5)
    assert len(round_.points) > 199
    tagged = gdstk.rectangle((0, 0), (2, 2), layer=9, datatype=4)
    tagged.set_gds_property(5, "hello")
    top.add(round_, tagged, gdstk.FlexPath([(0, 0), (5, 0), (5, 5)], 0.4, layer=7, simple_path=True),
            gdstk.Reference(kid, (3, 3), rotation=pi / 2, columns=2, rows=3, spacing=(2, 2)),
            gdstk.Label("src", (1, 1), layer=9, texttype=4, rotation=0.5, anchor="nw"))
    library.new_cell("SPARE").add(gdstk.rectangle((0, 0), (4, 4), layer=1))
    library.write_gds(str(path), max_points=0)
    return path


def _cells(gds):
    import gds_edit
    return {cell.name: cell for cell in gds_edit.read(gds).cells}


def _facts(cell):
    """Everything of a cell that a save must keep."""
    return {
        "poly": [(p.layer, p.datatype, p.points.round(6).tolist(), p.properties) for p in cell.polygons],
        "path": [(p.layers, p.datatypes, p.spine().round(6).tolist(), p.widths().tolist(), p.simple_path) for p in cell.paths],
        "ref": [(r.cell_name, r.origin, r.rotation, r.repetition.columns, r.repetition.rows, r.bounding_box())
                for r in cell.references],
        "label": [(t.text, t.origin, t.layer, t.texttype, t.rotation, t.anchor) for t in cell.labels],
    }


def _edit(gds, change):
    """Load as the page does, change its cells, save as the page does: only changed cells send shapes."""
    import gds_edit
    doc = json.loads(json.dumps(gds_edit.load(gds)))
    cells = {c["name"]: {"name": c["name"], "src": c["name"], "shapes": None, "_all": c["shapes"]} for c in doc["cells"]}
    cells = change(cells) or cells
    out = [{k: v for k, v in c.items() if k != "_all"} for c in cells.values()]
    library = gds_edit.read(gds)
    changes = gds_edit.apply(library, json.loads(json.dumps(out)))
    gds_edit.write(library, gds, backup=True)
    return changes


def _refused(gds, change, message):
    before = gds.read_bytes()
    try:
        _edit(gds, change)
    except ValueError as error:
        assert message in str(error), error
    else:
        raise AssertionError(f"accepted: {message}")
    assert gds.read_bytes() == before and not list(gds.parent.glob("*.tmp")), "the file was touched"


def test_untouched_content_survives(tmp):
    gds = _awkward(tmp / "a.gds")
    before = {n: _facts(c) for n, c in _cells(gds).items()}
    raw = gds.read_bytes()

    def resend(cells):                          # the page touched TOP and changed nothing: src only
        cells["TOP"]["shapes"] = [{k: v for k, v in s.items() if k in ("k", "src", "l", "d", "t", "x", "y")}
                                  for s in cells["TOP"]["_all"]]
    assert _edit(gds, resend) == {"renamed": {}, "deleted": []}
    assert {n: _facts(c) for n, c in _cells(gds).items()} == before
    assert (tmp / "a.gds.bak").read_bytes() == raw


def test_edits(tmp):
    gds = _awkward(tmp / "b.gds")
    before = _facts(_cells(gds)["TOP"])

    def change(cells):
        top = cells["TOP"]["_all"]
        for s in top:
            if s["k"] == "poly" and s["l"] == 9:
                s["p"] = [[0, 0], [2.5, 0], [2.5, 2], [0, 2]]
            elif s["k"] in ("path", "ref"):
                s.update(dx=1.0, dy=-2.0)
            elif s["k"] == "label":
                s.update(t="drain", x=1.25, l=10)
        cells["TOP"]["shapes"] = top + [{"k": "poly", "src": None, "l": 2, "d": 0, "p": [[0, 0], [1, 0], [1, 1]]}]
        cells["KID"]["name"] = "BABY"
        del cells["SPARE"]
        # a copy of a cell holds copies of the objects as they are in the file, not as edited in TOP
        cells["COPY"] = {"name": "COPY", "src": None, "shapes": [
            {k: v for k, v in s.items() if k in ("k", "src", "l", "d")} for s in cells["TOP"]["_all"] if s["k"] in ("path", "ref")]}

    assert _edit(gds, change) == {"renamed": {"KID": "BABY"}, "deleted": ["SPARE"]}
    cells = _cells(gds)
    assert sorted(cells) == ["BABY", "COPY", "TOP"]
    top, copy = _facts(cells["TOP"]), _facts(cells["COPY"])
    edited = next(p for p in top["poly"] if p[0] == 9)
    assert sorted(edited[2]) == [[0, 0], [0, 2], [2.5, 0], [2.5, 2]] and edited[1] == 4
    assert edited[3] == next(p for p in before["poly"] if p[0] == 9)[3] != []         # its property is kept
    assert len(next(p for p in top["poly"] if p[0] == 5)[2]) > 199                    # not split in pieces
    assert len(top["poly"]) == 3 and any(p[0] == 2 for p in top["poly"])
    assert top["path"][0][2] == [[x + 1, y - 2] for x, y in before["path"][0][2]] and copy["path"] == before["path"]
    assert top["ref"][0][:2] == ("BABY", (4.0, 1.0)) and copy["ref"][0][1] == before["ref"][0][1]
    assert top["ref"][0][3:5] == (2, 3)
    text, origin, layer, texttype, rotation, anchor = top["label"][0]
    assert (text, origin, layer, texttype, anchor) == ("drain", (1.25, 1.0), 10, 4, before["label"][0][5])
    assert rotation == before["label"][0][4]


def test_names_can_be_swapped(tmp):
    gds = _awkward(tmp / "c.gds")

    def swap(cells):
        cells["KID"]["name"], cells["SPARE"]["name"] = "SPARE", "KID"
    _edit(gds, swap)
    cells = _cells(gds)
    assert cells["SPARE"].polygons[0].layer == 3 and cells["KID"].polygons[0].layer == 1
    assert cells["TOP"].references[0].cell_name == "SPARE"


def test_refused_edits_leave_the_file(tmp):
    gds = _awkward(tmp / "d.gds")

    def shapes(cell, *new):
        return lambda cells: cells[cell].update(shapes=[*cells[cell]["_all"], *new])
    poly = {"k": "poly", "src": None, "l": 1, "d": 0}
    _refused(gds, lambda cells: {n: c for n, c in cells.items() if n != "KID"}, "TOP contains it")
    _refused(gds, lambda cells: cells["KID"].update(name="TOP"), "Two cells are named TOP")
    _refused(gds, lambda cells: cells["KID"].update(name="has space"), "cell name")
    _refused(gds, shapes("KID", {"k": "ref", "src": ["TOP", 0], "dx": 0, "dy": 0}), "contain itself")
    _refused(gds, shapes("KID", {**poly, "p": [[0, 0], [1, 0]]}), "three points")
    _refused(gds, shapes("KID", {**poly, "p": [[0, 0], [1, 0], [2, 0]]}), "no area")
    _refused(gds, shapes("KID", {**poly, "p": [[0, 0], [1, 0], [1, "x"]]}), "not a number")
    _refused(gds, shapes("KID", {**poly, "p": [[0, 0], [3e6, 0], [1, 1]]}), "outside")
    _refused(gds, shapes("KID", {**poly, "l": -1, "p": [[0, 0], [1, 0], [1, 1]]}), "whole numbers")
    _refused(gds, shapes("KID", {"k": "poly", "src": ["KID", 7], "l": 1, "d": 0}), "not in the file")
    _refused(gds, shapes("KID", {"k": "path", "src": None}), "not drawn")
    _refused(gds, shapes("KID", {"k": "label", "src": None, "l": 1, "d": 0, "t": " ", "x": 0, "y": 0}), "label")


def test_example_layouts_round_trip(tmp):
    """Every shipped layout, each cell sent back unchanged, gives the same masks to the deck."""
    import gds_edit
    layouts = sorted((ROOT / "decks").glob("*/layout/*.gds"))
    assert layouts
    for source in layouts:
        gds = tmp / source.name
        gds.write_bytes(source.read_bytes())
        before = {n: [(p.layer, p.datatype, p.points.tolist()) for p in c.get_polygons()] for n, c in _cells(gds).items()}
        cells = [{"name": c["name"], "src": c["name"], "shapes": c["shapes"]} for c in gds_edit.load(gds)["cells"]]
        library = gds_edit.read(gds)
        gds_edit.apply(library, json.loads(json.dumps(cells)))
        gds_edit.write(library, gds)
        after = {n: [(p.layer, p.datatype, p.points.tolist()) for p in c.get_polygons()] for n, c in _cells(gds).items()}
        assert after == before, source.name


def test_api(tmp):
    import maskdeck
    import new_project
    import server
    app = server.App(token="gds-test-token-0123456789")
    httpd = server._Server(("127.0.0.1", 0), server.make_handler(app))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()

    def call(route, body):
        req = urllib.request.Request(f"http://127.0.0.1:{httpd.server_address[1]}/api/{route}", method="POST",
                                     data=json.dumps(body).encode(), headers={"X-OTV": app.token})
        try:
            with urllib.request.urlopen(req, timeout=20) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as e:
            return json.loads(e.read())

    try:
        # a project that starts from a drawn transistor renders as it is
        deck = new_project.create_project(tmp / "drawn")
        layout = deck.parent / "layout" / "devices.json"
        rendered, _ = maskdeck.render(deck.read_text(), maskdeck.load_layout(
            layout, "nmos", {n: m.gds for n, m in maskdeck.parse_layers(deck.read_text()).items()}))
        assert "tag=left" in rendered and "mask name=" not in rendered.replace("# ", "")
        path = str(deck)
        doc = call("fab/layout", {"path": path})
        assert [m["name"] for m in doc["masks"]] == ["ACTIVE", "POLY", "NSD", "CONTACT"] and not doc["outside"]
        assert list(doc["devices"]) == ["nmos", "gate_cap", "drain_diode"]

        # rename the device's cell, shorten the gate, add a layer: GDS, devices.json and deck follow
        cell = doc["cells"][0]
        gate = next(s for s in cell["shapes"] if s["k"] == "poly" and s["l"] == 2)
        gate["p"] = [[3.8, -3], [4.2, -3], [4.2, 3], [3.8, 3]]
        cell["shapes"].append({"k": "poly", "src": None, "l": 8, "d": 0, "p": [[0, 0], [1, 0], [1, 1], [0, 1]]})
        body = {"path": path, "base": doc["base"], "deck_base": doc["deck_base"], "backup": True,
                "cells": [{"name": "NMOS_L04", "src": "NMOS", "shapes": cell["shapes"]}],
                "new_masks": [{"name": "METAL", "gds": "8/0"}]}
        assert "changed on disk" in call("fab/layout-save", {**body, "base": "0"})["error"]
        assert "deck changed" in call("fab/layout-save", {**body, "deck_base": "0"})["error"]
        assert "device nmos uses it" in call("fab/layout-save", {**body, "new_masks": [], "cells": [
            {"name": "OTHER", "src": None, "shapes": []}]})["error"]
        runner = app._runner()
        runner.busy_deck = lambda deck: True
        assert "are running" in call("fab/layout-save", body)["error"]
        del runner.busy_deck
        assert call("fab/layout", {"path": path})["base"] == doc["base"]         # nothing written yet
        saved = call("fab/layout-save", body)
        assert "error" not in saved, saved
        assert saved["cells"] == ["NMOS_L04"] and saved["data"]["devices"]["nmos"]["cell"] == "NMOS_L04"
        assert "mask name=METAL gds=8/0" in deck.read_text() == saved["text"]
        assert saved["layout"]["base"] != doc["base"] and saved["masks"]["METAL"] == "8/0"
        assert (deck.parent / "layout" / "drawn.gds.bak").is_file()
        gate = maskdeck.load_layout(layout, "nmos", {"POLY": (2, 0)}).layers["POLY"]
        assert [tuple(round(x, 9) for x in span) for span in gate] == [(3.8, 4.2)], gate

        # a deck without a layout gets an empty one
        plain = new_project.create_project(tmp / "plain", template="2d")
        assert "no devices file" in call("fab/layout", {"path": str(plain)})["error"]
        new = call("fab/layout-new", {"path": str(plain)})
        assert new["cells"] == ["DEVICE"] and Path(new["gds"]) == plain.parent / "layout" / "plain.gds", new
        assert call("fab/layout", {"path": str(plain)})["cells"] == [{"name": "DEVICE", "shapes": []}]
        assert "already has" in call("fab/layout-new", {"path": str(plain)})["error"]
        r = call("fab/project-new", {"name": "web", "location": str(tmp)})
        assert r["masks"] and r["draw"] and (tmp / "web" / "layout" / "web.gds").is_file()
    finally:
        httpd.shutdown()
        httpd.server_close()


def main():
    try:
        import gdstk  # noqa: F401
    except ImportError:
        print("SKIP test_gds_edit.py (gdstk is not installed)")
        return
    for name, test in list(globals().items()):
        if name.startswith("test_") and callable(test):
            with tempfile.TemporaryDirectory() as tmp:
                test(Path(tmp))
            print(f"  ok  {name}")


if "pytest" in sys.modules:
    import pytest

    @pytest.fixture
    def tmp(tmp_path):
        pytest.importorskip("gdstk")
        return tmp_path


if __name__ == "__main__":
    main()
