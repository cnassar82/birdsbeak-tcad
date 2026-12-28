"""Read a GDS layout for the page's layout editor, and write its edits back.

The page edits polygons, text labels and cells. What it cannot draw (paths, instances of other cells,
properties, label anchors) must survive a save, so a save does not rebuild the layout from the page's
data: it reads the file again, and every shape the page sends names the object it came from (`src`).
Untouched cells are not even sent.

Shapes, in µm (`l`/`d`: GDS layer and data type, or text type for a label):
    {"k": "poly",  "src", "l", "d", "p": [[x, y], ...]}      p is left out if it did not change
    {"k": "label", "src", "l", "d", "t": text, "x", "y"}
    {"k": "path",  "src", "dx", "dy", "o": outlines}         o (only read) is what the page draws:
    {"k": "ref",   "src", "dx", "dy", "cell", "o", "box"}    [{"l", "d", "p"}, ...]
"""

from __future__ import annotations

import hashlib
from math import isfinite
import os
from pathlib import Path
import re
import shutil

CELL_NAME = re.compile(r"[A-Za-z0-9_$?.-]{1,64}")
MAX_VERTICES = 200_000          # of the shapes the page edits
MAX_REF_VERTICES = 60_000       # of what instances show; beyond it an instance is drawn as its box
KINDS = {"poly": "polygons", "path": "paths", "label": "labels", "ref": "references"}

# The layout a new project starts with when there is no GDS file: one MOS transistor to edit.
STARTER_LAYERS = {"ACTIVE": (1, 0), "POLY": (2, 0), "NSD": (3, 0), "CONTACT": (4, 0)}
STARTER_DEVICE = {"cell": "NMOS", "cut": [[0, 0], [8, 0]], "description": "NMOS, drawn poly 1 um", "type": "nmos",
                  "gate_length_um": 1.0}
# the devices of a new project: the transistor, and 1D columns through its gate and its drain
STARTER_DEVICES = {
    "nmos": STARTER_DEVICE,
    "gate_cap": {"cell": "NMOS", "point": [4, 0], "description": "Gate capacitor of the NMOS (1D)", "type": "cap"},
    "drain_diode": {"cell": "NMOS", "point": [6, 0], "description": "Drain junction of the NMOS, n+ on p (1D)",
                    "type": "diode"},
}


def digest(gds: Path) -> str:
    return hashlib.sha256(Path(gds).read_bytes()).hexdigest()


def _points(polygon) -> list[list[float]]:
    return [[round(float(x), 7), round(float(y), 7)] for x, y in getattr(polygon, "points", polygon)]


def _outline(polygon) -> dict:
    return {"l": polygon.layer, "d": polygon.datatype, "p": _points(polygon)}


def read(gds: Path):
    """The GDS library in µm, fresh from the file (saving changes its objects)."""
    import gdstk

    try:
        return gdstk.read_gds(str(gds), unit=1e-6)
    except (OSError, RuntimeError) as error:
        raise ValueError(f"{Path(gds).name} cannot be read as GDS: {error}") from None


def load(gds: Path) -> dict:
    """The layout for the page: {file, base, dbu (µm), cells: [{name, shapes}]}."""
    gds = Path(gds)
    base = digest(gds)
    library = read(gds)
    total = sum(len(p.points) for cell in library.cells for p in cell.polygons)
    if total > MAX_VERTICES:
        raise ValueError(f"{gds.name} has {total} polygon points, too many for this editor (at most {MAX_VERTICES}). "
                         "Edit it in KLayout, or cut out the cells you simulate.")
    left = MAX_REF_VERTICES
    cells = []
    for cell in library.cells:
        shapes = []
        for i, p in enumerate(cell.polygons):
            shapes.append({"k": "poly", "src": [cell.name, i], **_outline(p)})
        for i, path in enumerate(cell.paths):
            shapes.append({"k": "path", "src": [cell.name, i], "o": [_outline(p) for p in path.to_polygons()]})
        for i, ref in enumerate(cell.references):
            shape = {"k": "ref", "src": [cell.name, i], "cell": ref.cell_name, "o": [], "box": None}
            box = ref.bounding_box() if not isinstance(ref.cell, str) else None     # a str: the cell is not in the file
            if box is not None:
                shape["box"] = [round(float(v), 7) for corner in box for v in corner]
                if left > 0:
                    polygons = ref.get_polygons()
                    count = sum(len(p.points) for p in polygons)
                    if count <= left:
                        shape["o"] = [_outline(p) for p in polygons]
                    left -= count
            shapes.append(shape)
        for i, label in enumerate(cell.labels):
            x, y = label.origin
            shapes.append({"k": "label", "src": [cell.name, i], "l": label.layer, "d": label.texttype,
                           "t": label.text, "x": round(float(x), 7), "y": round(float(y), 7)})
        cells.append({"name": cell.name, "shapes": shapes})
    return {"file": str(gds), "base": base, "dbu": float(f"{library.precision * 1e6:.6g}"), "cells": cells}


# ---- saving

def _layer(shape: dict) -> tuple[int, int]:
    pair = shape.get("l"), shape.get("d")
    if any(isinstance(v, bool) or not isinstance(v, int) or not 0 <= v <= 65535 for v in pair):
        raise ValueError(f"A GDS layer and data type are whole numbers from 0 to 65535, not {pair[0]}/{pair[1]}.")
    return pair


def _number(value, limit: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value):
        raise ValueError("A shape has a coordinate that is not a number.")
    if abs(value) > limit:
        raise ValueError(f"The coordinate {value:g} µm is outside what this GDS file can hold (±{limit:g} µm).")
    return float(value)


def _build(shape: dict, original: dict, limit: float):
    """The gdstk object of one shape of the page: a copy of the object it came from with its changes, or a new one."""
    import gdstk

    kind = shape.get("k")
    if kind not in KINDS:
        raise ValueError(f"Unknown kind of shape: {kind!r}.")
    old = None
    if shape.get("src") is not None:
        try:
            name, index = shape["src"]
            if index < 0:
                raise IndexError
            old = original[name][kind][index]
        except (KeyError, IndexError, TypeError, ValueError):
            raise ValueError("A shape refers to one that is not in the file. Reopen the layout.") from None
    if kind in ("path", "ref"):
        if old is None:
            raise ValueError("Paths and instances can be moved, copied and deleted here, not drawn.")
        new = old.copy()
        dx, dy = _number(shape.get("dx", 0), limit), _number(shape.get("dy", 0), limit)
        if dx or dy:
            if kind == "path":
                new.translate(dx, dy)
            else:
                new.origin = (new.origin[0] + dx, new.origin[1] + dy)
        return new
    layer, datatype = _layer(shape)
    if kind == "label":
        text = shape.get("t")
        if (old is None or text != old.text) and (
                not isinstance(text, str) or not text.strip() or not text.isascii() or not text.isprintable() or len(text) > 512):
            raise ValueError("A label needs a text of plain (ASCII) characters.")
        at = (_number(shape.get("x"), limit), _number(shape.get("y"), limit))
        if old is None:
            return gdstk.Label(text, at, layer=layer, texttype=datatype)
        new = old.copy()
        new.text, new.origin, new.layer, new.texttype = text, at, layer, datatype
        return new
    points = shape.get("p")
    if points is None:
        if old is None:
            raise ValueError("A new polygon needs its points.")
        new = old.copy()
        new.layer, new.datatype = layer, datatype
        return new
    try:
        points = [(_number(x, limit), _number(y, limit)) for x, y in points]
    except TypeError:
        raise ValueError("A polygon is a list of [x, y] points.") from None
    if len(points) < 3:
        raise ValueError("A polygon needs at least three points.")
    new = gdstk.Polygon(points, layer=layer, datatype=datatype)
    if new.area() <= 0:
        raise ValueError(f"A polygon on layer {layer}/{datatype} at ({points[0][0]:g}, {points[0][1]:g}) has no area.")
    if old is not None:
        for name, *values in old.properties:
            new.set_property(name, values)
    return new


def _check_names(cells: list[dict], original: dict) -> None:
    seen: set[str] = set()
    sources: set[str] = set()
    for cell in cells:
        name, src = cell.get("name"), cell.get("src")
        if not isinstance(name, str) or (name != src and not CELL_NAME.fullmatch(name)):
            raise ValueError(f"Use a cell name of letters, digits, '_', '$', '?', '.' or '-' (at most 64), not {name!r}.")
        if name in seen:
            raise ValueError(f"Two cells are named {name}.")
        seen.add(name)
        if src is None:
            continue
        if src not in original or src in sources:
            raise ValueError("The cells do not match the file. Reopen the layout.")
        sources.add(src)


def _check_no_loops(library) -> None:
    done: set[str] = set()

    def visit(cell, above):
        if cell.name in above:
            raise ValueError(f"Cell {cell.name} would contain itself.")
        if cell.name in done:
            return
        for ref in cell.references:
            if not isinstance(ref.cell, str):
                visit(ref.cell, above | {cell.name})
        done.add(cell.name)

    for cell in library.cells:
        visit(cell, frozenset())


def apply(library, cells: list[dict]) -> dict:
    """Put the page's cells [{name, src: the cell's name in the file or None, shapes: list, or None if
    unchanged}] into a library just read. A cell of the file that is not listed is deleted.
    Gives {"renamed": {old: new}, "deleted": [names]}."""
    import gdstk

    if not isinstance(cells, list) or not cells or not all(isinstance(c, dict) for c in cells):
        raise ValueError("A layout needs at least one cell.")
    by_name = {cell.name: cell for cell in library.cells}
    original = {name: {kind: list(getattr(cell, attr)) for kind, attr in KINDS.items()} for name, cell in by_name.items()}
    _check_names(cells, original)
    limit = library.precision * 1e6 * (2 ** 31 - 1)
    # build everything before changing anything: a copy must come from the object as it is in the file
    built = []
    for cell in cells:
        shapes = cell.get("shapes")
        if shapes is None:
            if cell.get("src") is None:
                raise ValueError(f"The new cell {cell['name']} came without its shapes.")
        elif not isinstance(shapes, list) or not all(isinstance(s, dict) for s in shapes):
            raise ValueError("The shapes of a cell must be a list.")
        try:
            built.append(None if shapes is None else [_build(s, original, limit) for s in shapes])
        except ValueError as error:
            raise ValueError(f"{cell['name']}: {error}") from None
    kept = {cell["src"] for cell in cells if cell.get("src") is not None}
    deleted = [name for name in by_name if name not in kept]
    library.remove(*(by_name[name] for name in deleted))
    for cell, objects in zip(cells, built):
        target = by_name.get(cell.get("src"))
        if target is None:
            target = gdstk.Cell(cell["name"])
            library.add(target)
        elif objects is not None:
            target.remove(*(o for group in original[cell["src"]].values() for o in group))
        if objects:
            target.add(*objects)
    for cell in cells:                  # after the removals above; references hold their cell, not its name
        if cell.get("src") is not None:
            by_name[cell["src"]].name = cell["name"]
    gone = {id(by_name[name]) for name in deleted}
    for cell in library.cells:
        for ref in cell.references:
            if id(ref.cell) in gone:
                raise ValueError(f"Cell {ref.cell_name} cannot be deleted: {cell.name} contains it.")
    _check_no_loops(library)
    return {"renamed": {c["src"]: c["name"] for c in cells if c.get("src") not in (None, c["name"])}, "deleted": deleted}


def _census(library) -> dict:
    return {cell.name: tuple(len(getattr(cell, attr)) for attr in KINDS.values()) for cell in library.cells}


def write(library, gds: Path, *, backup: bool = False) -> None:
    """Write a library in one step, after reading the new file back. `backup` keeps the present file as <name>.bak."""
    gds = Path(gds).resolve()           # a linked layout stays a link
    tmp = gds.with_name(f".{gds.name}.{os.getpid()}.tmp")
    try:
        library.write_gds(str(tmp), max_points=0)       # the default splits polygons of more than 199 points
        if _census(read(tmp)) != _census(library):
            raise ValueError("The layout did not read back as it was written; the file was not changed.")
        if gds.exists():
            shutil.copymode(gds, tmp)
            if backup:
                shutil.copy2(gds, gds.with_name(gds.name + ".bak"))
        os.replace(tmp, gds)
    finally:
        tmp.unlink(missing_ok=True)


def rename_in_devices(data: dict, renamed: dict, deleted: list[str]) -> dict:
    """The devices data after cells were renamed and deleted. A device's cell cannot be deleted.
    Devices with a GDS file of their own are left alone."""
    devices = {}
    for name, spec in (data.get("devices") or {}).items():
        if isinstance(spec, dict) and not (spec.get("gds") and spec["gds"] != data.get("gds")):
            cell = spec.get("cell")
            if cell in deleted:
                raise ValueError(f"Cell {cell} cannot be deleted: the device {name} uses it. Remove the device first.")
            if cell in renamed:
                spec = {**spec, "cell": renamed[cell]}
        devices[name] = spec
    return {**data, "devices": devices}


# ---- new layouts

def new_layout(gds: Path, *, cell: str = "DEVICE", starter: bool = False) -> None:
    """Write a new GDS file: an empty cell, or with `starter` one MOS transistor on STARTER_LAYERS."""
    import gdstk

    gds = Path(gds)
    if gds.exists():
        raise ValueError(f"{gds} already exists.")
    library = gdstk.Library(re.sub(r"[^A-Za-z0-9_]", "_", gds.stem).upper()[:32] or "LAYOUT", unit=1e-6, precision=1e-9)
    if not starter:
        library.new_cell(cell)
    else:
        nmos = library.new_cell(STARTER_DEVICE["cell"])

        def rect(mask, x0, x1, half):
            layer, datatype = STARTER_LAYERS[mask]
            nmos.add(gdstk.rectangle((x0, -half), (x1, half), layer=layer, datatype=datatype))

        rect("ACTIVE", 1, 7, 2)
        rect("POLY", 3.5, 4.5, 3)
        rect("NSD", 0.5, 7.5, 2.5)
        for text, x0, x1 in (("source", 1.6, 2.4), ("gate", 3.75, 4.25), ("drain", 5.6, 6.4)):
            rect("CONTACT", x0, x1, 0.5)
            layer, datatype = STARTER_LAYERS["CONTACT"]
            nmos.add(gdstk.Label(text, ((x0 + x1) / 2, 0), layer=layer, texttype=datatype))
    gds.parent.mkdir(parents=True, exist_ok=True)
    write(library, gds)


def new_devices_file(deck: Path) -> Path:
    """Start layout/ beside a deck that has no devices file: an empty layout and the devices.json that names it."""
    from device_specs import save
    from runner import DEVICES_FILE, find_devices_file

    deck = Path(deck)
    if find_devices_file(deck) is not None:
        raise ValueError("This deck already has a devices file.")
    folder = deck.parent / "layout"
    stem = re.sub(r"[^A-Za-z0-9_.-]", "_", deck.parent.name) or "layout"
    gds, n = folder / f"{stem}.gds", 2
    while gds.exists():
        gds, n = folder / f"{stem}_{n}.gds", n + 1
    new_layout(gds)
    path = folder / DEVICES_FILE
    save(path, {"gds": gds.name, "devices": {}})
    return path
