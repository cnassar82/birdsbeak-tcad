"""Create a workbench project folder.

A project is the folder layout the workbench expects for a process flow:

    <name>/process.in            the SUPREM4 process deck (its #| notes make the report)
    <name>/layout/<file>.gds     the mask layout, copied in, with its KLayout .lyp if one sits beside it
    <name>/layout/devices.json   the devices: a GDS cell and a cut line each (filled in with Devices)
    <name>/genius/               per-device Genius files, genius/<device>.inp

Every new project has a layout. With a GDS file, the deck starts with a `mask` card for every layer
drawn in it (named from the .lyp when there is one), `maskgrid` for the X mesh, and one masked implant
as an example of a mask step. Without one, a first GDS file is drawn (gds_edit): one NMOS transistor,
with the short process that makes it and three devices, the transistor (2D cut), its gate capacitor and
its drain junction (1D points), each with a Genius file.

`template` also makes a deck without masks ('2d', '1d_moscap', '1d_diode', '1d_bjt'), for scripts and tests.
"""

from __future__ import annotations

import json
from pathlib import Path
import re
import shutil
import xml.etree.ElementTree as ElementTree

import device_deck

DECK = "process.in"
LAYOUT = "layout"
DEVICES = "devices.json"
NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
MASK_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]*")


def gds_layers(gds: Path) -> list[tuple[int, int]]:
    """The (layer, datatype) pairs drawn in any cell of a GDS file (polygons and paths)."""
    import gdstk

    library = gdstk.read_gds(str(gds), unit=1e-6)
    pairs = set()
    for cell in library.cells:
        pairs.update((p.layer, p.datatype) for p in cell.polygons)
        for path in cell.paths:
            pairs.update(zip(path.layers, path.datatypes))
    return sorted(pairs)


def lyp_names(lyp: Path) -> dict[tuple[int, int], str]:
    """Layer names from a KLayout layer properties file: the first word of each entry's name."""
    names = {}
    try:
        root = ElementTree.parse(lyp).getroot()
    except (OSError, ElementTree.ParseError):
        return names
    for entry in root.iter("properties"):
        source = re.match(r"\s*(\d+)/(\d+)", entry.findtext("source") or "")
        words = (entry.findtext("name") or "").split()
        if source and words and MASK_NAME.fullmatch(words[0]):
            names.setdefault((int(source[1]), int(source[2])), words[0].upper())
    return names


def mask_names(pairs, names=None) -> dict[tuple[int, int], str]:
    """A unique mask name per GDS layer: the .lyp name, else L<layer> (L<layer>_<datatype>)."""
    names, result, used = names or {}, {}, set()
    for layer, datatype in pairs:
        name = names.get((layer, datatype)) or (f"L{layer}" if datatype == 0 else f"L{layer}_{datatype}")
        base, count = name, 2
        while name in used:
            name, count = f"{base}_{count}", count + 1
        used.add(name)
        result[layer, datatype] = name
    return result


def starter_deck(title: str, masks: dict[tuple[int, int], str] | None = None, gds_name: str = "",
                 *, template: str = "2d") -> str:
    """A small runnable process deck; with masks, a mask deck for the project's layout.

    Without masks, `template` chooses between '2d' (default), '1d_moscap', '1d_diode', and '1d_bjt'.
    """
    if not masks and template == "1d_moscap":
        return "\n".join([
            f"#| # {title}",
            "#| 1D MOS capacitor flow (gate stack + channel doping calibration, C-V and carriers vs VG).",
            "", "option quiet",
            "method two.dim oxide.rel=1e-2 grid.oxide=0.02 max.points=3000", "",
            "line x loc=0.0 spac=0.5 tag=left",
            "line x loc=1.0 spac=0.5 tag=right",
            "line y loc=0.0 spac=0.005 tag=top",
            "line y loc=0.5 spac=0.02",
            "line y loc=2.0 spac=0.1",
            "line y loc=5.0 spac=0.5 tag=bottom",
            "region silicon xlo=left xhi=right ylo=top yhi=bottom",
            "boundary exposed xlo=left xhi=right ylo=top yhi=top",
            "boundary backside xlo=left xhi=right ylo=bottom yhi=bottom",
            "initialize boron conc=1e16 orient=100", "",
            "# Channel / Vt adjust implant",
            "implant boron dose={{vt_dose=1e12}} energy=25 pearson",
            "diffuse time=15 temp=950", "",
            "# Gate oxide and polysilicon gate",
            "diffuse time={{gox_min=20}} temp=950 dryo2",
            "deposit poly thick=0.25 divisions=6",
            "implant phosphorus dose=5e15 energy=40 pearson",
            "diffuse time=20 temp=900",
            "structure outfile=final.str",
        ]) + "\n"
    if not masks and template == "1d_diode":
        return "\n".join([
            f"#| # {title}",
            "#| 1D P-N junction diode flow (doping calibration + forward/reverse diode I-V).",
            "", "option quiet", "",
            "line x loc=0.0 spac=0.5 tag=left",
            "line x loc=1.0 spac=0.5 tag=right",
            "line y loc=0.0 spac=0.01 tag=top",
            "line y loc=0.5 spac=0.02",
            "line y loc=2.0 spac=0.1",
            "line y loc=5.0 spac=0.5 tag=bottom",
            "region silicon xlo=left xhi=right ylo=top yhi=bottom",
            "boundary exposed xlo=left xhi=right ylo=top yhi=top",
            "boundary backside xlo=left xhi=right ylo=bottom yhi=bottom",
            "initialize phosphorus conc=1e16 orient=100", "",
            "# P+ anode implant and drive-in",
            "implant boron dose={{dose=3e15}} energy=25 pearson",
            "diffuse time={{anneal_min=30}} temp=950",
            "structure outfile=final.str",
        ]) + "\n"
    if not masks and template == "1d_bjt":
        return "\n".join([
            f"#| # {title}",
            "#| 1D vertical NPN BJT flow (emitter at top, internal base, collector at backside).",
            "", "option quiet", "",
            "line x loc=0.0 spac=0.25 tag=left",
            "line x loc=1.0 spac=0.25 tag=right",
            "line y loc=0.0 spac=0.01 tag=top",
            "line y loc=0.6 spac=0.02",
            "line y loc=2.0 spac=0.1",
            "line y loc=5.0 spac=0.5 tag=bottom",
            "region silicon xlo=left xhi=right ylo=top yhi=bottom",
            "boundary exposed xlo=left xhi=right ylo=top yhi=top",
            "boundary backside xlo=left xhi=right ylo=bottom yhi=bottom",
            "initialize phosphorus conc=1e16 orient=100", "",
            "# Base implant and drive-in",
            "implant boron dose={{base_dose=3e13}} energy=40 pearson",
            "diffuse time=30 temp=1000", "",
            "# Emitter implant and activation anneal",
            "implant arsenic dose={{emit_dose=5e15}} energy=40 pearson",
            "diffuse time=15 temp=950",
            "structure outfile=final.str",
        ]) + "\n"
    lines = [f"#| # {title}", f"#| Process flow of the {title} project."]
    if masks:
        lines += [f"#| Masks come from `layout/{gds_name}`; each device in `layout/devices.json` is a GDS cell "
                  "and a cut line, and runs as its own case.", "",
                  "option quiet", "",
                  f"# Mask layers drawn in {gds_name} (GDS layer/datatype). Rename them as you like, and add",
                  "# edge.spac=<um> to the layers whose edges need X mesh lines (active area, gate).",
                  *(f"mask name={name} gds={layer}/{datatype}" for (layer, datatype), name in masks.items()),
                  "# X mesh from the device's cut: tagged lines left and right at its ends, plus mask edge lines.",
                  "maskgrid spac=0.1"]
    else:
        lines += ["", "option quiet", "",
                  "line x loc=0.0 spac=0.1 tag=left",
                  "line x loc=1.0 spac=0.05",
                  "line x loc=2.0 spac=0.05",
                  "line x loc=3.0 spac=0.1 tag=right"]
    lines += ["line y loc=0.0 spac=0.02 tag=top",
              "line y loc=1.0 spac=0.1",
              "line y loc=10.0 spac=1.0 tag=bottom",
              "region silicon xlo=left xhi=right ylo=top yhi=bottom",
              "boundary exposed xlo=left xhi=right ylo=top yhi=top",
              "boundary backside xlo=left xhi=right ylo=bottom yhi=bottom",
              "initialize boron conc=1e15 orient=100", "",
              "diffuse time=10 temp=900 dryo2", ""]
    if masks:
        first = next(iter(masks.values()))
        lines += [f"# Example mask step: implant phosphorus where {first} is drawn.",
                  "deposit photoresist thick=2.0 divisions=5",
                  f"etch photoresist mask={first}",
                  "implant phosphorus dose=1e15 energy=50 pearson",
                  "etch photoresist all"]
    else:
        lines += ["deposit photoresist thick=2.0 divisions=5",
                  "etch photoresist start x=1.0 y=-3.0",
                  "etch continue x=2.0 y=-3.0",
                  "etch continue x=2.0 y=0.5",
                  "etch done x=1.0 y=0.5",
                  "implant phosphorus dose=1e15 energy=50 pearson",
                  "etch photoresist all"]
    lines += ["diffuse time=60 temp=1000", "structure outfile=final.str"]
    return "\n".join(lines) + "\n"


def nmos_deck(title: str, gds_name: str) -> str:
    """The process of the drawn starter layout: an NMOS transistor that runs in about a minute."""
    import gds_edit

    mesh = {"ACTIVE": " edge.spac=0.1", "POLY": " edge.spac=0.02 halo=0.2 halo.spac=0.05", "CONTACT": " edge.spac=0.1"}
    masks = [f"mask name={name} gds={layer}/{datatype}{mesh.get(name, '')}"
             for name, (layer, datatype) in gds_edit.STARTER_LAYERS.items()]
    return "\n".join([
        f"#| # {title}",
        f"#| NMOS transistor drawn in `layout/{gds_name}`. Its devices are the transistor (a 2D cut), the gate",
        "#| capacitor and the drain junction (1D points). A starting point to change, not a calibrated process.",
        "", "option quiet",
        "# Simple diffusion model and at most 4000 mesh points: fast. For final results use a model set",
        "# (Wizards) and a finer mesh.",
        "method fermi vertical grid.oxide=0.02 max.points=4000", "",
        "# Mask layers (GDS layer/datatype); edge.spac and halo put X mesh lines at the drawn edges",
        *masks,
        "maskgrid spac=0.4",
        "line y loc=0.0 spac=0.01 tag=top",
        "line y loc=0.3 spac=0.04",
        "line y loc=1.0 spac=0.25",
        "line y loc=5.0 spac=1.0 tag=bottom",
        "region silicon xlo=left xhi=right ylo=top yhi=bottom",
        "boundary exposed xlo=left xhi=right ylo=top yhi=top",
        "boundary backside xlo=left xhi=right ylo=bottom yhi=bottom",
        "initialize boron conc=5e16 orient=100", "",
        '#%% cell id=field title="Field oxide, open over ACTIVE"',
        "deposit oxide thick=0.3 divisions=3",
        "etch oxide mask=ACTIVE", "",
        '#%% cell id=gate_oxide title="Threshold implant and gate oxide"',
        "implant boron dose={{vt_dose=1e12}} energy=25 pearson",
        "diffuse time={{gox_min=20}} temp=950 dryo2", "",
        '#%% cell id=gate title="Poly gate"',
        "deposit poly thick=0.25 divisions=6",
        "etch poly mask=POLY invert", "",
        '#%% cell id=source_drain title="Source, drain and gate implant, anneal"',
        "deposit photoresist thick=1.0 divisions=3",
        "etch photoresist mask=NSD",
        "implant arsenic dose=5e15 energy=80 pearson",
        "etch photoresist all",
        "diffuse time=30 temp=950", "",
        '#%% cell id=contacts title="Contacts"',
        "deposit photoresist thick=1.0 divisions=3",
        "etch photoresist mask=CONTACT",
        "etch oxide dry thick=0.05",
        "etch photoresist all",
        "deposit aluminum thick=0.3 divisions=2",
        "etch aluminum mask=CONTACT invert",
        "structure outfile=final.str",
    ]) + "\n"


def create_project(folder: Path, gds: Path | None = None, lyp: Path | None = None, *, template: str = "layout") -> Path:
    """Create the project folder and return its process deck. Refuses an existing, non-empty folder.

    lyp: the KLayout layer file that names the layers of `gds`; without it, the one beside the GDS file
    with the same name, when there is one."""
    folder = Path(folder)
    if not NAME.fullmatch(folder.name):
        raise ValueError("Use letters, digits, '_', '-' or '.' in the project name (no spaces).")
    if folder.exists() and (not folder.is_dir() or any(folder.iterdir())):
        raise ValueError(f"{folder} already exists and is not empty.")
    if gds is None and lyp is not None:
        raise ValueError("A layer file needs its GDS file.")
    if gds is None and template == "layout":
        return _drawn_project(folder)
    masks = None
    if gds is not None:
        gds = Path(gds)
        if not gds.is_file():
            raise ValueError(f"GDS file not found: {gds}")
        if lyp is None:
            lyp = gds.with_suffix(".lyp")
            names = lyp_names(lyp) if lyp.is_file() else None
        else:
            lyp = Path(lyp)
            if not lyp.is_file():
                raise ValueError(f"Layer file not found: {lyp}")
            names = lyp_names(lyp)
            if not names:
                raise ValueError(f"{lyp.name} names no layers: choose a KLayout layer properties file (.lyp).")
        pairs = gds_layers(gds)
        if not pairs:
            raise ValueError(f"{gds.name} has no polygons or paths on any layer.")
        masks = mask_names(pairs, names)
    (folder / device_deck.FOLDER).mkdir(parents=True, exist_ok=True)
    if gds is not None:
        layout = folder / LAYOUT
        layout.mkdir()
        shutil.copy2(gds, layout / gds.name)
        if lyp.is_file():
            shutil.copy2(lyp, (layout / gds.name).with_suffix(".lyp"))
        (layout / DEVICES).write_text(json.dumps({"gds": gds.name, "devices": {}}, indent=2) + "\n",
                                      encoding="utf-8")
    deck = folder / DECK
    deck.write_text(starter_deck(folder.name, masks, gds.name if gds else "", template=template), encoding="utf-8")
    if gds is None and template in {"1d_moscap", "1d_diode", "1d_bjt"}:
        import genius_specs
        kind_map = {"1d_moscap": "cap", "1d_diode": "diode", "1d_bjt": "npn"}
        (folder / device_deck.FOLDER / "device.inp").write_text(
            genius_specs.starter(folder.name, kind_map[template], [], dim=1), encoding="utf-8"
        )
    return deck


def _drawn_project(folder: Path) -> Path:
    """A project without a GDS file of its own: the starter layout, its devices, process and Genius files."""
    import gds_edit
    import genius_specs

    layout, deck = folder / LAYOUT, folder / DECK
    drawn = layout / f"{folder.name}.gds"
    text = nmos_deck(folder.name, drawn.name)
    gds_edit.new_layout(drawn, starter=True)
    devices = layout / DEVICES
    devices.write_text(json.dumps({"gds": drawn.name, "default_devices": list(gds_edit.STARTER_DEVICES),
                                   "devices": gds_edit.STARTER_DEVICES}, indent=2) + "\n", encoding="utf-8")
    deck.write_text(text, encoding="utf-8")
    for device in gds_edit.STARTER_DEVICES:
        genius_specs.create_file(deck, devices, device, deck_text=text, n_on_p=True, quick=True)
    return deck


def example_entries(examples: Path, *, supported_only: bool = False) -> list[dict]:
    """The shipped example flows, in the order of decks/examples.json: supported first,
    then unsupported. Each entry has ``deck``, ``supported``, and optional ``reason``."""
    examples = Path(examples)
    manifest = examples / "examples.json"
    entries: list[dict] = []
    if manifest.is_file():
        data = json.loads(manifest.read_text(encoding="utf-8"))
        if "supported" in data or "unsupported" in data:
            reasons = data.get("unsupported_reasons") or {}
            for flow in data.get("supported", []):
                entries.append({"deck": examples / flow / DECK, "supported": True, "reason": None})
            if not supported_only:
                for flow in data.get("unsupported", []):
                    entries.append({"deck": examples / flow / DECK, "supported": False,
                                    "reason": reasons.get(flow)})
        else:
            for flow in data.get("examples", []):
                entries.append({"deck": examples / flow / DECK, "supported": True, "reason": None})
    else:
        for path in sorted(examples.glob(f"*/{DECK}")):
            entries.append({"deck": path, "supported": True, "reason": None})
    return [e for e in entries if e["deck"].is_file() and (e["deck"].parent / device_deck.FOLDER).is_dir()]


def example_projects(examples: Path, *, supported_only: bool = False) -> list[Path]:
    """The shipped example flows, in the order of decks/examples.json: decks/<flow>/process.in with
    per-device Genius files in genius/. Without the list, every such folder."""
    return [entry["deck"] for entry in example_entries(examples, supported_only=supported_only)]


def project_title(path: Path) -> str:
    """The deck's report title (its first `#| # ` line), else its folder name."""
    path = Path(path)
    try:
        with path.open(encoding="utf-8") as stream:
            return next((line[4:].strip() for line in stream if line.startswith("#| # ")), path.parent.name)
    except OSError:
        return path.parent.name


def new_example_copy(source_project: Path, projects_root: Path) -> Path:
    """Copy a shipped example into ``projects_root`` under the next free name (``name_2``, ...),
    beside the copy the user already has; gives its deck."""
    source_project, projects_root = Path(source_project), Path(projects_root)
    number = 2
    while (projects_root / f"{source_project.name}_{number}").exists():
        number += 1
    dest = projects_root / f"{source_project.name}_{number}"
    projects_root.mkdir(parents=True, exist_ok=True)
    shutil.copytree(source_project, dest, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "results", "variants", "runs"))
    return dest / DECK


def ensure_example_project(source_project: Path, projects_root: Path) -> tuple[Path, bool]:
    """Ensure a writable working copy of a shipped example exists in ``projects_root``.

    Never overwrites an existing project folder so user edits and outputs persist across
    reinstalls and version upgrades. Returns ``(process_deck_path, copied)``.
    """
    source_project = Path(source_project)
    projects_root = Path(projects_root)
    dest = projects_root / source_project.name
    if dest.exists():
        deck = dest / DECK
        if deck.is_file():
            return deck, False
        if any(dest.iterdir()):
            raise ValueError(f"{dest} already exists and has no {DECK}.")
    projects_root.mkdir(parents=True, exist_ok=True)
    shutil.copytree(
        source_project,
        dest,
        dirs_exist_ok=True,
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "results", "variants", "runs"),
    )
    return dest / DECK, True
