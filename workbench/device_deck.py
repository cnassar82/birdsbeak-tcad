"""Per-device Genius input files: the electrical tests a mask-deck device runs on its process structure.

A device of the layout's devices.json runs `genius/<device>.inp` beside the process deck, or the file its
entry names (`"genius": "nmos.inp"`, so devices can share one). A device without a file stops after the
process. The file is Genius input. Two workbench cards stand in for what depends on the mesh the process
makes, and `test` cards write the standard measurements:

    physics mobility=IALM qf=1e10 vandort=on        BOUNDARY / PMI / MODEL for every interface and region
            dit=1e12 adds interface traps (cm-2 eV-1, uniform over the gap) on every Si/insulator interface
            nint=3e11 sets the interface charge that scatters the channel carriers in IALM (cm-2)
            temp=350 the ambient temperature; self_heating=lattice rth=2e4 the device heats itself (thermal.py)
    trap type=bulk charge=acceptor density=1e16 energy=0.2 sigma=1e-15     one level of traps, eV from midgap; any number
            of cards; type=interface density= in cm-2; shape=tail density=1e14 width=0.05 a tail from the band edge, per eV
    CONTACT Type=GateContact ID=gate WorkFunction=5.29   placed on the conductor under GDS label "gate";
            Label=<label> names another label, Label=backside the wafer backside; Material= picks a conductor;
            Label=a+b wires the conductors under several labels to one electrode (Kelvin force and sense)
    METHOD Type=DDML1 NS=Basic LS=MUMPS MaxIteration=80
    test transfer vds=0.05 vds.high=3.3 vgs.stop=3.3 criterion=1e-7
    test cv vg.start=-3 vg.stop=3 freq=1e6           quasi-static C-V, with freq= also the curve at that frequency
    test ac vgs=1.5 vds=1.5                          Y- and S-parameters against frequency, capacitances, fT, fmax
    test transfer ... temps=250,300,350              the test at each temperature, VT(T), Ioff(T), activation energy
    test transient v.high=1.8 bias=1.8 t.rise=20p    a gate pulse: currents, delays, gate charge (time_tests.py)
    test see contact=drain bias=1.8 let=10 x=1.2     a particle strike: current spike, collected charge
    test optical contact=cathode bias=3 wavelength=0.633 intensity=1     photocurrent, quantum efficiency, light pulse
    test inverter vdd=1.8 load=1e4 cap=1e-14         resistor-loaded inverter: transfer curve, noise margins, delays
    test hysteresis vds=0.05 vgs.stop=1.8 rates=1e4,1e6,1e8     the gate up and down: window of VT (reliability.py)
    test bti vds=-0.05 vgs.stop=-1.8 vgs.stress=-2.8            negative bias stress: VT shift up to 10 years
    test hci vds=0.05 vds.high=1.8 vgs.stop=1.8 vds.stress=3 vgs.stress=1.2     hot carriers: damage, life against stress
    test tddb vgs.stress=8,9,10                      life of the gate oxide at these voltages
    SOLVE Type=DCSWEEP ...                           Genius cards after a test run within that test

The workbench writes IMPORT, the CONTACT cards, equilibrium and END, and GLOBAL and METHOD unless the file
has its own. Genius cards before the first test (MODEL, PMI, ...) go into every test's run before equilibrium.
Biases are written in the device's own polarity: a PMOS file has negative voltages.
"""

from __future__ import annotations

from dataclasses import dataclass, field, fields, replace
import json
from pathlib import Path
import re

from contact_export import CONDUCTORS, MOBILITY_MODELS, TAT_MODELS, DeviceModels, TrapCard
from electrical import MEASUREMENTS
import reliability
import thermal
import time_tests

FOLDER = "genius"
COMMENT = re.compile(r"""("[^"]*"|'[^']*')|#.*$""")
TOKEN = re.compile(r"""[^\s=]+\s*=\s*(?:"[^"]*"|'[^']*'|\S+)|\S+""")
KINDS = {"transfer": MEASUREMENTS[1], "output": MEASUREMENTS[0], "bvdss": MEASUREMENTS[2], "cv": MEASUREMENTS[3],
         "gummel": MEASUREMENTS[4], "icvce": MEASUREMENTS[5], "diode": MEASUREMENTS[6], "ac": MEASUREMENTS[7],
         "transient": time_tests.TRANSIENT, "see": time_tests.SEE, "optical": time_tests.OPTICAL,
         "inverter": time_tests.INVERTER, "hysteresis": reliability.HYSTERESIS, "bti": reliability.BTI,
         "hci": reliability.HCI, "tddb": reliability.TDDB, "custom": "custom"}
CUSTOM = "custom"
# test card keyword -> measurement_cards field, per test
KEYS = {
    "transfer": {"drain": "drain", "gate": "gate", "source": "source", "body": "body", "prefix": "prefix",
                 "vds": "drain_bias", "vds.high": "drain_bias_high", "vgs.start": "start", "vgs.stop": "stop",
                 "vgs.step": "sweep_step", "ramp": "ramp_step", "criterion": "criterion", "vbs": "body_biases",
                 "phi_b": "phi_b", "temps": "temperatures"},
    "output": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "prefix", "vgs": "levels",
               "vds.stop": "stop", "vds.step": "sweep_step", "ramp": "ramp_step"},
    "bvdss": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "prefix", "vds.stop": "stop",
              "vds.step": "sweep_step", "criterion": "criterion", "impact": "impact", "region": "region"},
    "cv": {"gate": "gate", "body": "body", "prefix": "prefix", "vg.start": "start", "vg.stop": "stop",
           "vg.step": "sweep_step", "x_center": "x_center", "half_width": "half_width", "freq": "frequency"},
    "ac": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "prefix", "vgs": "gate_bias", "vds": "drain_bias",
           "f.start": "f_start", "f.stop": "f_stop", "f.decade": "per_decade", "z0": "z0", "width": "width",
           "ramp": "ramp_step"},
    "gummel": {"emitter": "emitter", "base": "base", "collector": "collector", "prefix": "prefix",
               "vce": "collector_bias", "vbe.start": "start", "vbe.stop": "stop", "vbe.step": "sweep_step",
               "ramp": "ramp_step"},
    "icvce": {"emitter": "emitter", "base": "base", "collector": "collector", "prefix": "prefix", "ib": "levels",
              "vce.stop": "stop", "vce.step": "sweep_step"},
    "diode": {"anode": "anode", "cathode": "cathode", "prefix": "prefix", "v.forward": "v_forward",
              "v.reverse": "v_reverse", "v.step": "sweep_step", "reverse.step": "reverse_step",
              "criterion": "criterion", "rev.criterion": "rev_criterion", "impact": "impact", "region": "region",
              "temps": "temperatures"},
    "transient": {"contact": "contact", "sense": "sense", "prefix": "prefix", "v.low": "v_low", "v.high": "v_high",
                  "bias": "bias", "t.delay": "t_delay", "t.rise": "t_rise", "t.hold": "t_hold", "t.fall": "t_fall",
                  "t.stop": "t_stop", "dt.max": "dt_max", "ramp": "ramp_step"},
    "see": {"contact": "contact", "gate": "gate", "prefix": "prefix", "bias": "bias", "vgs": "gate_bias", "let": "let",
            "x": "x", "y": "y", "z": "z", "angle": "angle", "radius": "radius", "t.char": "t_char", "t.peak": "t_peak",
            "t.stop": "t_stop", "dt.max": "dt_max", "ramp": "ramp_step"},
    "optical": {"contact": "contact", "prefix": "prefix", "bias": "bias", "wavelength": "wavelength", "intensity": "intensity",
                "t.on": "t_on", "t.edge": "t_edge", "t.stop": "t_stop", "dt.max": "dt_max", "ramp": "ramp_step"},
    "inverter": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "prefix", "vdd": "vdd", "load": "load",
                 "cap": "cap", "vin.step": "sweep_step", "t.edge": "t_edge", "t.hold": "t_hold", "dt.max": "dt_max"},
    "hysteresis": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "prefix", "vds": "drain_bias", "vgs.start": "start",
                   "vgs.stop": "stop", "vgs.step": "sweep_step", "rates": "rates", "criterion": "criterion", "ramp": "ramp_step",
                   "temps": "temperatures"},
    "bti": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "prefix", "vds": "drain_bias", "vgs.start": "start",
            "vgs.stop": "stop", "vgs.step": "sweep_step", "vgs.stress": "gate_stress", "times": "times", "limit": "limit",
            "criterion": "criterion", "nf": "nf", "nf.time": "nf_time", "nf.ea": "nf_ea", "nit": "nit", "nit.time": "nit_time",
            "nit.ea": "nit_ea", "field.power": "field_power", "nf.field": "nf_field", "nit.field": "nit_field", "nit.tox": "nit_tox",
            "ramp": "ramp_step", "temps": "temperatures"},
    "hci": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "prefix", "vds": "drain_bias", "vds.high": "drain_bias_high",
            "vgs.start": "start", "vgs.stop": "stop", "vgs.step": "sweep_step", "vds.stress": "drain_stress",
            "vgs.stress": "gate_stress", "vgs.supply": "gate_supply", "times": "times", "limit": "limit", "criterion": "criterion",
            "rate": "rate", "power": "power", "lambda": "free_path", "reach": "reach", "relax": "relax", "energy": "energy", "max": "most",
            "measured": "measured_loss", "measured.time": "measured_time", "ramp": "ramp_step"},
    "tddb": {"gate": "gate", "prefix": "prefix", "vgs.stress": "levels", "width": "width", "area": "area", "weibull": "slope",
             "ppm": "share", "law.e": "law_e", "law.1e": "law_1e", "law.area": "law_area", "ramp": "ramp_step", "temps": "temperatures"},
    "custom": {"prefix": "prefix"},
}
DEFAULTS = {
    "transfer": {"drain": "drain", "gate": "gate", "source": "source", "body": "", "prefix": "transfer", "start": "0",
                 "sweep_step": "0.05", "ramp_step": "0.1", "criterion": "", "drain_bias_high": "",
                 "body_biases": "", "phi_b": "", "temperatures": ""},
    "output": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "output", "sweep_step": "0.1",
               "ramp_step": "0.1"},
    "bvdss": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "bvdss", "sweep_step": "0.1",
              "criterion": "2.5e-4", "impact": "Existing model", "region": "Silicon"},
    "cv": {"gate": "gate", "body": "body", "prefix": "cv", "sweep_step": "0.1", "x_center": "", "half_width": "0.2",
           "frequency": ""},
    "ac": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "ac", "f_start": "1e6", "f_stop": "1e12",
           "per_decade": "5", "z0": "50", "width": "100", "ramp_step": "0.1"},
    "gummel": {"emitter": "emitter", "base": "base", "collector": "collector", "prefix": "gummel", "start": "0",
               "sweep_step": "0.02", "ramp_step": "0.1"},
    "icvce": {"emitter": "emitter", "base": "base", "collector": "collector", "prefix": "icvce", "sweep_step": "0.1"},
    "diode": {"anode": "anode", "cathode": "cathode", "prefix": "diode", "v_forward": "1.2", "v_reverse": "-5",
              "sweep_step": "0.05", "reverse_step": "0.2", "criterion": "1e-5", "rev_criterion": "2.5e-4",
              "impact": "Existing model", "region": "Silicon", "temperatures": ""},
    "transient": {"contact": "gate", "sense": "drain", "prefix": "transient", "v_low": "0", "bias": "", "t_delay": "",
                  "t_rise": "2e-11", "t_hold": "2e-10", "t_fall": "2e-11", "t_stop": "", "dt_max": "", "ramp_step": "0.1"},
    "see": {"contact": "drain", "gate": "gate", "prefix": "see", "gate_bias": "", "x": "", "y": "", "z": "", "angle": "",
            "radius": "0.05", "t_char": "2e-12", "t_peak": "", "t_stop": "1e-9", "dt_max": "", "ramp_step": "0.1"},
    "optical": {"contact": "cathode", "prefix": "optical", "wavelength": "0.633", "intensity": "1", "t_on": "1e-9",
                "t_edge": "", "t_stop": "", "dt_max": "", "ramp_step": "0.1"},
    "inverter": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "inverter", "cap": "", "sweep_step": "0.05",
                 "t_edge": "2e-11", "t_hold": "", "dt_max": ""},
    "hysteresis": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "hysteresis", "start": "0", "sweep_step": "0.02",
                   "criterion": "1e-7", "ramp_step": "0.1", "temperatures": ""},
    "bti": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "bti", "start": "0", "sweep_step": "0.05",
            "times": "1, 100, 1e4, 1e6", "limit": "0.05", "criterion": "1e-7", "nf": "", "nf_time": "", "nf_ea": "", "nit": "",
            "nit_time": "", "nit_ea": "", "field_power": "", "nf_field": "", "nit_field": "", "nit_tox": "", "ramp_step": "0.1", "temperatures": ""},
    "hci": {"drain": "drain", "gate": "gate", "source": "source", "prefix": "hci", "start": "0", "sweep_step": "0.05",
            "times": "1, 100, 1e4, 1e6", "limit": "10", "criterion": "1e-7", "gate_supply": "", "rate": "", "power": "", "free_path": "",
            "reach": "", "relax": "", "energy": "", "most": "", "measured_loss": "", "measured_time": "", "ramp_step": "0.1"},
    "tddb": {"gate": "gate", "prefix": "tddb", "width": "1", "area": "", "slope": "2", "share": "100", "law_e": "", "law_1e": "",
             "law_area": "", "ramp_step": "0.2", "temperatures": ""},
    "custom": {"prefix": "custom"},
}
REQUIRED = {"transfer": ("vds", "vgs.stop"), "output": ("vgs", "vds.stop"), "bvdss": ("vds.stop",),
            "cv": ("vg.start", "vg.stop"), "gummel": ("vce", "vbe.stop"), "icvce": ("ib", "vce.stop"),
            "diode": (), "ac": ("vgs", "vds"), "transient": ("v.high",), "see": ("bias", "let"), "optical": ("bias",),
            "inverter": ("vdd", "load"), "hysteresis": ("vds", "vgs.stop", "rates"), "bti": ("vds", "vgs.stop", "vgs.stress"),
            "hci": ("vds", "vds.high", "vgs.stop", "vds.stress", "vgs.stress"), "tddb": ("vgs.stress",), "custom": ("prefix",)}
IMPACT = {"local": "Local", "existing": "Existing model"}
MATERIALS = {"poly": 4, "polysilicon": 4, "aluminum": 6, "aluminium": 6, "al": 6, "titanium": 9, "ti": 9,
             "tisi2": 10, "silicide": 10, "molybdenum": 11, "mo": 11,
             "cobalt": 12, "co": 12, "cosi2": 13, "cosi": 17,
             "nickel": 14, "ni": 14, "nisi": 15, "nisi2": 16}
CONTACT_TYPES = {"gatecontact": "gate", "ohmiccontact": "ohmic", "schottkycontact": "schottky"}
SUPPLIED = {"import", "end"}   # the workbench writes these
ENV_LINE = re.compile(r"^\s*#\s*@env\s")


@dataclass
class DeviceDeck:
    path: str
    models: DeviceModels
    contacts: list = field(default_factory=list)      # contact-map items (implant_study.resolve_contacts)
    options: list = field(default_factory=list)       # Genius cards before the first test
    global_card: str | None = None
    method_card: str | None = None
    tests: list = field(default_factory=list)         # {"kind", "values", "cards": [Genius cards after it]}

    @property
    def contact_map(self):
        return {"version": 1, "contacts": self.contacts}


def device_file(process: Path, layout: Path | None, device: str | None) -> Path | None:
    """The Genius file a device runs, or None (process only).

    For an unmasked deck (layout is None, or device is None), looks for genius/device.inp (or
    genius/<deck stem>.inp if present)."""
    folder = Path(process).parent / FOLDER
    if layout is None or not device:
        for candidate in (folder / "device.inp", folder / f"{Path(process).stem}.inp"):
            if candidate.is_file():
                return candidate
        return None
    entry = {}
    try:
        entry = json.loads(Path(layout).read_text(encoding="utf-8"))["devices"].get(device) or {}
    except (OSError, ValueError, KeyError, AttributeError):
        entry = {}
    named = entry.get("genius") if isinstance(entry.get("genius"), str) else None
    path = folder / (named or f"{device}.inp")
    if named and not path.is_file():
        raise ValueError(f"Device {device}: its Genius file {path} does not exist.")
    return path if path.is_file() else None


def is_device_file(path: Path | None) -> bool:
    return path is not None and path.parent.name == FOLDER and path.suffix.lower() == ".inp"


def process_deck(device_path: Path) -> Path:
    """The mask process deck a device file belongs to: the one .in beside its genius folder that has mask cards."""
    from runner import uses_masks
    candidates = [path for path in sorted(device_path.parent.parent.glob("*.in"))
                  if uses_masks(path.read_text(encoding="utf-8", errors="replace"))]
    if len(candidates) != 1:
        raise ValueError(f"Put one mask process deck (.in) beside {device_path.parent} "
                         f"(found {len(candidates)}).")
    return candidates[0]


def users(process: Path, layout: Path, path: Path) -> list[str]:
    """The devices of the layout that run this Genius file."""
    import maskdeck
    names = list(maskdeck.read_devices(layout)[1])
    return [name for name in names if (found := device_file(process, layout, name)) and found.resolve() == path.resolve()]


def tokens(card: str) -> tuple[str, dict[str, str]]:
    words = TOKEN.findall(card)
    params = {}
    for word in words[1:]:
        key, sep, value = word.partition("=")
        params[key.strip()] = value.strip().strip("'\"") if sep else ""
    return words[0], params


def flag(value: str, name: str) -> bool:
    text = value.casefold()
    if text in {"", "on", "true", "t", "yes", "1"}:
        return True
    if text in {"off", "false", "f", "no", "0"}:
        return False
    raise ValueError(f"{name}= takes on or off.")


def physics(params: dict[str, str], line: int) -> DeviceModels:
    names = {item.name: item.type for item in fields(DeviceModels) if item.name != "traps"}
    values = {}
    for key, value in params.items():
        name = key.casefold()
        if name not in names:
            raise ValueError(f"Line {line}: physics has no {key}= (use {', '.join(names)}).")
        if name == "mobility":
            match = [model for model in MOBILITY_MODELS if model.casefold() == value.casefold()
                     or (value.casefold() == "default" and model == "Genius default")]
            if not match:
                raise ValueError(f"Line {line}: mobility= is one of {', '.join(MOBILITY_MODELS)}.")
            values[name] = match[0]
        elif name in {"bbt", "bbt_constants", "gate_tunneling", "self_heating"}:
            values[name] = value.casefold()
        elif name == "tat":
            values[name] = value.casefold() if value.casefold() in TAT_MODELS else "hurkx" if flag(value, name) else "off"     # on: hurkx
        elif name == "quantum":
            values[name] = value.casefold() if value.casefold() in ("holes", "both") else "on" if flag(value, name) else "off"
        elif names[name] in {"bool", bool}:   # annotations may be strings (from __future__ import annotations)
            values[name] = flag(value, name)
        else:
            try:
                values[name] = float(value)
            except ValueError:
                raise ValueError(f"Line {line}: {key}= needs a number.") from None
    try:
        return DeviceModels.from_dict(values)
    except ValueError as error:
        raise ValueError(f"Line {line}: {error}") from None


def trap(params: dict[str, str], line: int) -> TrapCard:
    """A `trap` card."""
    names = {item.name.replace("_", ""): item.name for item in fields(TrapCard)}
    values = {}
    for key, value in params.items():
        name = names.get(key.casefold().replace("_", "").replace(".", ""))
        if name is None:
            raise ValueError(f"Line {line}: trap has no {key}= (use {', '.join(names)}).")
        if name in ("type", "charge", "shape"):
            values[name] = value.casefold()
            continue
        try:
            values[name] = float(value)
        except ValueError:
            raise ValueError(f"Line {line}: {key}= needs a number.") from None
    card = TrapCard(**values)
    try:
        card.check()
    except ValueError as error:
        raise ValueError(f"Line {line}: {error}") from None
    return card


def contact(params: dict[str, str], line: int) -> dict:
    known = {key.casefold(): value for key, value in params.items()}
    unknown = set(known) - {"type", "id", "workfunction", "label", "material", "depth", "y", "side"}
    if unknown:
        raise ValueError(f"Line {line}: CONTACT here takes Type, ID, WorkFunction, Label, Material, Depth, Y and Side "
                         f"(not {', '.join(sorted(unknown))}); contact resistance is physics contact_res=.")
    kind = CONTACT_TYPES.get(known.get("type", "").casefold())
    if kind is None:
        raise ValueError(f"Line {line}: CONTACT Type= is GateContact, OhmicContact or SchottkyContact.")
    name = known.get("id", "")
    if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.:-]*", name):
        raise ValueError(f"Line {line}: CONTACT needs an ID= electrode name.")
    item = {"name": name, "kind": kind}
    try:
        item["work_function"] = float(known.get("workfunction", "0"))
    except ValueError:
        raise ValueError(f"Line {line}: WorkFunction= needs a number (eV).") from None
    if kind in {"gate", "schottky"} and not 2.0 <= item["work_function"] <= 7.0:
        what = "GateContact" if kind == "gate" else "SchottkyContact"
        raise ValueError(f"Line {line}: a {what} needs WorkFunction= in eV (2-7).")
    label = known.get("label", name)
    label_lc = label.casefold()
    if label_lc == "backside":
        item["target"] = "backside"
        return item
    if label_lc in {"top", "topside"}:
        item["target"] = "top"
        item["material"] = None
        if "material" in known:
            material = known["material"].casefold()
            number = MATERIALS.get(material) or (int(material) if material.isdigit() else None)
            if number not in CONDUCTORS:
                raise ValueError(f"Line {line}: Material= is poly, aluminum, titanium, tisi2, molybdenum, cobalt, cosi, cosi2, nickel, nisi or nisi2.")
            item["material"] = number
        return item
    if label_lc == "internal":
        if kind != "ohmic":
            raise ValueError(f"Line {line}: Label=internal requires Type=OhmicContact.")
        item["target"] = "internal"
        if "depth" in known and "y" in known:
            raise ValueError(f"Line {line}: use either Depth= (below silicon surface) or Y=, not both.")
        if "depth" in known:
            try:
                val = float(known["depth"])
            except ValueError:
                raise ValueError(f"Line {line}: Depth= needs a number in µm.") from None
            if val < 0:
                raise ValueError(f"Line {line}: Depth= must be non-negative (µm below silicon surface).")
            item["depth"] = val
        if "y" in known:
            try:
                item["y"] = float(known["y"])
            except ValueError:
                raise ValueError(f"Line {line}: Y= needs a number in µm.") from None
        side = known.get("side", "both").casefold()
        if side not in {"both", "left", "right"}:
            raise ValueError(f"Line {line}: Side= is both, left or right.")
        item["side"] = side
        return item
    if any(k in known for k in ("depth", "y", "side")):
        raise ValueError(f"Line {line}: Depth=, Y= and Side= are used with Label=internal.")
    if any(not part for part in label.split("+")):
        raise ValueError(f"Line {line}: Label= is a GDS label, top, backside, internal, or labels joined by +.")
    item.update(target="region", label=label, material=None)   # None: any conductor under the label
    if "material" in known:
        material = known["material"].casefold()
        number = MATERIALS.get(material) or (int(material) if material.isdigit() else None)
        if number not in CONDUCTORS:
            raise ValueError(f"Line {line}: Material= is poly, aluminum, titanium, tisi2, molybdenum, cobalt, cosi, cosi2, nickel, nisi or nisi2.")
        item["material"] = number
    return item


def test(params: dict[str, str], line: int) -> dict:
    if not params:
        raise ValueError(f"Line {line}: write `test {'|'.join(KINDS)} key=value ...`.")
    name = next(iter(params))
    if params[name] != "" or name.casefold() not in KINDS:
        raise ValueError(f"Line {line}: the test kind is one of {', '.join(KINDS)}.")
    name = name.casefold()
    keys = KEYS[name]
    given = {key.casefold(): value for key, value in list(params.items())[1:]}
    unknown = set(given) - set(keys)
    if unknown:
        raise ValueError(f"Line {line}: test {name} takes {', '.join(keys)} (not {', '.join(sorted(unknown))}).")
    missing = [key for key in REQUIRED[name] if not given.get(key)]
    if missing:
        raise ValueError(f"Line {line}: test {name} needs {', '.join(key + '=' for key in missing)}.")
    values = dict(DEFAULTS[name])
    for key, value in given.items():
        if keys[key] == "impact":
            value = IMPACT.get(value.casefold().removesuffix(" model"))
            if value is None:
                raise ValueError(f"Line {line}: impact= is {' or '.join(IMPACT)}.")
        if key == "freq" and value.casefold() in {"quasi-static", "quasistatic", "static"}:
            value = ""
        values[keys[key]] = value
    return {"kind": KINDS[name], "values": values, "cards": [], "line": line}


def test_card(kind: str, values: dict[str, str]) -> str:
    """The `test` card for an electrical-wizard measurement (its fields as measurement_cards takes them)."""
    name = next(key for key, value in KINDS.items() if value == kind)
    words = [f"test {name}"]
    for key, field_name in KEYS[name].items():
        value = (values.get(field_name) or "").strip()
        if not value or value == DEFAULTS[name].get(field_name):
            continue
        if field_name == "impact":
            value = next((short for short, long in IMPACT.items() if long == value), value)
        words.append(f"{key}={','.join(value.replace(',', ' ').split())}")
    return " ".join(words)


def parse(text: str, path: str = "") -> DeviceDeck:
    """Read a device file whose {{factor}} values are already filled in."""
    deck = DeviceDeck(str(path), DeviceModels())
    seen_physics, traps = False, []
    for line, raw in enumerate(text.splitlines(), 1):
        if ENV_LINE.match(raw):   # a Genius environment switch (runner.deck_environment) applies to every run
            deck.options.append(raw.strip())
            continue
        card = COMMENT.sub(lambda match: match[1] or "", raw).strip()
        if not card:
            continue
        word, params = tokens(card)
        command = word.casefold()
        if command == "physics":
            if seen_physics:
                raise ValueError(f"Line {line}: write one physics card.")
            deck.models, seen_physics = physics(params, line), True
        elif command == "trap":
            if deck.tests:
                raise ValueError(f"Line {line}: put trap cards before the first test.")
            traps.append(trap(params, line))
        elif command == "contact":
            if deck.tests:
                raise ValueError(f"Line {line}: put CONTACT cards before the first test.")
            item = contact(params, line)
            if any(other["name"].casefold() == item["name"].casefold() for other in deck.contacts):
                raise ValueError(f"Line {line}: electrode {item['name']} is defined twice.")
            deck.contacts.append(item)
        elif command == "test":
            deck.tests.append(test(params, line))
        elif command in SUPPLIED:
            raise ValueError(f"Line {line}: leave out {word}; the workbench writes it.")
        elif command == "global" and not deck.tests:
            deck.global_card = raw.strip()
        elif command == "method" and not deck.tests:
            deck.method_card = raw.strip()
        elif deck.tests:
            deck.tests[-1]["cards"].append(raw.strip())
        elif command in {"solve", "export", "hook"}:
            raise ValueError(f"Line {line}: put {word} after a test card (`test custom prefix=name` for "
                             "a run of your own).")
        else:
            deck.options.append(raw.strip())
    deck.models = replace(deck.models, traps=tuple(traps))
    prefixes = []
    for item in deck.tests:
        try:
            prefixes += thermal.prefixes(item["values"])
        except ValueError as error:
            raise ValueError(f"Line {item['line']}: {error}") from None
    if len({prefix.casefold() for prefix in prefixes}) != len(prefixes):
        raise ValueError("Give each test its own prefix= (output file names).")
    if len(deck.tests) > 12:
        raise ValueError("Use at most 12 tests per device.")
    for item in deck.tests:
        if deck.models.density_gradient and (item["kind"] == MEASUREMENTS[7] or item["values"].get("frequency")):
            raise ValueError(f"Line {item['line']}: the AC solver has no quantum=on (density gradient); use vandort=on instead.")
    if deck.tests and not deck.contacts:
        raise ValueError("Add CONTACT cards for the electrodes the tests use.")
    return deck
