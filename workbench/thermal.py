"""Temperature of a device test: the ambient, self-heating and the heat path of a Genius deck, and tests at several temperatures.

    physics self_heating=lattice temp=300 rth=2e4

`self_heating=lattice` solves the lattice temperature with the device (Genius Type=DDML2), `energy` also the electron and hole
temperatures (EBML3; slow, needs small drain steps). All heat leaves through the wafer backside: `rth` (K·µm of width per W)
is the thermal resistance between the simulated backside and the ambient `temp`, so the backside warms by P·rth/W; 0 keeps it at
`temp`. The other boundaries are adiabatic, so the temperature is that of a device whose heat goes down through the wafer.

    test transfer vds=0.05 vgs.stop=1.8 temps=250,300,350,400

runs the test once per temperature and adds a report over the temperatures: VT(T), Ioff(T) and its activation energy.
"""

from __future__ import annotations

import json
from math import isfinite, log
from pathlib import Path
import re
import shutil

SELF_HEATING = ("off", "lattice", "energy")
SOLVER = {"lattice": "DDML2", "energy": "EBML3"}
HEAT_SINK = "heatsink"             # the bottom boundary of a device without a backside contact
IDEAL_RTH = 1e-3                   # K/W: "at the ambient temperature" (rth=0)
TEMPERATURES = (77.0, 800.0)
AMBIENT = 300.0
BOLTZMANN = 8.617333e-5            # eV/K
EXTERNAL = re.compile(r"\sT(?:E\w*)?\s*=\s*([\d.eE+-]+)", re.I)      # TExternal=, also shortened as Genius allows: T=
SUFFIX = "_temps"
KIND = "Temperature sweep"


def check(models):
    if models.self_heating not in SELF_HEATING:
        raise ValueError(f"self_heating= is one of {', '.join(SELF_HEATING)}.")
    check_temperature(models.temp, "temp")
    if not isfinite(models.rth) or not 0 <= models.rth <= 1e9:
        raise ValueError("Enter a thermal resistance (rth) between 0 and 1e9 K um/W.")
    if models.self_heating == "off":
        if models.rth:
            raise ValueError("rth= needs self_heating=lattice or energy: without self-heating the device stays at temp.")
    elif models.density_gradient:
        raise ValueError("self_heating= does not work with quantum=: use vandort=on for the quantum correction.")


def check_temperature(value, name):
    low, high = TEMPERATURES
    if not isfinite(value) or not low <= value <= high:
        raise ValueError(f"Enter {name}= between {low:g} and {high:g} K.")


def region_names(mesh):
    """The regions of a TIF file (2D) or TIF3D file, as Genius names them."""
    names = []
    with open(mesh, encoding="utf-8", errors="replace") as stream:
        for line in stream:
            words = line.split(None, 4)
            if words[:1] == ["r"] and len(words) >= 4:
                names.append(words[3].strip())
            elif words[:1] in (["t"], ["p"], ["s"]):       # the elements follow: a 3D file is large
                break
    return names


def method_card(card, models):
    """The deck's METHOD card for the solver that self_heating= asks for."""
    if models.self_heating == "off":
        return card
    return re.sub(r"\bType=DDML1\b", f"Type={SOLVER[models.self_heating]}", card, flags=re.I)


def add_thermal(head, models, regions, *, sink, width=1.0, ambient=None):
    """A Genius deck header at an ambient temperature, with self-heating and its heat sink.

    ambient: the temperature (K); None: `temp`, or that of the deck's own GLOBAL card when `temp` is not given.

    regions: every region of the mesh. sink: the boundary at the bottom of the device. width: the simulated width (um)."""
    if ambient is None and models.temp != AMBIENT:
        ambient = models.temp
    if ambient is not None:
        head = re.sub(r"^GLOBAL\b.*$", lambda m: f"{EXTERNAL.sub('', m[0]).rstrip()} TExternal={ambient:g}", head, count=1, flags=re.M | re.I)
    if models.self_heating == "off":
        return head
    if re.search(r"\bMajority\.Only=true\b", head, flags=re.I):
        raise ValueError("self_heating= does not work with a Label=internal contact.")
    if width is None:
        raise ValueError("rth= is for 1 um of width: enter the drawn width (width_um) of this 3D device.")
    # 2D decks simulate 1 um of width; Genius takes K/W of the simulated device
    resistance = f"{max(models.rth / width, IDEAL_RTH):.6g}"
    head, found = re.subn(rf"^(BOUNDARY\b(?=.*\bID={re.escape(sink)}(?:\s|$)).*?)\s*$", rf"\1 Thermal.Res={resistance}", head,
                          count=1, flags=re.M | re.I)
    if not found:
        raise ValueError("self_heating= needs a contact at the wafer backside (Label=backside): the heat leaves there.")
    # a region without a level keeps the ambient temperature, and a second MODEL card resets the first: extend the ones there are
    level = {"lattice": lambda semi: "Tl", "energy": lambda semi: "ALL" if semi else "Tl"}[models.self_heating]
    missing = []
    for name in regions:
        card = re.compile(rf"^MODEL\s+Region={re.escape(name)}(?=\s|$).*$", flags=re.M | re.I)
        if card.search(head):          # the exporter writes MODEL cards for the semiconductors only
            head = card.sub(lambda m: f"{m[0].rstrip()} EB.Level={level(True)}", head)
        else:
            missing.append(f"MODEL Region={name} EB.Level={level(False)}")
    head = re.sub(r"^METHOD\b", lambda m: "\n".join([*missing, m[0]]), head, count=1, flags=re.M | re.I)
    return re.sub(r"^METHOD\b.*$", lambda m: method_card(m[0], models), head, flags=re.M | re.I)


def ambient_of(deck_text):
    """The ambient temperature of a Genius deck (K)."""
    card = re.search(r"^GLOBAL\b.*$", deck_text, flags=re.M | re.I)
    match = EXTERNAL.search(card[0]) if card else None
    try:
        return float(match[1]) if match else AMBIENT
    except ValueError:
        return AMBIENT


# ---- one test at several temperatures

def temperatures(values):
    """The temperatures of a test's temps= (K), in rising order; [] without."""
    text = (values.get("temperatures") or "").strip()
    if not text:
        return []
    try:
        found = sorted({float(word) for word in re.split(r"[ ,\t]+", text)})
    except ValueError:
        raise ValueError("Enter the temperatures (temps) as numbers separated by commas.") from None
    if not 2 <= len(found) <= 8:
        raise ValueError("Enter between 2 and 8 different temperatures (temps).")
    for value in found:
        check_temperature(value, "temps")
    return found


def name_at(prefix, temperature):
    return f"{prefix}_{temperature:g}K".replace(".", "p")


def prefixes(values):
    """The output prefixes a test uses: its own, or one per temperature and that of the summary."""
    found = temperatures(values)
    prefix = values["prefix"]
    return [*(name_at(prefix, t) for t in found), prefix + SUFFIX] if found else [prefix]


def _slope(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx


COLUMNS = (("VT_V", "VT [V]"), ("VT_lin_V", "VT lin [V]"), ("SS_mV_dec", "SS [mV/dec]"), ("gm_max_S", "gm max [S]"),
           ("Idlin_A", "Idlin [A]"), ("Ion_A", "Ion [A]"), ("Ioff_A", "Ioff [A]"), ("Vf_V", "Vf [V]"),
           ("n_ideality", "n"), ("IS_A", "IS [A]"), ("Ir_A", "Ir [A]"), ("Tmax_K", "Tmax [K]"))
LEAKAGE = {"Ioff_A": "Ioff_Vgs_V", "Ir_A": "Ir_at_V"}       # a leakage current and the voltage it was read at
NOISE = 1e-16           # A: the terminal currents of a Genius solution are not better than this


def summary(electrical, prefix, wanted):
    """Collect the tests `<prefix>_<T>K` below the folder `electrical` into `<prefix>_temps`.

    Writes the table over the temperatures, a report with the curves of all of them and those with the voltages and the
    currents against the temperature. Returns the path of the first report, or None when fewer than two temperatures gave a result."""
    electrical = Path(electrical)
    rows, curves = [], []
    target = electrical / (prefix + SUFFIX) / "case-001"
    for temperature in wanted:
        name = name_at(prefix, temperature)
        path = next(iter(sorted(electrical.glob(f"{name}/case-*/{name}.measurement.json"))), None)
        if path is None:
            continue
        report = json.loads(path.read_text(encoding="utf-8"))
        if report.get("simulator_status") != "Completed" or not report.get("curves"):
            continue
        rows.append((temperature, report.get("result") or {}))
        target.mkdir(parents=True, exist_ok=True)
        for curve in report["curves"]:
            copy = "temps_" + curve["file"]       # a name of its own: a deck's @check finds a test's file by its name
            shutil.copy2(path.parent / curve["file"], target / copy)
            curves.append({**curve, "file": copy, "name": f"{temperature:g} K, {curve['name']}"})
        axes = {key: report[key] for key in ("x", "y") if key in report}
        source = report["kind"]
    if len(rows) < 2:
        return None
    present = [(key, label) for key, label in COLUMNS
               if sum(isinstance(result.get(key), (int, float)) for _, result in rows) >= 2]
    table = target / f"{prefix}{SUFFIX}.csv"
    table.write_text(",".join(["T [K]", *(label for _, label in present)]) + "\n" + "".join(
        ",".join([f"{t:g}", *(f"{result[key]:.8g}" if isinstance(result.get(key), (int, float)) else "" for key, _ in present)])
        + "\n" for t, result in rows), encoding="utf-8")
    result = {"status": "curve_ready", "points": len(rows), "T_min_K": rows[0][0], "T_max_K": rows[-1][0]}
    notes = []
    for key, name in (("VT_V", "dVT_dT_mV_K"), ("VT_lin_V", "dVT_lin_dT_mV_K"), ("Vf_V", "dVf_dT_mV_K")):
        points = [(t, r[key]) for t, r in rows if isinstance(r.get(key), (int, float))]
        if len(points) >= 2:
            result[name] = 1000 * _slope(*zip(*points))
    for key, voltage in LEAKAGE.items():
        points = [(1 / (BOLTZMANN * t), log(r[key])) for t, r in rows
                  if isinstance(r.get(key), (int, float)) and r[key] > NOISE]
        if len(points) >= 2:
            result["Ea_eV"] = -_slope(*zip(*points))
            at = next((r[voltage] for _, r in rows if isinstance(r.get(voltage), (int, float))), None)
            if at is not None:
                result["Ea_at_V"] = at
        if any(isinstance(r.get(key), (int, float)) and r[key] <= NOISE for _, r in rows):
            notes.append(f"leakage below {NOISE:g} A is not resolved: left out of the activation energy")
    if notes:
        result["note"] = "; ".join(notes)
    trends = []
    for quantity, unit in (("V", "V"), ("I", "A")):       # one plot per unit; the table has every value
        labels = [label for _, label in present if label.endswith(f"[{unit}]")]
        if labels:
            trend = {"kind": KIND, "prefix": f"{prefix}{SUFFIX}_{unit}", "x": "T [K]", "y": labels[0], "y_label": f"{quantity} [{unit}]",
                     "log_y": unit == "A", "curves": [{"name": label.split(" [")[0], "file": table.name, "y": label} for label in labels],
                     "expected_curves": len(labels), "simulator_status": "Completed"}
            path = target / f"{prefix}{SUFFIX}_{unit}.measurement.json"
            path.write_text(json.dumps(trend, indent=2) + "\n", encoding="utf-8")
            trends.append({"label": f"{quantity} against T", "file": path.name})
    report = {"kind": KIND, "prefix": prefix + SUFFIX, "test": source, **axes, "curves": curves, "expected_curves": len(curves),
              "simulator_status": "Completed", "result": result,
              "reports": trends}
    path = target / f"{prefix}{SUFFIX}.measurement.json"
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return path


def summaries(electrical, groups, finished):
    """{prefix_temps: report path} of the temperature groups {prefix: temperatures} whose last test has just finished."""
    out = {}
    for prefix, wanted in groups.items():
        if all(name_at(prefix, t) in finished for t in wanted):
            path = summary(electrical, prefix, wanted)
            if path is not None:
                out[prefix + SUFFIX] = path
    return out
