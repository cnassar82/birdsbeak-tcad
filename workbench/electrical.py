"""Generate Genius electrical measurements and collect their result artifacts."""

from math import copysign, isfinite, log10, pi
import json
from pathlib import Path
import re

from curves import read_table
import reliability
import thermal
import time_tests

MEASUREMENTS = ("ID–VDS family", "ID–VGS transfer", "BVDSS", "C–V (quasi-static)", "Gummel (IC, IB–VBE)",
                "IC–VCE family", "Diode I–V", "AC / RF (Y, S, fT, fmax)", *time_tests.KINDS, *reliability.KINDS)
CV = MEASUREMENTS[3]
GUMMEL, FAMILY = MEASUREMENTS[4], MEASUREMENTS[5]
DIODE = MEASUREMENTS[6]
AC = MEASUREMENTS[7]
BIPOLAR = (GUMMEL, FAMILY)
VT_300K = 0.025852   # kT/q at 300 K (V)


def thermal_voltage(measurement):
    """kT/q at the temperature of the test (V)."""
    return VT_300K * measurement.get("temperature_K", 300.0) / 300.0


MARKER = "# workbench-measurement "
IDENTIFIER = re.compile(r"[A-Za-z_][A-Za-z0-9_.:-]*")
PREFIX = re.compile(r"[A-Za-z_][A-Za-z0-9_-]{0,63}")
AC_METHOD = "METHOD Type=DDMAC LS=MUMPS"
DC_METHOD = "METHOD Type=DC"     # after an AC solve: keep_models puts the deck's own METHOD card here
AC_SIGNAL = 1e-3                 # V; the equations are linear, so it only sets the scale of the output


def numbers(text, label):
    """Numbers separated by commas or spaces ([] when empty)."""
    text = (text or "").strip()
    if not text:
        return []
    try:
        return [float(token) for token in re.split(r"[ ,\t]+", text)]
    except ValueError:
        raise ValueError(f"Enter the {label} as numbers separated by commas or spaces.") from None


def number_list(text, label, limit):
    """Bias levels typed as numbers separated by commas or spaces, each once ([] when empty)."""
    levels = list(dict.fromkeys(numbers(text, label)))
    if not levels:
        return []
    if not len(levels) <= limit or not all(map(isfinite, levels)):
        raise ValueError(f"Enter between 1 and {limit} finite {label}.")
    return levels


# shares of the density-gradient term solved before the whole of it (0.03 and 0.2 alone diverged on nanosheets)
QUANTUM_STAGES = (0.03, 0.07, 0.12, 0.2, 0.35, 0.5, 0.7, 0.85)


def classical_start(deck: str) -> str:
    """A drift-diffusion deck that solves the potential alone (Poisson) before the coupled equations.

    From Genius' charge-neutral guess the coupled solve can produce infinite densities or run out of iterations:
    3 of 12 runs of the 100 nm PMOS stopped there, and all three converge from the Poisson solution (2026-12-24)."""
    first = re.search(r"^SOLVE\b.*$", deck, flags=re.M | re.I)
    if not first or not re.search(r"\bType=EQUILIBRIUM\b", first[0], flags=re.I):
        return deck
    methods = re.findall(r"^METHOD\b.*$", deck[:first.start()], flags=re.M | re.I)
    solver = re.search(r"\bType=(DDML1|DDML2|EBML3)\b", methods[-1], flags=re.I) if methods else None
    if not solver:
        return deck
    if solver[1].upper() != "DDML1":      # the temperature equations start from the isothermal solution
        isothermal = re.sub(r"\bType=\w+", "Type=DDML1", methods[-1], count=1, flags=re.I)
        return classical_start(f"{deck[:first.start()]}{isothermal}\nSOLVE Type=EQUILIBRIUM\n{methods[-1]}\n{deck[first.start():]}")
    solver = " ".join(re.findall(r"\b(?:LS|PC)=\S+", methods[-1], flags=re.I))
    return (deck[:first.start()] + f"METHOD Type=Poisson NS=Basic {solver}".rstrip() + " MaxIteration=100\n"
            + f"SOLVE Type=EQUILIBRIUM\n{methods[-1]}\n" + deck[first.start():])


def quantum_start(deck: str) -> str:
    """A density-gradient deck that starts from the classical solution: Poisson, drift-diffusion, then QDDM
    with the quantum term switched on in stages (for holes the oxide's term is four times that of electrons).

    From Genius' charge-neutral guess the quantum equations diverge at abrupt 2e20 cm^-3 junctions next to a
    lightly doped channel (6 nm slabs and the 5 nm FinFETs, 2026-12-22). Other decks are returned as they are."""
    card = re.search(r"^METHOD\b.*\bType=QDDM\b.*$", deck, flags=re.M | re.I)
    first = re.search(r"^SOLVE\s+Type=EQUILIBRIUM\b", deck, flags=re.M | re.I)
    if not card or not first or first.start() < card.start():
        return deck
    # The equilibrium solves only make the starting point and carry no current: they stop well above the rounding
    # noise. At 2e21 cm^-3 the charge balance stays near 3e-26 C and the current balance near 1e-13 A, above Genius'
    # poisson.tol (1e-26) and the deck's 1e-16 A: the solver went on until its linear solves broke down (2026-12-24).
    # The deck's METHOD card applies from the first sweep on.
    loose = re.sub(r"\s+(?:poisson|(?:elec|hole)\.continuity)\.tol=\S+", "", card[0], flags=re.I).rstrip()
    loose += " poisson.tol=1e-24 elec.continuity.tol=1e-10 hole.continuity.tol=1e-10"
    classical = re.sub(r"\bType=QDDM\b", "Type=DDML1", loose, flags=re.I)
    solver = " ".join(re.findall(r"\b(?:LS|PC)=\S+", card[0], flags=re.I))
    stages = (f"METHOD Type=Poisson NS=Basic {solver} MaxIteration=100\nSOLVE Type=EQUILIBRIUM\n"
              f"{classical}\nSOLVE Type=EQUILIBRIUM\n{loose}\n")
    models = [m[0] for m in re.finditer(r"^MODEL\b.*\bDG\.(?:Elec|Hole)=true\b.*$", deck[:first.start()], flags=re.M | re.I)]
    for share in QUANTUM_STAGES if models else ():
        stages += "".join(f"{m} QNFactor={share} QPFactor={share}\n" for m in models) + "SOLVE Type=EQUILIBRIUM\n"
    stages += "".join(m + "\n" for m in models)
    rest = re.sub(r"^SOLVE\s+Type=EQUILIBRIUM\b.*$", lambda m: f"{m[0]}\n{card[0]}", deck[card.end():].lstrip("\n"),
                  count=1, flags=re.M | re.I)
    return deck[:card.start()] + stages + rest


def keep_models(head: str, test: str) -> str:
    """A MODEL card resets the settings it does not name, so the test's own MODEL cards (impact
    ionization) repeat the header's for their region. DC_METHOD becomes the header's METHOD card, and
    time_tests.TRANSIENT_METHOD that card without damping: a time step starts close to its solution, and the
    damped Newton steps take 1.6 times as long."""
    if DC_METHOD in test or time_tests.TRANSIENT_METHOD in test:
        methods = re.findall(r"^METHOD\b.*$", head, flags=re.M | re.I)
        if not methods:
            raise ValueError("The deck has no METHOD card for the test to return to.")
        test = test.replace(DC_METHOD, methods[-1])
        test = test.replace(time_tests.TRANSIENT_METHOD, re.sub(r"\s+Damping=\S+", "", methods[-1], flags=re.I) + " Damping=No")
    base = {}
    for card in re.findall(r"^MODEL\s+(.*)$", head, flags=re.M | re.I):
        words = dict(word.split("=", 1) for word in card.split() if "=" in word)
        reg_key = next((k for k in words if k.casefold() == "region"), None)
        region = words.pop(reg_key, "").casefold() if reg_key is not None else ""
        base[region] = words

    def merged(match):
        words = dict(word.split("=", 1) for word in match[1].split() if "=" in word)
        have = {key.casefold() for key in words}
        reg_key = next((k for k in words if k.casefold() == "region"), None)
        region = words.get(reg_key, "").casefold() if reg_key is not None else ""
        more = [f"{k}={v}" for k, v in base.get(region, {}).items() if k.casefold() not in have]
        return " ".join([match[0], *more])
    return re.sub(r"^MODEL\s+(.*)$", merged, test, flags=re.M | re.I)


def measurement_cards(kind, values):
    def number(name):
        try:
            result = float(values[name])
        except ValueError:
            raise ValueError(f"{name.replace('_', ' ').capitalize()} requires a number.") from None
        if not isfinite(result):
            raise ValueError("Measurement voltages, steps, and currents must be finite.")
        return result

    def magnitude(name):
        value = number(name)
        if value <= 0:
            raise ValueError(f"{name.replace('_', ' ').capitalize()} must be positive.")
        return value

    def fmt(value):
        return format(value, ".12g")

    def sweep(contact, start, stop, step, output):
        if start == stop:
            return
        increment = copysign(min(step, abs(stop - start)), stop - start)
        cards.append(f"SOLVE Type=DCSWEEP VScan={contact} VStart={fmt(start)} "
                     f"VStep={fmt(increment)} VStop={fmt(stop)} out.prefix={output}")

    if kind == CV:
        return cv_cards(values, number, magnitude, fmt)
    if kind in BIPOLAR:
        return bipolar_cards(kind, values, number, magnitude, fmt)
    if kind == DIODE:
        return diode_cards(values, number, magnitude, fmt)
    if kind == AC:
        return ac_cards(values, number, magnitude, fmt)
    if kind in time_tests.KINDS:
        return time_tests.CARDS[kind](values, number, magnitude, fmt)
    if kind in reliability.KINDS:
        return reliability.CARDS[kind](values, number, magnitude, fmt)
    drain, gate, source = (values[name] for name in ("drain", "gate", "source"))
    if any(not IDENTIFIER.fullmatch(name) for name in (drain, gate, source)):
        raise ValueError("Enter the existing Genius drain, gate, and source electrode labels.")
    if len(set(name.casefold() for name in (drain, gate, source))) != 3:
        raise ValueError("The drain, gate, and source labels must be distinct.")
    prefix = values["prefix"]
    if not PREFIX.fullmatch(prefix):
        raise ValueError("Use a filename prefix starting with a letter or underscore.")
    sweep_contact = gate if kind == MEASUREMENTS[1] else drain
    meta = {"kind": kind, "prefix": prefix, "drain": drain, "gate": gate, "source": source,
            "x": f"Vapp({sweep_contact}) [V]", "y": f"I({drain}) [A]", "curves": []}
    cards = []
    stop = number("stop")
    step = magnitude("sweep_step")
    if kind == "BVDSS" and values["impact"] != "Existing model":
        region = values["region"]
        if not IDENTIFIER.fullmatch(region):
            raise ValueError("Enter the Genius semiconductor region label for the impact model.")
        cards.append(f"PMI Region={region} Type=Impact Model=Valdinoci")
        cards.append(f"MODEL Region={region} II={values['impact']} II.Force=GradQf")
    cards.append("SOLVE Type=Equilibrium")
    if kind == MEASUREMENTS[0]:
        if stop == 0:
            raise ValueError("VDS stop must differ from zero.")
        try:
            levels = list(dict.fromkeys(float(token) for token in re.split(r"[ ,\t]+", values["levels"].strip())))
        except ValueError:
            raise ValueError("Enter gate biases separated by commas or spaces.") from None
        if not 1 <= len(levels) <= 32 or not all(map(isfinite, levels)):
            raise ValueError("Enter between 1 and 32 finite gate biases.")
        ramp = magnitude("ramp_step")
        previous, drain_at = 0.0, 0.0
        for index, bias in enumerate(levels, start=1):
            name = f"{prefix}_vg{index:02}"
            # the curves alternate direction (0 -> stop, stop -> 0, ...): the gate steps where the
            # previous curve ended, so no sweep is spent returning the drain to 0 V
            sweep(gate, previous, bias, ramp, name + "_gate")
            last = index == len(levels)
            if last and drain_at != 0.0:
                cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
            sweep(drain, drain_at, stop - drain_at, step, name)
            if last and drain_at == 0.0:
                cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
            meta["curves"].append({"name": f"VGS = {fmt(bias)} V", "file": name + ".dat"})
            previous, drain_at = bias, stop - drain_at
    elif kind == MEASUREMENTS[1]:
        start, bias = number("start"), number("drain_bias")
        if start == stop:
            raise ValueError("The VGS start and stop must differ.")
        ramp = magnitude("ramp_step")
        meta["direction"] = 1 if stop > start else -1
        if values.get("criterion"):
            meta["criterion_A"] = magnitude("criterion")
            if bias == 0:
                raise ValueError("Use a nonzero fixed VDS to extract VT.")
        body = (values.get("body") or "").strip()
        body_levels = number_list(values.get("body_biases"), "body biases", 8)
        high = number("drain_bias_high") if (values.get("drain_bias_high") or "").strip() else None
        if body_levels and not body:
            raise ValueError("Enter the body electrode to sweep body biases.")
        if body:
            if not IDENTIFIER.fullmatch(body) or body.casefold() in {n.casefold() for n in (drain, gate, source)}:
                raise ValueError("Enter a body electrode label distinct from drain, gate, and source.")
            meta["body"] = body
        if (values.get("phi_b") or "").strip():
            meta["phi_b_V"] = magnitude("phi_b")
        if high is not None and (high == bias or high * bias <= 0):
            raise ValueError("The high VDS for DIBL must have the sign of the fixed VDS and differ from it.")
        sweep(drain, 0, bias, ramp, prefix + "_prebias")
        sweep(gate, 0, start, ramp, prefix + "_gate")
        previous_body, gate_at = 0.0, start
        levels = body_levels or [None]
        for index, level in enumerate(levels, start=1):
            name = prefix if level is None else f"{prefix}_vbs{index:02}"
            if level is not None:
                sweep(body, previous_body, level, ramp, name + "_body")
                previous_body = level
            # Alternate gate sweep direction across VBS curves (start -> stop, stop -> start, ...)
            # so no fine-step return sweep is wasted between body-bias levels.
            target = stop if gate_at == start else start
            last_on = high is None and index == len(levels)
            if last_on and target != stop:
                cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
            sweep(gate, gate_at, target, step, name)
            if last_on and target == stop:
                cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
            gate_at = target
            label = f"VDS = {fmt(bias)} V" + ("" if level is None else f", VBS = {fmt(level)} V")
            meta["curves"].append({"name": label, "file": name + ".dat", "role": "linear",
                                   **({} if level is None else {"vbs": level})})
        if high is not None:
            if gate_at != start:
                # Return to the off state in coarse steps before ramping VDS to high.
                coarse = max(ramp, abs(stop - start) / 8.0)
                sweep(gate, gate_at, start, coarse, prefix + "_return")
                gate_at = start
            if body_levels:   # DIBL is measured at zero body bias
                sweep(body, previous_body, 0, ramp, prefix + "_body_zero")
            sweep(drain, bias, high, ramp, prefix + "_high_ramp")
            sweep(gate, start, stop, step, prefix + "_high")
            cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
            meta["curves"].append({"name": f"VDS = {fmt(high)} V", "file": prefix + "_high.dat", "role": "high"})
    else:
        if stop == 0:
            raise ValueError("BVDSS requires a nonzero drain sweep.")
        criterion = magnitude("criterion")
        meta["criterion_A"] = criterion
        meta["target_V"] = stop
        meta["x"] = f"P({drain}) [V]"
        meta["curves"].append({"name": "VGS = 0 V", "file": prefix + ".dat"})
        istop = max(criterion * 20.0, 1e-4)
        istepmax = istop / 10.0
        increment = copysign(min(step, abs(stop)), stop)
        cards.append(
            f"SOLVE Type=TRACE VScan={drain} VStart=0 VStep={fmt(increment)} "
            f"VStepMax={fmt(step)} VStop={fmt(stop)} IStop={fmt(istop)} "
            f"IStepMax={fmt(istepmax)} out.prefix={prefix}"
        )
        cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
    return "\n".join([MARKER + json.dumps(meta, separators=(",", ":")), *cards])


def bipolar_cards(kind, values, number, magnitude, fmt):
    """Gummel plot (VBE sweep at a fixed VCE) or IC-VCE family (fixed base currents) of a bipolar transistor.

    Biases follow the device's polarity: an NPN takes positive VCE, VBE and IB, a PNP negative ones. The
    family drives the base with a current: an IScan to each level, which keeps the base current-driven
    through the collector sweep that follows, then the collector back to 0 V before the next level."""
    emitter, base, collector = (values[name] for name in ("emitter", "base", "collector"))
    if any(not IDENTIFIER.fullmatch(name) for name in (emitter, base, collector)):
        raise ValueError("Enter the existing Genius emitter, base, and collector electrode labels.")
    if len({name.casefold() for name in (emitter, base, collector)}) != 3:
        raise ValueError("The emitter, base, and collector labels must be distinct.")
    prefix = values["prefix"]
    if not PREFIX.fullmatch(prefix):
        raise ValueError("Use a filename prefix starting with a letter or underscore.")
    cards = ["SOLVE Type=Equilibrium"]

    def sweep(contact, start, stop, step, output):
        if start == stop:
            return
        increment = copysign(min(step, abs(stop - start)), stop - start)
        cards.append(f"SOLVE Type=DCSWEEP VScan={contact} VStart={fmt(start)} "
                     f"VStep={fmt(increment)} VStop={fmt(stop)} out.prefix={output}")

    meta = {"kind": kind, "prefix": prefix, "emitter": emitter, "base": base, "collector": collector}
    stop, step = number("stop"), magnitude("sweep_step")
    if kind == GUMMEL:
        start, vce, ramp = number("start"), number("collector_bias"), magnitude("ramp_step")
        if start == stop:
            raise ValueError("The VBE start and stop must differ.")
        sweep(collector, 0, vce, ramp, prefix + "_vce")
        sweep(base, 0, start, ramp, prefix + "_start")
        sweep(base, start, stop, step, prefix)
        cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
        meta.update(x=f"Vapp({base}) [V]", y=f"I({collector}) [A]", vce_V=vce, curves=[
            {"name": f"IC, VCE = {fmt(vce)} V", "file": prefix + ".dat", "y": f"I({collector}) [A]", "role": "ic"},
            {"name": "IB", "file": prefix + ".dat", "y": f"I({base}) [A]", "role": "ib"}])
    else:
        if stop == 0:
            raise ValueError("VCE stop must differ from zero.")
        levels = number_list(values.get("levels"), "base currents", 12)
        if not levels or any(level == 0 for level in levels) or len({level > 0 for level in levels}) != 1:
            raise ValueError("Enter nonzero base currents of one sign (A), for example 1e-6, 2e-6.")
        meta.update(x=f"Vapp({collector}) [V]", y=f"I({collector}) [A]", curves=[])
        previous, collector_at = 0.0, 0.0
        for index, level in enumerate(levels, start=1):
            name = f"{prefix}_ib{index:02}"
            # IScan steps up from the previous level in five steps (its step grows by 1.1 per step), at
            # the VCE where the previous curve ended: the curves alternate direction (0 -> stop,
            # stop -> 0, ...), so no sweep is spent returning the collector to 0 V
            cards.append(f"SOLVE Type=DCSWEEP IScan={base} IStart={fmt(previous)} IStep={fmt((level - previous) / 5)} "
                         f"IStop={fmt(level)} out.prefix={name}_base")
            last = index == len(levels)
            if last and collector_at != 0.0:
                cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
            sweep(collector, collector_at, stop - collector_at, step, name)
            if last and collector_at == 0.0:
                cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
            meta["curves"].append({"name": f"IB = {fmt(level)} A", "file": name + ".dat", "ib_A": level})
            previous, collector_at = level, stop - collector_at
    return "\n".join([MARKER + json.dumps(meta, separators=(",", ":")), *cards])


def _fit_line(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        raise ValueError("degenerate fit")
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return slope, my - slope * mx


def gummel_result(directory, measurement):
    """Peak gain, collector and base ideality factors and saturation current from a Gummel plot. Currents
    are per µm of emitter length (Genius Z.Width), like the curves.

    At VBE = 0 the forward currents vanish, so what flows there is junction leakage (generation in the
    reverse-biased base-collector junction).  It also reverses the base current at low VBE.  A point
    counts for a series only once its current is 100 times that leakage, so the gain and the ideality
    fits see the forward currents alone."""
    import math
    columns, data = read_table(directory / measurement["curves"][0]["file"])
    vbe = [abs(v) for v in table_column(columns, data, f"Vapp({measurement['base']}) [V]")]
    ic = [abs(v) for v in table_column(columns, data, f"I({measurement['collector']}) [A]")]
    ib = [abs(v) for v in table_column(columns, data, f"I({measurement['base']}) [A]")]
    floor_ic, floor_ib = _gummel_leakage(directory, measurement, vbe, ic, ib)
    result = {"status": "ok", "IC_leak_A": floor_ic, "IB_leak_A": floor_ib}
    gain = [(c / b, c, v) for v, c, b in zip(vbe, ic, ib)
            if b > max(1e-18, 100 * floor_ib) and c > max(1e-16, 100 * floor_ic)]
    if gain:
        beta, current, voltage = max(gain)
        result.update(beta_max=beta, beta_max_IC_A=current, beta_max_VBE_V=voltage)
    for name, series, floor in (("NF", ic, floor_ic), ("NE", ib, floor_ib)):
        # ideality from the exponential range: 1e-12 .. 1e-7 A per um, where series resistance is
        # negligible, above 100 times the leakage.  A leaky device leaves fewer than 3 points there
        # (a 1 nA floor starts the range at 1e-7): the range then runs up to a decade below the
        # sweep's largest current, still short of the high-injection / series-resistance roll-off.
        low = max(1e-12, 100 * floor)
        for high in (1e-7, max(1e-7, 0.1 * max(series, default=0.0))):
            points = [(v, math.log(c)) for v, c in zip(vbe, series) if low <= c <= high]
            if len(points) >= 3:
                break
        if len(points) >= 3:
            slope, intercept = _fit_line(*zip(*points))
            if slope > 0:
                result[name] = 1 / (thermal_voltage(measurement) * slope)
                result["IS_A" if name == "NF" else "ISE_A"] = math.exp(intercept)
                result[f"{name}_fit_A"] = [low, high]   # the current range of the fit
    if "beta_max" not in result:
        result["status"] = "no_gain"
    return result


def _gummel_leakage(directory, measurement, vbe, ic, ib):
    """|IC| and |IB| at VBE = 0: the sweep's first point, or the ramp to the sweep's start (prefix_start)
    when the sweep starts above 0 V.  0, 0 when neither file has a VBE = 0 point."""
    if vbe and vbe[0] < 1e-9:
        return ic[0], ib[0]
    try:
        columns, data = read_table(directory / f"{measurement.get('prefix', 'gummel')}_start.dat")
        v = table_column(columns, data, f"Vapp({measurement['base']}) [V]")
        c = table_column(columns, data, f"I({measurement['collector']}) [A]")
        b = table_column(columns, data, f"I({measurement['base']}) [A]")
    except (OSError, ValueError, KeyError, IndexError):
        return 0.0, 0.0
    return (abs(c[0]), abs(b[0])) if v and abs(v[0]) < 1e-9 else (0.0, 0.0)


def family_result(directory, measurement):
    """Gain and Early voltage of each IC-VCE curve: VA is the VCE-axis intercept of a line fitted to the
    forward-active part (VCE from 40 % to 90 % of the sweep), negative for an NPN as SPICE quotes it."""
    per_curve = []
    for curve in measurement["curves"]:
        try:
            columns, data = read_table(directory / curve["file"])
            vce = table_column(columns, data, measurement["x"])
            ic = table_column(columns, data, measurement["y"])
            stop = max(vce, key=abs)
            window = [(v, i) for v, i in zip(vce, ic) if 0.4 * abs(stop) <= abs(v) <= 0.9 * abs(stop)]
            slope, intercept = _fit_line(*zip(*window))
            item = {"curve": curve["name"], "IB_A": curve["ib_A"], "IC_A": ic[vce.index(stop)],
                    "beta": abs(ic[vce.index(stop)] / curve["ib_A"]), "VCE_V": stop}
            if slope != 0:
                item["VA_V"] = -intercept / slope
            per_curve.append(item)
        except (OSError, ValueError, KeyError, IndexError) as error:
            per_curve.append({"curve": curve["name"], "status": "unavailable", "detail": str(error)})
    good = [item for item in per_curve if "beta" in item]
    if not good:
        return {"status": "no_curve", "per_curve": per_curve}
    result = {"status": "ok", "per_curve": per_curve, "beta": good[-1]["beta"], "IC_A": good[-1]["IC_A"]}
    early = [item["VA_V"] for item in good if "VA_V" in item]
    if early:
        result["VA_V"] = sorted(early)[len(early) // 2]   # the median over the curves
    return result


def diode_cards(values, number, magnitude, fmt):
    """Forward and/or reverse P-N diode I-V sweeps on a two-terminal device (anode and cathode).

    The anode is swept relative to a grounded cathode: positive v_forward gives forward bias for a
    P-on-N diode (swap anode/cathode or use negative v_forward for an N-on-P diode). Impact
    ionization is optionally enabled only for the reverse leg so forward sweeps stay fast."""
    anode, cathode = values["anode"], values["cathode"]
    if any(not IDENTIFIER.fullmatch(name) for name in (anode, cathode)) or anode.casefold() == cathode.casefold():
        raise ValueError("Enter distinct anode and cathode electrode labels.")
    prefix = values["prefix"]
    if not PREFIX.fullmatch(prefix):
        raise ValueError("Use a filename prefix starting with a letter or underscore.")
    vf_raw = (values.get("v_forward") or "").strip()
    vr_raw = (values.get("v_reverse") or "").strip()
    vf = number("v_forward") if vf_raw else 0.0
    vr = number("v_reverse") if vr_raw else 0.0
    if vf == 0.0 and vr == 0.0:
        raise ValueError("Enter a nonzero forward voltage, reverse voltage, or both.")
    fwd_step = magnitude("sweep_step")
    rev_step = magnitude("reverse_step") if (values.get("reverse_step") or "").strip() else max(fwd_step, 0.2)
    impact = (values.get("impact") or "Existing model").strip()
    meta = {
        "kind": DIODE, "prefix": prefix, "anode": anode, "cathode": cathode,
        "x": f"Vapp({anode}) [V]", "y": f"I({anode}) [A]", "curves": [],
    }
    if (values.get("criterion") or "").strip():
        meta["criterion_A"] = magnitude("criterion")
    if (values.get("rev_criterion") or "").strip():
        meta["rev_criterion_A"] = magnitude("rev_criterion")
    cards = ["SOLVE Type=Equilibrium"]
    if vf != 0.0:
        inc = copysign(min(fwd_step, abs(vf)), vf)
        cards.append(f"SOLVE Type=DCSWEEP VScan={anode} VStart=0 VStep={fmt(inc)} VStop={fmt(vf)} out.prefix={prefix}_fwd")
        cards.append(f"EXPORT VTKFile={prefix}_fwd.vtu")
        meta["curves"].append({"name": f"Forward (0 to {fmt(vf)} V)", "file": f"{prefix}_fwd.dat", "role": "forward"})
    if vf != 0.0 and vr != 0.0:
        ret_step = copysign(max(fwd_step, abs(vf) / 8.0), -vf)
        cards.append(f"SOLVE Type=DCSWEEP VScan={anode} VStart={fmt(vf)} VStep={fmt(ret_step)} VStop=0 out.prefix={prefix}_return")
    if vr != 0.0:
        if impact != "Existing model":
            region = values.get("region") or "Silicon"
            if not IDENTIFIER.fullmatch(region):
                raise ValueError("Enter the Genius semiconductor region label for the impact model.")
            cards.append(f"PMI Region={region} Type=Impact Model=Valdinoci")
            cards.append(f"MODEL Region={region} II={impact} II.Force=GradQf")
            rev_crit = meta.get("rev_criterion_A", 2.5e-4)
            istop = max(rev_crit * 20.0, 1e-4)
            istepmax = istop / 10.0
            inc = copysign(min(rev_step, abs(vr)), vr)
            cards.append(
                f"SOLVE Type=TRACE VScan={anode} VStart=0 VStep={fmt(inc)} "
                f"VStepMax={fmt(rev_step)} VStop={fmt(vr)} IStop={fmt(istop)} "
                f"IStepMax={fmt(istepmax)} out.prefix={prefix}_rev"
            )
        else:
            inc = copysign(min(rev_step, abs(vr)), vr)
            cards.append(f"SOLVE Type=DCSWEEP VScan={anode} VStart=0 VStep={fmt(inc)} VStop={fmt(vr)} out.prefix={prefix}_rev")
        cards.append(f"EXPORT VTKFile={prefix}_rev.vtu")
        meta["curves"].append({"name": f"Reverse (0 to {fmt(vr)} V)", "file": f"{prefix}_rev.dat", "role": "reverse"})
    return "\n".join([MARKER + json.dumps(meta, separators=(",", ":")), *cards])


def diode_result(directory, measurement):
    """Forward (ideality n, IS, Vf, If_max, Ron) and reverse (Ir, Vbr) metrics from a diode I-V test."""
    import math
    anode = measurement["anode"]
    result = {"status": "ok"}
    fwd_peak = rev_peak = 0.0
    for curve in measurement.get("curves", []):
        role = curve.get("role", "forward")
        try:
            columns, data = read_table(directory / curve["file"])
            va = table_column(columns, data, f"Vapp({anode}) [V]")
            ia = table_column(columns, data, f"I({anode}) [A]")
        except (OSError, ValueError, KeyError) as error:
            result[f"{role}_error"] = str(error)
            continue
        pts = [(v, i) for v, i in zip(va, ia) if isfinite(v) and isfinite(i)]
        if not pts:
            continue
        if role == "forward":
            v_abs = [abs(v) for v, _ in pts]
            i_abs = [abs(i) for _, i in pts]
            fwd_peak = max(i_abs)
            result["If_max_A"] = fwd_peak
            result["If_at_V"] = pts[i_abs.index(fwd_peak)][0]
            if "criterion_A" in measurement:
                crossing = current_crossing([v for v, _ in pts], [i for _, i in pts],
                                            measurement["criterion_A"], low_drive_first=True)
                if "voltage_V" in crossing:
                    result["Vf_V"] = crossing["voltage_V"]
                result["Vf_status"] = crossing["status"]
            floor = i_abs[0] if v_abs and v_abs[0] < 1e-9 else 0.0
            low = max(1e-12, 100.0 * floor)
            fit_pts = []
            for high in (1e-6, max(1e-6, 0.1 * fwd_peak)):
                fit_pts = [(v, math.log(i)) for v, i in zip(v_abs, i_abs) if low <= i <= high and v > 0.05]
                if len(fit_pts) >= 3:
                    break
            if len(fit_pts) >= 3:
                try:
                    slope, intercept = _fit_line(*zip(*fit_pts))
                    if slope > 0:
                        result["n_ideality"] = 1.0 / (thermal_voltage(measurement) * slope)
                        result["IS_A"] = math.exp(intercept)
                except ValueError:
                    pass
            # Differential on-resistance near the top of the forward sweep
            ordered = sorted(pts, key=lambda p: abs(p[0]))
            if len(ordered) >= 2:
                dv = abs(ordered[-1][0] - ordered[-2][0])
                di = abs(ordered[-1][1] - ordered[-2][1])
                if dv > 0 and di > 1e-12:
                    result["Ron_ohm_um"] = dv / di
        else:
            try:
                p_col = table_column(columns, data, f"P({anode}) [V]")
                pts = [(v, i) for v, i in zip(p_col, ia) if isfinite(v) and isfinite(i)]
            except ValueError:
                pass
            if not pts:
                continue
            i_abs = [abs(i) for _, i in pts]
            rev_peak = max(i_abs)
            last_v, last_i = max(pts, key=lambda p: abs(p[0]))
            result["Ir_A"] = abs(last_i)
            result["Ir_at_V"] = last_v
            rev_crit = measurement.get("rev_criterion_A")
            if rev_crit:
                crossing = current_crossing([v for v, _ in pts], [i for _, i in pts],
                                            rev_crit, low_drive_first=True)
                if "voltage_V" in crossing:
                    result["Vbr_V"] = crossing["voltage_V"]
                elif crossing["status"] == "criterion_not_reached":
                    knee = lost_breakdown([v for v, _ in pts], [i for _, i in pts])
                    if knee is not None:
                        result["Vbr_near_V"] = knee
    if fwd_peak < 1e-10 and rev_peak > 1e-6:
        result["note"] = ("High current appeared on the reverse leg: if the top layer is N-type on a P-type "
                          "substrate, swap anode/cathode contacts (cathode on top, anode on backside) or negate biases.")
    if "If_max_A" not in result and "Ir_A" not in result:
        result["status"] = "no_curve"
    return result


def cv_cards(values, number, magnitude, fmt):
    """Gate C-V and carrier concentration vs VG: DC gate sweep(s) with every bias point written as VTK.

    C = dQ/dVg comes from the gate charge, which collect_measurements takes from Gauss's law in the gate
    oxide (genius_vtu.gate_charge), while surface and sheet electron/hole densities vs VG come from
    genius_vtu.carrier_summary. The inversion layer follows the gate, so this is the low-frequency curve.
    A frequency (freq=) adds an AC solve at every bias and the curve at that frequency, from the AC field
    in the same oxide window: without source and drain the inversion layer no longer follows.
    """
    gate, body = values["gate"], values["body"]
    if any(not IDENTIFIER.fullmatch(name) for name in (gate, body)) or gate.casefold() == body.casefold():
        raise ValueError("Enter distinct gate and body electrode labels.")
    prefix = values["prefix"]
    if not PREFIX.fullmatch(prefix):
        raise ValueError("Use a filename prefix starting with a letter or underscore.")
    low, high, step = number("start"), number("stop"), magnitude("sweep_step")
    if not low < 0 < high:
        raise ValueError("The C-V sweep runs from a negative VG start to a positive VG stop through 0 V.")
    if max(abs(low), high) / step > 400:
        raise ValueError("Use at most 400 C-V points per leg (a larger step).")
    meta = {"kind": CV, "prefix": prefix, "gate": gate, "body": body, "x": "Vgate [V]", "y": "C [fF/um2]",
            "legs": [prefix + "_acc_pos", prefix + "_neg"],
            "curves": [{"name": "C-V (quasi-static)", "file": prefix + "_cv.csv"}]}
    if (values.get("x_center") or "").strip():
        meta["x_center_um"] = number("x_center")
    meta["half_width_um"] = magnitude("half_width") if (values.get("half_width") or "").strip() else 0.2
    if (values.get("frequency") or "").strip():
        frequency = magnitude("frequency")
        if not 1 <= frequency <= 1e12:      # an inversion layer fed by generation alone needs more digits below 1 Hz
            raise ValueError("Enter a C-V frequency between 1 and 1e12 Hz.")
        return "\n".join(_cv_at_frequency(meta, prefix, gate, low, high, step, frequency, fmt))
    cards = ["SOLVE Type=Equilibrium", "HOOK Load=vtk",
             f"SOLVE Type=DCSWEEP VScan={gate} VStart=0 VStep={fmt(step)} VStop={fmt(high)} "
             f"out.prefix={prefix}_acc_pos",
             # back to 0 V in coarse steps (its VTK files are not used), then the negative leg
             f"SOLVE Type=DCSWEEP VScan={gate} VStart={fmt(high)} VStep={fmt(-max(step, high / 8))} VStop=0 "
             f"out.prefix={prefix}_return",
             f"SOLVE Type=DCSWEEP VScan={gate} VStart=0 VStep={fmt(-step)} VStop={fmt(low)} "
             f"out.prefix={prefix}_neg"]
    return "\n".join([MARKER + json.dumps(meta, separators=(",", ":")), *cards])


def _cv_at_frequency(meta, prefix, gate, low, high, step, frequency, fmt):
    """The C-V legs bias by bias, each with an AC solve; <prefix>_ac<k>.vtu holds the DC and the AC solution."""
    name = frequency_name(frequency)
    del meta["legs"]
    meta.update(frequency_Hz=frequency, curves=[
        {"name": f"C-V ({name})", "file": prefix + "_cv.csv", "y": f"C at {name} [fF/um2]"},
        {"name": "C-V (quasi-static)", "file": prefix + "_cv.csv", "y": "C [fF/um2]"}])
    append, points = "", []

    def dc(start, stop, ramp, output):
        nonlocal append
        cards.append(f"SOLVE Type=DCSWEEP VScan={gate} VStart={fmt(start)} VStep={fmt(copysign(ramp, stop - start))} "
                     f"VStop={fmt(stop)} out.prefix={output}")

    cards = ["SOLVE Type=Equilibrium"]
    for end in (high, low):
        count = max(1, round(abs(end) / step))
        previous = 0.0
        for v in ([0.0] if end == high else []) + [end * k / count for k in range(1, count + 1)]:
            if v != previous:      # from the previous bias, so that a failed step can be halved
                dc(previous, v, abs(v - previous), prefix + "_dc")
            cards += [AC_METHOD, f"SOLVE Type=ACSWEEP ACScan={gate} VAC={AC_SIGNAL:g} F.Start={fmt(frequency)} F.Multiple=10 "
                      f"F.Stop={fmt(frequency)} out.prefix={prefix}_ac{append}",
                      f"EXPORT VTKFile={prefix}_ac{len(points)}.vtu", DC_METHOD]
            append = " out.append=true"
            points.append(v)
            previous = v
        if end == high:
            dc(high, 0.0, max(step, high / 8), prefix + "_return")
    meta["biases"] = [float(fmt(v)) for v in points]
    return [MARKER + json.dumps(meta, separators=(",", ":")), *cards]


def frequency_name(frequency):
    """1e6 -> '1 MHz'"""
    for unit, size in (("GHz", 1e9), ("MHz", 1e6), ("kHz", 1e3)):
        if frequency >= size:
            return f"{frequency / size:g} {unit}"
    return f"{frequency:g} Hz"


def ac_cards(values, number, magnitude, fmt):
    """Small-signal two-port of a transistor at one bias: the gate is port 1, the drain port 2, source and body are
    AC ground. The gate, the drain and the source are driven in turn, so every column of Y is a solution of its own."""
    drain, gate, source = (values[name] for name in ("drain", "gate", "source"))
    if any(not IDENTIFIER.fullmatch(name) for name in (drain, gate, source)):
        raise ValueError("Enter the existing Genius drain, gate, and source electrode labels.")
    if len({name.casefold() for name in (drain, gate, source)}) != 3:
        raise ValueError("The drain, gate, and source labels must be distinct.")
    prefix = values["prefix"]
    if not PREFIX.fullmatch(prefix):
        raise ValueError("Use a filename prefix starting with a letter or underscore.")
    vgs, vds, ramp = number("gate_bias"), number("drain_bias"), magnitude("ramp_step")
    start, stop, density = magnitude("f_start"), magnitude("f_stop"), number("per_decade")
    if not 1 <= start < stop <= 1e14:
        raise ValueError("The frequencies run from f.start (1 Hz or more) to a higher f.stop (1e14 Hz or less).")
    if not 1 <= density <= 50 or density != int(density):
        raise ValueError("Use between 1 and 50 frequencies per decade.")
    z0, width = magnitude("z0"), magnitude("width")
    meta = {"kind": AC, "prefix": prefix, "drain": drain, "gate": gate, "source": source, "Vgs_V": vgs, "Vds_V": vds,
            "z0_ohm": z0, "width": width, "x": "f [Hz]", "y": "|h21| [dB]",
            "curves": [{"name": "Current gain |h21|", "file": prefix + "_ac.csv", "y": "|h21| [dB]"},
                       {"name": "Unilateral power gain U", "file": prefix + "_ac.csv", "y": "U [dB]"}]}
    cards = [MARKER + json.dumps(meta, separators=(",", ":")), "SOLVE Type=Equilibrium"]
    for contact, bias in ((gate, vgs), (drain, vds)):
        if bias:
            cards.append(f"SOLVE Type=DCSWEEP VScan={contact} VStart=0 VStep={fmt(copysign(min(ramp, abs(bias)), bias))} "
                         f"VStop={fmt(bias)} out.prefix={prefix}_{contact}_ramp")
    cards.append(AC_METHOD)
    cards += [f"SOLVE Type=ACSWEEP ACScan={contact} VAC={AC_SIGNAL:g} F.Start={fmt(start)} F.Multiple={10 ** (1 / density):.15g} "
              f"F.Stop={fmt(stop)} out.prefix={prefix}_{port}" for port, contact in
              (("port1", gate), ("port2", drain), ("port3", source))]
    cards.append(DC_METHOD)
    return "\n".join(cards)


def _last_crossing(frequency, gain):
    """Highest frequency at which a gain falls through 1, on straight lines in log-log; None if it does not."""
    for k in range(len(frequency) - 2, -1, -1):
        a, b = gain[k], gain[k + 1]
        if isfinite(a) and isfinite(b) and a >= 1 > b > 0:
            share = log10(a) / (log10(a) - log10(b))
            return frequency[k] * (frequency[k + 1] / frequency[k]) ** share
    return None


def ac_result(directory, measurement):
    """Y, S, capacitances and gains from the three AC sweeps of ac_cards.

    Writes <prefix>_ac.csv and <prefix>.s2p (Touchstone, `width` devices of the simulated size in parallel). Y is that of the
    simulated device: per um of width in 2D.
    """
    import numpy as np
    prefix, ports = measurement["prefix"], [measurement[name] for name in ("gate", "drain", "source")]
    columns = {}
    for k, port in enumerate(ports):
        path = directory / f"{prefix}_port{k + 1}.dat"
        if not path.is_file():
            return {"status": "no_curve"}
        names, data = read_table(path)
        columns[k] = names, np.array(data, dtype=float).T

    def current(k, contact):       # admittance dI(contact)/dV(driven contact), over all boundaries of the contact:
        names, data = columns[k]   # a metal gate has one with every insulator it touches
        found = {part: [i for i, name in enumerate(names) if re.fullmatch(
            rf"{part}\([^,()]+,{re.escape(contact)}(?:\[[^\]]*\])?\) \[[SF]\]", name, re.I)] for part in "GC"}
        if not all(found.values()):
            raise ValueError(f"{prefix}_port{k + 1}.dat has no AC current of {contact}.")
        return data[:, found["G"]].sum(axis=1) + 2j * pi * data[:, 0] * data[:, found["C"]].sum(axis=1)

    count = min(len(data) for _, data in columns.values())
    if count < 2:
        return {"status": "no_curve", "points": count}
    f = columns[0][1][:count, 0]
    w = 2 * pi * f
    y = np.array([[current(k, contact)[:count] for k in range(3)] for contact in ports])    # y[contact, driven]
    everyone = dict.fromkeys(m[1] for name in columns[0][0]
                             if (m := re.fullmatch(r"G\([^,()]+,([^\[\]()]+)(?:\[[^\]]*\])?\) \[S\]", name)))
    total = np.abs([sum(current(k, contact)[:count] for contact in everyone) for k in range(3)])
    largest = np.array([np.max([np.abs(current(k, contact)[:count]) for contact in everyone], axis=0) for k in range(3)])
    y11, y12, y21, y22 = y[0, 0], y[0, 1], y[1, 0], y[1, 1]
    with np.errstate(divide="ignore", invalid="ignore"):
        h21 = np.abs(y21 / y11)
        u = np.abs(y21 - y12) ** 2 / (4 * (y11.real * y22.real - y12.real * y21.real))    # Mason 1954
        u = np.where(u > 0, u, np.nan)
        db = lambda gain, factor: factor * np.log10(gain)  # noqa: E731
        z0, width = measurement["z0_ohm"], measurement["width"]
        port = z0 * width * np.array([[y11, y12], [y21, y22]]).transpose(2, 0, 1)
        s = np.linalg.solve((np.eye(2) + port).transpose(0, 2, 1), (np.eye(2) - port).transpose(0, 2, 1)).transpose(0, 2, 1)
        table = {"f [Hz]": f, "|h21| [dB]": db(h21, 20), "U [dB]": db(u, 10), "gm [S]": y21.real, "gds [S]": y22.real,
                 "Cgg [F]": y11.imag / w, "Cgs [F]": -y[0, 2].imag / w, "Cgd [F]": -y12.imag / w, "Cdg [F]": -y21.imag / w}
    for name, value in (("Y11", y11), ("Y12", y12), ("Y21", y21), ("Y22", y22)):
        table |= {f"Re {name} [S]": value.real, f"Im {name} [S]": value.imag}
    for name, value in (("S11", s[:, 0, 0]), ("S12", s[:, 0, 1]), ("S21", s[:, 1, 0]), ("S22", s[:, 1, 1])):
        table |= {f"|{name}| [dB]": db(np.abs(value), 20), f"arg {name} [deg]": np.degrees(np.angle(value))}
    text = lambda value: f"{value:.8g}" if isfinite(value) else ""  # noqa: E731
    (directory / f"{prefix}_ac.csv").write_text(
        ",".join(table) + "\n" + "".join(",".join(map(text, row)) + "\n" for row in zip(*table.values())), encoding="utf-8")
    (directory / f"{prefix}.s2p").write_text(
        f"! {measurement['gate']} = port 1, {measurement['drain']} = port 2, VGS = {measurement['Vgs_V']:g} V, "
        f"VDS = {measurement['Vds_V']:g} V, {width:g} x the simulated device\n# Hz S RI R {z0:g}\n"
        + "".join(f"{hz:.8g} " + " ".join(f"{v.real:.8g} {v.imag:.8g}" for v in (m[0, 0], m[1, 0], m[0, 1], m[1, 1])) + "\n"
                  for hz, m in zip(f, s)), encoding="utf-8")
    out = {"status": "curve_ready", "points": count, "gm_S": float(abs(y21[0].real)), "gds_S": float(y22[0].real),
           "Cgg_F": float(table["Cgg [F]"][0]), "Cgs_F": float(table["Cgs [F]"][0]), "Cgd_F": float(table["Cgd [F]"][0]),
           "current_sum_error": float((total / largest).max())}
    out["fT_gm_Hz"] = out["gm_S"] / (2 * pi * out["Cgg_F"]) if out["Cgg_F"] > 0 else None
    notes = []
    for key, gain, name in (("fT_Hz", h21, "|h21|"), ("fmax_Hz", u, "U")):
        crossing = _last_crossing([float(v) for v in f], [float(v) for v in gain])
        if crossing:
            out[key] = crossing
        elif isfinite(gain[-1]) and gain[-1] >= 1:
            notes.append(f"{name} is still above 1 at {frequency_name(f[-1])}: raise f.stop")
    if notes:
        out["note"] = "; ".join(notes)
    return {key: value for key, value in out.items() if value is not None}


def _log_crossing(xs, ys, target):
    """First voltage where positive series ys crosses target (interpolated in log10 y)."""
    if target <= 0:
        return None
    lt = log10(target)
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        if y0 > 0 and y1 > 0:
            a, b = log10(y0) - lt, log10(y1) - lt
            if a == 0:
                return x0
            if (a < 0) != (b < 0):
                return x0 + (x1 - x0) * (-a) / (b - a)
    return None


def cv_result(directory, measurement):
    """Gate charge and carrier densities per bias from the VTK series of all legs.

    Writes <prefix>_cv.csv (Vgate, Q, C, n_surf, p_surf, Ns_elec, Ps_hole, psi_surf) and
    <prefix>_carriers.measurement.json (for plotting surface electron & hole density vs VG), and
    records the sorted bias VTU series in measurement['bias_vtus'] for interactive 1D profile viewing.
    """
    import genius_vtu
    charges = {}
    carriers = {}
    vtu_by_v = {}
    x_center = measurement.get("x_center_um")
    half_width = measurement["half_width_um"]
    signal = {}      # capacitance at the frequency, from the AC solution in the same files
    series = [(v, f"{measurement['prefix']}_ac{k}.vtu") for k, v in enumerate(measurement.get("biases", []))]
    for leg in measurement.get("legs", []):
        collection = directory / f"{leg}.pvd"
        if not collection.is_file():
            continue
        series += re.findall(r'timestep="([^"]+)"[^>]*file="([^"]+)"', collection.read_text())
    for voltage, name in series:
        v = round(float(voltage), 6)
        vtu_path = directory / name
        if not vtu_path.is_file():
            continue
        vtu_by_v[v] = name
        try:
            charges[v] = genius_vtu.gate_charge(vtu_path, x_center, half_width)
            if "biases" in measurement:
                signal[v] = genius_vtu.gate_charge(vtu_path, x_center, half_width, small_signal=True) / AC_SIGNAL * 1e7
        except ValueError:
            pass
        try:
            carriers[v] = genius_vtu.carrier_summary(vtu_path, x_center, half_width)
        except ValueError:
            pass
    vg = sorted(set(charges) | set(carriers))
    if len(vg) < 2:
        return {"status": "no_curve", "points": len(vg)}
    has_cv = len(charges) >= 3
    q = [charges.get(v, float("nan")) for v in vg]
    c = [float("nan")] * len(vg)
    if has_cv:
        q_vg = sorted(charges)
        q_vals = [charges[v] for v in q_vg]
        c_map = {}
        for k in range(len(q_vg)):   # central differences, one-sided at the ends; F/cm2 -> fF/um2
            a, b = max(k - 1, 0), min(k + 1, len(q_vg) - 1)
            c_map[q_vg[k]] = (q_vals[b] - q_vals[a]) / (q_vg[b] - q_vg[a]) * 1e7
        c = [c_map.get(v, float("nan")) for v in vg]
    has_carriers = len(carriers) >= 2
    table = directory / measurement["curves"][0]["file"]
    extra = "," + measurement["curves"][0]["y"] if signal else ""
    table.write_text(f"Vgate [V],Q [C/cm2],C [fF/um2]{extra}\n"
                     + "".join(f"{v:.6g},{charge:.6e},{cap:.6g}" + (f",{signal.get(v, float('nan')):.6g}" if signal else "") + "\n"
                               for v, charge, cap in zip(vg, q, c)),
                     encoding="utf-8")
    measurement["bias_vtus"] = [{"vg": v, "file": vtu_by_v[v]} for v in vg if v in vtu_by_v]
    out = {"status": "curve_ready", "points": len(vg), "Vg_min_V": vg[0], "Vg_max_V": vg[-1]}
    if has_cv:
        fin_c = [(v, cap) for v, cap in zip(vg, c) if isfinite(cap)]
        if fin_c:
            out["C_max_fF_um2"] = max(cap for _, cap in fin_c)
            vmin_c, cmin = min(fin_c, key=lambda item: item[1])
            out["C_min_fF_um2"] = cmin
            out["C_at_min_V"] = vmin_c
    if signal:
        out["C_min_ac_fF_um2"], out["frequency_Hz"] = min(signal.values()), measurement["frequency_Hz"]
    if has_carriers:
        c_vg = sorted(carriers)
        ns = [carriers[v]["n_surf"] for v in c_vg]
        ps = [carriers[v]["p_surf"] for v in c_vg]
        ratios = [n / max(p, 1e-30) for n, p in zip(ns, ps)]
        v_mg = _log_crossing(c_vg, ratios, 1.0)
        if v_mg is not None:
            out["V_mg_V"] = v_mg
        # Strong inversion threshold (2*phi_F): surface minority carrier density crosses |N_bulk|
        bulks = [carriers[v]["net_bulk"] for v in c_vg if abs(carriers[v]["net_bulk"]) > 1e10]
        if bulks:
            net_bulk = bulks[len(bulks) // 2]
            minority = ns if net_bulk < 0 else ps
            v_inv = _log_crossing(c_vg, minority, abs(net_bulk))
            if v_inv is not None:
                out["V_inv_V"] = v_inv
        prefix = measurement.get("prefix") or Path(table.name).stem.removesuffix("_cv")
        carriers_csv = directory / f"{prefix}_carriers.csv"
        header = "Vgate [V],n_surf [cm-3],p_surf [cm-3],Ns_elec [cm-2],Ps_hole [cm-2],psi_surf [V]\n"
        carriers_csv.write_text(
            header + "".join(
                f"{v:.6g},{carriers[v]['n_surf']:.6e},{carriers[v]['p_surf']:.6e},"
                f"{carriers[v]['Ns_elec']:.6e},{carriers[v]['Ps_hole']:.6e},{carriers[v]['psi_surf']:.6g}\n"
                for v in c_vg
            ),
            encoding="utf-8",
        )
        carriers_meta = {
            "kind": "MOS carriers vs VG",
            "prefix": prefix + "_carriers",
            "gate": measurement.get("gate", "gate"), "body": measurement.get("body", "body"),
            "x": "Vgate [V]", "y": "n_surf [cm-3]",
            "curves": [
                {"name": "n_surf (electrons)", "file": carriers_csv.name, "y": "n_surf [cm-3]"},
                {"name": "p_surf (holes)", "file": carriers_csv.name, "y": "p_surf [cm-3]"},
            ],
            "result": {k: v for k, v in out.items() if k in {"V_mg_V", "V_inv_V", "Vg_min_V", "Vg_max_V"}},
            "expected_curves": 2,
        }
        carriers_path = directory / f"{prefix}_carriers.measurement.json"
        carriers_path.write_text(json.dumps(carriers_meta, indent=2) + "\n", encoding="utf-8")
        measurement["carriers_report"] = carriers_path.name
    return out


def current_crossing(volts, currents, criterion, *, low_drive_first=False):
    """Interpolate the first rising crossing of an absolute-current criterion."""
    if criterion <= 0 or not isfinite(criterion):
        raise ValueError("Enter a finite, positive current criterion in amperes.")
    points = [(v, abs(current)) if isfinite(v) and isfinite(current) else None
              for v, current in zip(volts, currents)]
    valid = [point for point in points if point is not None]
    result = {"criterion_A": criterion}
    if not valid:
        return dict(result, status="no_converged_points")
    if low_drive_first and abs(valid[0][0]) > abs(valid[-1][0]):
        points.reverse()
        valid.reverse()
    result.update(last_voltage_V=valid[-1][0], max_abs_Id_A=max(i for _, i in valid))
    first_v, first_i = valid[0]
    if first_i > criterion:
        return dict(result, status="criterion_already_exceeded")
    if first_i == criterion:
        return dict(result, status="criterion_reached", voltage_V=first_v)
    for previous, current in zip(points, points[1:]):
        if previous is None or current is None:
            continue
        (v0, i0), (v1, i1) = previous, current
        if i0 < criterion <= i1:                 # v0 == v1 on the vertical part of a breakdown curve
            # currents vary exponentially across VT / breakdown: interpolate log10|I|, linear only
            # when the lower point carries no current (2026-12-02, audit G5)
            if i0 > 0:
                voltage = v0 + (v1 - v0) * (log10(criterion) - log10(i0)) / (log10(i1) - log10(i0))
            else:
                voltage = v0 + (v1 - v0) * (criterion - i0) / (i1 - i0)
            return dict(result, status="criterion_reached", voltage_V=voltage)
    status = "crossing_unresolved" if result["max_abs_Id_A"] >= criterion else "criterion_not_reached"
    return dict(result, status=status)


def column_indices(columns, name):
    names = [column.casefold() for column in columns]
    key = name.casefold()
    if key in names:
        return [names.index(key)]
    # Imported Genius contacts can be reported as Electrode[boundary].
    terminal, separator, unit = key.rpartition(")")
    matches = [i for i, column in enumerate(names)
               if separator and column.startswith(terminal + "[") and column.endswith("])" + unit)]
    if matches:
        return matches
    raise ValueError(f"Missing column {name}.")


def column_index(columns, name):
    matches = column_indices(columns, name)
    if len(matches) == 1 or name.casefold().startswith(("vapp(", "p(")):
        return matches[0]
    raise ValueError(f"Multiple boundary columns match {name}. Choose the intended curve columns.")


def table_column(columns, data, name):
    matches = column_indices(columns, name)
    if len(matches) == 1 or name.casefold().startswith(("vapp(", "p(")):
        return data[matches[0]]
    if name.casefold().startswith(("i(", "ie(", "ih(")):
        return [sum(values) for values in zip(*(data[i] for i in matches))]
    raise ValueError(f"Multiple boundary columns match {name}. Choose the intended curve columns.")


def terminal_voltages(columns, data, measurement):
    return tuple(table_column(columns, data, f"Vapp({measurement[name]}) [V]")
                 for name in ("drain", "gate", "source"))


def lost_breakdown(volts, currents):
    """The voltage where a drain current that rose steeply suddenly fell although the voltage went on rising:
    the solver left the breakdown branch for a solution without avalanche (Genius up to v0.5). None if not."""
    points = [(abs(v), i) for v, i in zip(volts, currents) if isfinite(v) and isfinite(i)]
    for (v0, i0), (v1, i1) in zip(points, points[1:]):
        if v1 >= v0 > 0 and (abs(i1) < 0.5 * abs(i0) or i0 * i1 < 0):
            below = [abs(i) for v, i in points if 0 < v <= 0.8 * v0]
            if below and abs(i0) > 10 * max(below):
                return v0
    return None


def breakdown(columns, data, measurement):
    drain, gate, source = terminal_voltages(columns, data, measurement)
    if any(not (isfinite(vg) and isfinite(vs)) or abs(vg - vs) > 1e-8 or abs(vs) > 1e-8
           for vg, vs in zip(gate, source)):
        return {"status": "gate_or_source_not_at_zero", "criterion_A": measurement["criterion_A"]}
    # the device's own voltage: the curve tracer puts a load resistor between the source Vapp and the contact
    try:
        drain, source = (table_column(columns, data, f"P({measurement[name]}) [V]") for name in ("drain", "source"))
    except ValueError:                   # a curve without P columns: no load resistor was traced
        pass
    volts = [vd - vs for vd, vs in zip(drain, source)]
    current = table_column(columns, data, measurement["y"])
    result = current_crossing(volts, current, measurement["criterion_A"], low_drive_first=True)
    if "voltage_V" in result:
        result["BVDSS_V"] = result.pop("voltage_V")
    elif result["status"] == "criterion_not_reached":
        knee = lost_breakdown(volts, current)
        if knee is not None:
            result.update(status="current_lost_after_breakdown", breakdown_near_V=knee)
    if "last_voltage_V" in result:
        result["last_Vds_V"] = result.pop("last_voltage_V")
    if "target_V" in measurement:
        result["target_V"] = measurement["target_V"]
    return result


def threshold(columns, data, measurement):
    drain, gate, source = terminal_voltages(columns, data, measurement)
    bias = [vd - vs for vd, vs in zip(drain, source)]
    if not bias or abs(bias[0]) <= 1e-8 or any(not isfinite(v) or abs(v - bias[0]) > 1e-8 for v in bias):
        return {"status": "vds_not_fixed_and_nonzero", "criterion_A": measurement["criterion_A"]}
    volts, currents = [vg - vs for vg, vs in zip(gate, source)], list(table_column(columns, data, measurement["y"]))
    # The off state comes first. Its voltage can be the larger one (a PMOS from 1.5 to -1 V), and a curve may have been
    # swept back: where the test says which way its sweep goes and the current grows that way, that decides.
    known = [(measurement.get("direction", 0) * v, abs(i)) for v, i in zip(volts, currents) if isfinite(v) and isfinite(i)]
    sure = len(known) > 1 and min(known)[1] < max(known)[1] and min(known)[0] < max(known)[0]
    if sure and known[0][0] > known[-1][0]:
        volts.reverse()
        currents.reverse()
    result = current_crossing(volts, currents, measurement["criterion_A"], low_drive_first=not sure)
    result["Vds_V"] = bias[0]
    if "voltage_V" in result:
        result["VT_V"] = result.pop("voltage_V")
    return result


def _transfer_points(columns, data, measurement):
    """(u, |Id|) sorted by u = direction * (VG - VS), so an NMOS and a PMOS sweep read alike."""
    drain, gate, source = terminal_voltages(columns, data, measurement)
    current = table_column(columns, data, measurement["y"])
    direction = measurement.get("direction", 1)
    points = sorted((direction * (vg - vs), abs(i)) for vg, vs, i in zip(gate, source, current)
                    if isfinite(vg) and isfinite(vs) and isfinite(i))
    unique = []
    for u, i in points:
        if unique and abs(u - unique[-1][0]) < 1e-9:
            continue
        unique.append((u, i))
    return [u for u, _ in unique], [i for _, i in unique]


def linear_threshold(u, i, vds):
    """Linear-extrapolation VT at maximum transconductance minus |VDS|/2 (the UCB Table 8 method).

    Returns (VT magnitude along the sweep, gm_max in S per Genius width); None when the curve is too short.
    """
    n = len(u)
    if n < 4:
        return None
    gm = []
    for k in range(n):
        a, b = max(k - 1, 0), min(k + 1, n - 1)
        gm.append((i[b] - i[a]) / (u[b] - u[a]) if u[b] != u[a] else 0.0)
    j = max(range(n), key=gm.__getitem__)
    if gm[j] <= 0:
        return None
    return u[j] - i[j] / gm[j] - abs(vds) / 2, gm[j]


def subthreshold_swing(u, i, low=1e-13, high=1e-7):
    """Minimum subthreshold swing (mV/decade) over three-step windows with currents inside [low, high] A."""
    best = None
    for k in range(len(u) - 3):
        if low <= i[k] and i[k + 3] <= high and u[k + 3] > u[k] and i[k] > 0:
            slope = (log10(i[k + 3]) - log10(i[k])) / (u[k + 3] - u[k])
            if slope > 0:
                best = min(best if best is not None else float("inf"), 1000 / slope)
    return best


def _interpolate(x, xs, ys):
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        if x0 <= x <= x1 and x1 != x0:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return None


def transfer_metrics(columns, data, measurement):
    """VT (constant current and linear extrapolation), gm, beta, SS, Ion and Ioff of one transfer curve.

    Voltages keep the device's sign (a PMOS VT is negative); currents are magnitudes per Genius width.
    """
    drain, _, source = terminal_voltages(columns, data, measurement)
    bias = [vd - vs for vd, vs in zip(drain, source)]
    if not bias or abs(bias[0]) <= 1e-8 or any(not isfinite(v) or abs(v - bias[0]) > 1e-8 for v in bias):
        return {"status": "vds_not_fixed_and_nonzero"}
    result = {"Vds_V": bias[0]}   # "status" only from the VT criterion, as before these metrics
    if measurement.get("body"):
        body = table_column(columns, data, f"Vapp({measurement['body']}) [V]")
        result["Vbs_V"] = body[0] - source[0]
    if "criterion_A" in measurement:
        crossing = threshold(columns, data, measurement)
        result.update({key: value for key, value in crossing.items() if key != "Vds_V"})
        result["status"] = crossing["status"]
    direction = measurement.get("direction", 1)
    u, i = _transfer_points(columns, data, measurement)
    linear = linear_threshold(u, i, bias[0])
    if linear:
        result["VT_lin_V"] = direction * linear[0]
        result["gm_max_S"] = linear[1]
        result["beta_A_V2"] = linear[1] / abs(bias[0])
    swing = subthreshold_swing(u, i)
    if swing is not None:
        result["SS_mV_dec"] = swing
    if u:
        result["Ion_A"] = i[-1]
        result["Ion_Vgs_V"] = direction * u[-1]
        off = _interpolate(0.0, u, i) if u[0] <= 0 <= u[-1] else None
        result["Ioff_A"] = off if off is not None else i[0]
        result["Ioff_Vgs_V"] = 0.0 if off is not None else direction * u[0]
    return result


def transfer_result(directory, curves, measurement):
    """Metrics of every transfer curve, the first linear curve's at the top level (as before), body
    effect across VBS levels, and DIBL from the high-VDS curve."""
    per_curve = []
    for curve in curves:
        try:
            metrics = transfer_metrics(*read_table(directory / curve["file"]), measurement)
        except (OSError, ValueError) as error:
            metrics = {"status": "unavailable", "detail": str(error)}
        per_curve.append({"curve": curve["name"], "role": curve.get("role", "linear"), **metrics})
    linear = [m for m in per_curve if m["role"] == "linear"]
    high = next((m for m in per_curve if m["role"] == "high"), None)
    if not linear:
        return {"status": "no_curve"}
    result = {key: value for key, value in linear[0].items() if key not in {"curve", "role"}}
    if len(per_curve) > 1:
        result["per_curve"] = per_curve
    phi = measurement.get("phi_b_V")
    with_body = [m for m in linear if "Vbs_V" in m and "VT_lin_V" in m]
    if phi and len(with_body) > 1:
        base = with_body[0]
        root = lambda m: (phi + abs(m["Vbs_V"])) ** 0.5   # noqa: E731
        result["gamma_V05"] = [abs(m["VT_lin_V"] - base["VT_lin_V"]) / (root(m) - root(base))
                               for m in with_body[1:] if root(m) != root(base)]
        for m in with_body[1:]:   # also by |VBS|, as Table-8 style reports quote them (γ at 1 V, 3 V)
            if root(m) != root(base):
                result[f"gamma_vbs{abs(m['Vbs_V']):g}_V05"] = abs(m["VT_lin_V"] - base["VT_lin_V"]) / (root(m) - root(base))
    if high and high.get("status") == "criterion_reached" and "VT_V" in high and "VT_V" in result:
        result["VT_high_V"] = high["VT_V"]
        result["DIBL_mV_V"] = 1000 * abs(result["VT_V"] - high["VT_V"]) / abs(high["Vds_V"] - result["Vds_V"])
    if "Ion_A" in result:          # the linear-region drive current, kept beside the supply one
        result.update(Idlin_A=result["Ion_A"], Idlin_Vgs_V=result.get("Ion_Vgs_V"), Idlin_Vds_V=result.get("Vds_V"))
    if high and "Ion_A" in high:   # on and off currents belong to the high-VDS (supply) curve
        result.update(Ion_A=high["Ion_A"], Ion_Vgs_V=high["Ion_Vgs_V"], Ion_Vds_V=high["Vds_V"],
                      Ioff_A=high["Ioff_A"], Ioff_Vgs_V=high["Ioff_Vgs_V"])
    return result


def curve_names(directory):
    """{file name: "output · VGS = -1 V"} of the Genius tables in a test's folder.

    The files of a family only count its curves (output_vg01.dat); the bias is in the test's report or,
    until the test has finished, in its deck. The ramp to a curve's bias (output_vg01_gate.dat) says so."""
    directory = Path(directory)
    tests = {}
    try:
        for path in sorted(directory.glob("*.inp")):
            with path.open(encoding="utf-8", errors="replace") as stream:
                tests.update((meta["prefix"], meta) for meta in
                             (json.loads(line[len(MARKER):]) for line in stream if line.startswith(MARKER)))
        for path in sorted(directory.glob("*.measurement.json")):
            meta = json.loads(path.read_text(encoding="utf-8"))
            tests[meta["prefix"]] = {**meta, "curves": [*tests.get(meta["prefix"], {}).get("curves", []),
                                                        *meta["curves"]]}
        names = {}
        for prefix, meta in tests.items():
            for curve in meta["curves"]:
                names.setdefault(curve["file"], {})[curve["name"]] = prefix
        labels = {file: f"{prefix} · {name}" for file, curves in names.items() if len(curves) == 1
                  for name, prefix in curves.items()}       # a Gummel table holds two curves: its file name stays
        for path in directory.glob("*.dat"):
            ramp = re.fullmatch(r"(.+_(?:vg|vbs|ib)\d+)_(gate|body|base)", path.stem)
            if ramp and (label := labels.get(ramp[1] + ".dat")):
                labels[path.name] = f"{label} ({ramp[2]} ramp)"
        return labels
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return {}


def specification(test):
    """What a test measures: its MARKER line, {} without one."""
    line = test.partition("\n")[0]
    return json.loads(line[len(MARKER):]) if line.startswith(MARKER) else {}


def tagged(test, **extra):
    """A test's cards with more entries in its specification."""
    meta = specification(test)
    if not meta:
        return test
    return MARKER + json.dumps({**meta, **extra}, separators=(",", ":")) + "\n" + test.partition("\n")[2]


def peak_temperature(directory, curves):
    """The highest lattice temperature in the tables of a test (K); None for an isothermal solver."""
    peak = None
    for name in dict.fromkeys(curve["file"] for curve in curves):
        try:
            found = table_column(*read_table(directory / name), "Tmax [K]")
        except (OSError, ValueError, KeyError):
            continue
        found = [value for value in found if isfinite(value)]
        if found:
            peak = max([peak or 0.0, *found])
    return peak


def collect_measurements(directory, deck, simulation_status):
    warnings = []
    ambient = thermal.ambient_of(deck.read_text(encoding="utf-8", errors="replace"))
    with deck.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if not line.startswith(MARKER):
                continue
            try:
                measurement = json.loads(line[len(MARKER):])
                prefix = measurement["prefix"]
                if not PREFIX.fullmatch(prefix) or measurement["kind"] not in MEASUREMENTS:
                    raise ValueError("Invalid measurement specification.")
                if ambient != thermal.AMBIENT:
                    measurement["temperature_K"] = ambient
                if measurement["kind"] in (CV, AC):   # the table is computed from the output files first
                    try:
                        measurement["result"] = (cv_result if measurement["kind"] == CV else ac_result)(directory, measurement)
                    except (OSError, ValueError, KeyError, ImportError) as error:
                        measurement["result"] = {"status": "unavailable", "detail": str(error)}
                curves = [curve for curve in measurement["curves"]
                          if Path(curve["file"]).name == curve["file"] and
                          (directory / curve["file"]).is_file()]
                measurement.update(simulator_status=simulation_status, expected_curves=len(measurement["curves"]),
                                   curves=curves)
                if measurement["kind"] == MEASUREMENTS[1]:
                    measurement["result"] = (transfer_result(directory, curves, measurement) if curves
                                             else {"status": "no_curve"})
                elif measurement["kind"] in BIPOLAR:
                    extract = gummel_result if measurement["kind"] == GUMMEL else family_result
                    try:
                        measurement["result"] = (extract(directory, {**measurement, "curves": curves}) if curves
                                                 else {"status": "no_curve"})
                    except (OSError, ValueError, KeyError) as error:
                        measurement["result"] = {"status": "unavailable", "detail": str(error)}
                elif measurement["kind"] in (*time_tests.KINDS, *reliability.KINDS):
                    try:
                        results = {**time_tests.RESULTS, **reliability.RESULTS}
                        measurement["result"] = (results[measurement["kind"]](directory, measurement) if curves
                                                 else {"status": "no_curve"})
                    except (OSError, ValueError, KeyError, IndexError) as error:
                        measurement["result"] = {"status": "unavailable", "detail": str(error)}
                elif measurement["kind"] == DIODE:
                    try:
                        measurement["result"] = (diode_result(directory, {**measurement, "curves": curves})
                                                 if curves else {"status": "no_curve"})
                    except (OSError, ValueError, KeyError) as error:
                        measurement["result"] = {"status": "unavailable", "detail": str(error)}
                elif "criterion_A" in measurement and measurement["kind"] == "BVDSS":
                    if curves:
                        try:
                            measurement["result"] = breakdown(*read_table(directory / curves[0]["file"]),
                                                              measurement)
                        except (OSError, ValueError) as error:
                            measurement["result"] = {"status": "unavailable", "detail": str(error)}
                    else:
                        measurement["result"] = {"status": "no_curve"}
                peak = peak_temperature(directory, curves)
                if peak is not None:
                    measurement.setdefault("result", {"status": "curves_ready"}).update(
                        Tmax_K=peak, DeltaT_K=peak - ambient)
                (directory / f"{prefix}.measurement.json").write_text(
                    json.dumps(measurement, indent=2) + "\n", encoding="utf-8",
                )
            except (OSError, ValueError, KeyError, TypeError) as error:
                warnings.append(str(error))
    return warnings
