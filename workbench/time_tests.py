"""Tests in time: a voltage pulse, a particle strike, a light pulse and a resistor-loaded inverter.

Each has a `*_cards` function (the Genius cards of the test, as electrical.measurement_cards) and a `*_result` function (what
the page shows, from the .dat tables of the run). Charges are sums of current times step, as Genius integrates in time (exact
for BDF1, within a few 0.1 % for the pulses with BDF2): with the trapezoidal rule the first steps after a spike count too much.
"""

from __future__ import annotations

from math import cos, copysign, radians, sin
import json
import re

from curves import read_table

TRANSIENT = "Transient (voltage pulse)"
SEE = "Particle strike (SEE)"
OPTICAL = "Optical pulse"
INVERTER = "Inverter (resistor load)"
KINDS = (TRANSIENT, SEE, OPTICAL, INVERTER)
TRANSIENT_METHOD = "METHOD Type=TIME"    # electrical.keep_models puts the deck's own METHOD card here, without damping
PULSE_STEPS = 25                         # at least this many steps on an edge
RAY_DISTANCE = 0.005                     # um between two light rays


def _identifiers(values, names, pattern):
    found = [values[name] for name in names]
    if any(not pattern.fullmatch(name) for name in found):
        raise ValueError(f"Enter the existing Genius electrode labels ({', '.join(names)}).")
    return found


def _optional(values, name, number, default):
    return number(name) if (values.get(name) or "").strip() else default


def _ramp(cards, contact, start, stop, step, output, fmt):
    if start != stop:
        cards.append(f"SOLVE Type=DCSWEEP VScan={contact} VStart={fmt(start)} "
                     f"VStep={fmt(copysign(min(step, abs(stop - start)), stop - start))} VStop={fmt(stop)} out.prefix={output}")


def _deck(meta, cards):
    from electrical import MARKER
    return "\n".join([MARKER + json.dumps(meta, separators=(",", ":")), *cards])


def _pulse(name, contact, low, high, delay, rise, hold, fall, fmt):
    # the period ends after the pulse: Genius repeats a VPULSE
    return [f"VSOURCE Type=VPULSE ID={name} Tdelay={fmt(delay)} Tr={fmt(rise)} Tf={fmt(fall)} Pw={fmt(hold)} Pr=1 "
            f"Vlo={fmt(low)} Vhi={fmt(high)}", f"ATTACH Electrode={contact} VApp={name}"]


def _hold(cards, biases, fmt):
    for contact, bias in biases.items():
        cards += [f"VSOURCE Type=VDC ID=V_{contact} Tdelay=0 Vconst={fmt(bias)}", f"ATTACH Electrode={contact} VApp=V_{contact}"]


def _solve(first, longest, stop, output, fmt, extra="", scheme="BDF2"):
    return (f"SOLVE Type=TRANSIENT TS={scheme} TStart=0 TStep={fmt(first)} TStepMax={fmt(longest)} TStop={fmt(stop)} "
            f"out.prefix={output}{extra}")


def _prefix(values):
    from electrical import PREFIX
    if not PREFIX.fullmatch(values["prefix"]):
        raise ValueError("Use a filename prefix starting with a letter or underscore.")
    return values["prefix"]


# ---- voltage pulse

def transient_cards(values, number, magnitude, fmt):
    """A trapezoidal voltage pulse on one contact and the currents it causes. The other contact keeps its bias. With the
    same contact twice (a diode) the reverse recovery is measured."""
    from electrical import IDENTIFIER
    contact, sense = _identifiers(values, ("contact", "sense"), IDENTIFIER)
    prefix = _prefix(values)
    low, high, bias, ramp = number("v_low"), number("v_high"), _optional(values, "bias", number, 0.0), magnitude("ramp_step")
    if low == high:
        raise ValueError("The two voltages of the pulse (v.low, v.high) must differ.")
    if sense == contact and bias:
        raise ValueError("bias= belongs to the second contact: with sense= the pulsed contact, leave it out.")
    rise, hold, fall = magnitude("t_rise"), magnitude("t_hold"), magnitude("t_fall")
    delay = _optional(values, "t_delay", magnitude, rise)
    end = delay + rise + hold + fall
    stop = _optional(values, "t_stop", magnitude, end + hold)
    if stop <= end:
        raise ValueError(f"t.stop must be after the end of the pulse at {fmt(end)} s.")
    longest = _optional(values, "dt_max", magnitude, stop / 50)
    meta = {"kind": TRANSIENT, "prefix": prefix, "contact": contact, "sense": sense, "v_low": low, "v_high": high,
            "bias_V": bias, "times": [delay, rise, hold, fall], "x": "Time [s]", "y": f"I({sense}) [A]",
            "curves": [{"name": f"I({name})", "file": prefix + ".dat", "y": f"I({name}) [A]"} for name in dict.fromkeys((sense, contact))]}
    cards = ["SOLVE Type=Equilibrium"]
    if sense != contact:
        _ramp(cards, sense, 0, bias, ramp, prefix + "_bias", fmt)
    _ramp(cards, contact, 0, low, ramp, prefix + "_low", fmt)
    if sense != contact:
        _hold(cards, {sense: bias}, fmt)
    cards += _pulse("V_pulse", contact, low, high, delay, rise, hold, fall, fmt)
    cards += [TRANSIENT_METHOD, _solve(min(rise, fall) / 50, longest, stop, prefix, fmt, f" VStepMax={fmt(abs(high - low) / PULSE_STEPS)}"),
              f"EXPORT VTKFile={prefix}_final.vtu"]
    return _deck(meta, cards)


def _table(directory, name):
    import numpy as np
    columns, data = read_table(directory / name)
    return columns, np.array(data, dtype=float)


def _column(table, name):
    import numpy as np
    from electrical import table_column
    return np.asarray(table_column(table[0], table[1], name), dtype=float)


def _time(table):
    """(time, step) of a transient table; the table has no row for the state before the first step."""
    import numpy as np
    t = _column(table, "Time [s]")
    return t, np.diff(np.concatenate([[0.0], t]))


def _cross(t, y, level, after=None, before=None):
    """First time after `after` at which y passes level, on straight lines."""
    for k in range(len(t) - 1):
        if (after is not None and t[k + 1] <= after) or (before is not None and t[k] >= before):
            continue
        a, b = y[k] - level, y[k + 1] - level
        if a == 0 or (a < 0) != (b < 0):
            at = t[k] if a == 0 or a == b else t[k] + (t[k + 1] - t[k]) * a / (a - b)
            if (after is None or at >= after) and (before is None or at <= before):
                return float(at)
    return None


def _kcl(table):
    """Largest sum of all terminal currents over the largest current."""
    import numpy as np
    index = [k for k, name in enumerate(table[0]) if re.match(r"I\([^)]*\) \[A\]$", name)]
    currents = table[1][index]
    largest = np.abs(currents).max()
    return float(np.abs(currents.sum(axis=0)).max() / largest) if largest > 0 else 0.0


def _edges(t, y, start, stop, after, before):
    """(time at 50 %, 10-90 % time) of a change of y from start to stop after a time."""
    half = _cross(t, y, start + 0.5 * (stop - start), after, before)
    first = _cross(t, y, start + 0.1 * (stop - start), after, before)
    last = _cross(t, y, start + 0.9 * (stop - start), first, before) if first is not None else None
    return half, (last - first if last is not None else None)


def transient_result(directory, measurement):
    import numpy as np
    table = _table(directory, measurement["prefix"] + ".dat")
    t, dt = _time(table)
    if len(t) < 5:
        return {"status": "no_curve", "points": len(t)}
    delay, rise, hold, fall = measurement["times"]
    down = delay + rise + hold
    current, drive = _column(table, measurement["y"]), _column(table, f"I({measurement['contact']}) [A]")
    out = {"status": "curve_ready", "points": len(t), "I_peak_A": float(np.abs(current).max()), "kcl_error": _kcl(table)}
    before = int(np.searchsorted(t, delay * (1 + 1e-9), side="right")) - 1
    on = int(np.searchsorted(t, down * (1 + 1e-9), side="right")) - 1
    i0, i1 = float(current[max(before, 0)]), float(current[on])
    out.update(I_on_A=abs(i1), I_off_A=abs(i0))
    window = (t > delay) & (t <= down * (1 + 1e-9))
    q0 = float(drive[max(before, 0)])
    out["Q_drive_C"] = float(((drive - q0) * dt)[window].sum())
    out["E_J"] = float((_column(table, "Power [W]") * dt).sum())
    if measurement["contact"] != measurement["sense"]:
        for key, start, stop, edge, after, until in (("on", i0, i1, delay + rise / 2, delay, down),
                                                     ("off", i1, i0, down + fall / 2, down, None)):
            half, width = _edges(t, current, start, stop, after, until)
            if half is not None:
                out[f"t_{key}_s"] = half - edge
            if width is not None:
                out[f"t_{'rise' if key == 'on' else 'fall'}_s"] = width
    else:
        # reverse recovery: the current goes on through zero until the stored charge is gone
        zero = _cross(t, current, 0.0, down)
        if zero is not None:
            after = t > zero
            reverse = np.where(after, -np.sign(i1) * current, 0.0)
            peak = int(reverse.argmax())
            out.update(I_rr_A=float(reverse[peak]), Q_rr_C=float((reverse.clip(min=0) * dt).sum()))
            back = _cross(t, reverse, 0.1 * reverse[peak], t[peak])
            if back is not None:
                out["t_rr_s"] = back - zero
    return out


# ---- particle strike

def see_cards(values, number, magnitude, fmt):
    """An ion through the device at a bias: a line of electron-hole pairs, Gaussian across the track and in time."""
    from electrical import IDENTIFIER
    contact, = _identifiers(values, ("contact",), IDENTIFIER)
    prefix = _prefix(values)
    bias, ramp = number("bias"), magnitude("ramp_step")
    let, x, radius, tc = magnitude("let"), number("x"), magnitude("radius"), magnitude("t_char")
    y, z, angle = (_optional(values, name, number, 0.0) for name in ("y", "z", "angle"))
    if not abs(angle) < 90:
        raise ValueError("The angle of the track is measured from the vertical: between -90 and 90 degrees.")
    peak = _optional(values, "t_peak", magnitude, 5 * tc)
    stop = magnitude("t_stop")
    if stop <= peak + 3 * tc:
        raise ValueError("t.stop must be after the strike (t.peak + 3 t.char).")
    longest = _optional(values, "dt_max", magnitude, stop / 100)
    gate, gate_bias = (values.get("gate") or "").strip(), _optional(values, "gate_bias", number, 0.0)
    if gate_bias and not IDENTIFIER.fullmatch(gate):
        raise ValueError("Enter the gate electrode for its bias.")
    meta = {"kind": SEE, "prefix": prefix, "contact": contact, "bias_V": bias, "let": let, "x_um": x, "angle_deg": angle,
            "t_peak_s": peak, "x": "Time [s]", "y": f"I({contact}) [A]",
            "curves": [{"name": f"I({contact})", "file": prefix + ".dat"}]}
    back = 1000.0       # um: the track starts above the device; Genius cuts it at the surface
    dx, dy = sin(radians(angle)), cos(radians(angle))
    cards = [f"PARTICLE Profile=analytic Let={fmt(let)} Length=5000 Lateral.char={fmt(radius)} Start.x={fmt(x - back * dx)} "
             f"Start.y={fmt(y - back * dy)} Start.z={fmt(z)} Dir.x={dx:.12g} Dir.y={dy:.12g} Dir.z=0 "
             f"T0=0 TMax={fmt(peak)} T.Char={fmt(tc)}", "SOLVE Type=Equilibrium"]
    if gate_bias:
        _ramp(cards, gate, 0, gate_bias, ramp, prefix + "_gate", fmt)
    _ramp(cards, contact, 0, bias, ramp, prefix + "_bias", fmt)
    _hold(cards, {contact: bias, **({gate: gate_bias} if gate_bias else {})}, fmt)
    # first order in time: the collected charge does not depend on the steps. BDF2 with its growing steps after the strike is 1-2 % off
    cards += [TRANSIENT_METHOD, _solve(tc / 10, longest, stop, prefix, fmt, " particle.gen=true", "BDF1"), f"EXPORT VTKFile={prefix}_final.vtu"]
    return _deck(meta, cards)


def aimed(kind, item, mesh):
    """A particle strike without a position (x, in 3D also z): through the middle of the struck contact of the mesh, a TIF file
    (2D: its conductor or its part of the boundary) or a TIF3D file (its conductor or its faces). Any other test stays as it is."""
    given = {name: (item.get(name) or "").strip() for name in ("x", "z")}
    if kind != SEE or given["x"]:
        return item
    nodes, edges, listed, filled, inside, label, region = {}, {}, [], [], False, None, None
    with open(mesh, encoding="utf-8", errors="replace") as stream:
        for line in stream:
            words = line.split()
            if not words:
                continue
            if words[0] == "c":
                nodes[words[1]] = [float(word) for word in words[2:5]]
            elif words[0] == "e":
                edges[words[1]] = words[2:4]
            elif words[0] in ("r", "i"):
                inside = len(words) > 3 and words[3].casefold() == item["contact"].casefold()
                if inside and words[0] == "r":
                    region = words[1]
                if words[0] == "i" and words[2].casefold() == item["contact"].casefold():
                    label = words[1]           # TIF3D: the faces name their contact by this number
            elif words[0] in ("b", "j") and inside:
                listed += edges[words[1]]
            elif words[0] in ("f", "q") and words[-1] == label:
                listed += words[2:-1]
            elif words[0] in ("t", "p"):
                if listed or region is None:
                    break
                if words[2] == region:         # TIF3D: a metal region has no list of its faces
                    filled += words[3:]
    wanted = listed or filled
    if not wanted:
        raise ValueError(f"The mesh has no contact {item['contact']} for the particle strike.")
    x, z = ([nodes[node][k] for node in wanted] for k in (0, 2))
    middle = {"x": f"{0.5 * (min(x) + max(x)):.6g}", "z": given["z"] or f"{0.5 * (min(z) + max(z)):.6g}"}
    return {**item, **middle}


def _log(directory):
    path = directory / "run.log"
    return path.read_text(encoding="utf-8", errors="replace") if path.is_file() else ""


def _spike(t, dt, current):
    """Peak, width at half of it and charge of a current pulse over its first value."""
    import numpy as np
    extra = current - current[0]
    sign = 1.0 if extra[np.abs(extra).argmax()] >= 0 else -1.0
    extra = sign * extra
    peak = int(extra.argmax())
    out = {"I_peak_A": float(extra[peak]), "t_peak_s": float(t[peak]), "Q_coll_C": float((extra * dt).sum())}
    first, last = _cross(t, extra, extra[peak] / 2, None, t[peak]), _cross(t, extra, extra[peak] / 2, t[peak])
    if first is not None and last is not None:
        out["FWHM_s"] = last - first
    return out, extra


def see_result(directory, measurement):
    table = _table(directory, measurement["prefix"] + ".dat")
    t, dt = _time(table)
    if len(t) < 5:
        return {"status": "no_curve", "points": len(t)}
    current = _column(table, measurement["y"])
    out, extra = _spike(t, dt, current)
    out = {"status": "curve_ready", "points": len(t), "I_dark_A": abs(float(current[0])), **out, "kcl_error": _kcl(table)}
    log = _log(directory)
    created = re.search(r"Particle creates ([\d.eE+-]+) C", log)
    notes = []
    if created and float(created[1]) > 0:
        out["Q_created_C"] = float(created[1])
        out["collected"] = out["Q_coll_C"] / out["Q_created_C"]
    elif "does not hit device" in log:
        out["status"] = "track_misses_the_device"
    if extra[-1] > 0.01 * out["I_peak_A"]:
        notes.append("the current has not decayed at t.stop: the collected charge is a lower limit")
    if notes:
        out["note"] = "; ".join(notes)
    return out


# ---- light

def optical_cards(values, number, magnitude, fmt):
    """Light from above on the device at a bias: the steady photocurrent, then a light pulse. Genius traces the rays
    through the device with the refractive index of each material."""
    from electrical import IDENTIFIER
    contact, = _identifiers(values, ("contact",), IDENTIFIER)
    prefix = _prefix(values)
    bias, ramp = number("bias"), magnitude("ramp_step")
    wavelength, intensity = magnitude("wavelength"), magnitude("intensity")
    if not 0.2 <= wavelength <= 1.2:
        raise ValueError("Enter a wavelength between 0.2 and 1.2 um.")
    on, edge = magnitude("t_on"), _optional(values, "t_edge", magnitude, magnitude("t_on") / 100)
    delay = edge
    end = delay + 2 * edge + on
    stop = _optional(values, "t_stop", magnitude, end + on)
    if stop <= end:
        raise ValueError(f"t.stop must be after the end of the light pulse at {fmt(end)} s.")
    longest = _optional(values, "dt_max", magnitude, stop / 100)
    meta = {"kind": OPTICAL, "prefix": prefix, "contact": contact, "bias_V": bias, "wavelength_um": wavelength,
            "intensity_W_cm2": intensity, "times": [delay, edge, on], "x": "Time [s]", "y": f"I({contact}) [A]",
            "curves": [{"name": f"I({contact})", "file": prefix + ".dat"}]}
    cards = ["SOLVE Type=Equilibrium"]
    _ramp(cards, contact, 0, bias, ramp, prefix + "_dark", fmt)
    if not bias:
        cards.append(f"SOLVE Type=DCSWEEP VScan={contact} VStart=0 VStep=0.01 VStop=0 out.prefix={prefix}_dark")
    cards += [f"ENVELOP Type=Pulse ID=L_pulse TDelay={fmt(delay)} Tr={fmt(edge)} Tf={fmt(edge)} Pw={fmt(on)} Pr=1",
              f"RAYTRACE Lambda={fmt(wavelength)} Intensity={fmt(intensity)} k.phi=0 k.theta=0 e.phi=90 e.theta=0 "
              f"Ray.Distance={fmt(RAY_DISTANCE)} Envelop=L_pulse",
              f"SOLVE Type=DCSWEEP VScan={contact} VStart={fmt(bias)} VStep=0.01 VStop={fmt(bias)} optical.gen=true "
              f"out.prefix={prefix}_light", f"EXPORT VTKFile={prefix}_final.vtu"]
    # the pulse starts from the dark state
    cards.append(f"SOLVE Type=DCSWEEP VScan={contact} VStart={fmt(bias)} VStep=0.01 VStop={fmt(bias)} out.prefix={prefix}_off")
    _hold(cards, {contact: bias}, fmt)
    cards += [TRANSIENT_METHOD, _solve(edge / 20, longest, stop, prefix, fmt, " optical.gen=true")]
    return _deck(meta, cards)


def optical_result(directory, measurement):
    prefix = measurement["prefix"]
    table = _table(directory, prefix + ".dat")
    t, dt = _time(table)
    if len(t) < 5:
        return {"status": "no_curve", "points": len(t)}
    dark, light = (float(_column(_table(directory, f"{prefix}_{part}.dat"), measurement["y"])[-1]) for part in ("dark", "light"))
    photo = light - dark
    out = {"status": "curve_ready", "points": len(t), "I_dark_A": abs(dark), "I_photo_A": abs(photo)}
    log = _log(directory)
    found = {name: re.search(rf"{text}\s*:\s*([\d.eE+-]+) W", log) for name, text in
             (("P_light_W", r"Incident ray[^\n:]*power"), ("absorbed", "Absorbed power"))}
    if found["P_light_W"] and float(found["P_light_W"][1]) > 0:
        power = out["P_light_W"] = float(found["P_light_W"][1])
        out["responsivity_A_W"] = abs(photo) / power
        out["QE"] = out["responsivity_A_W"] * 1.239842 / measurement["wavelength_um"]
        if found["absorbed"]:
            out["absorbed"] = float(found["absorbed"][1]) / power
    delay, edge, on = measurement["times"]
    current = _column(table, measurement["y"])
    _, rise = _edges(t, current, dark, light, delay, delay + edge + on)
    top = float(current[t <= (delay + edge + on) * (1 + 1e-9)][-1])
    _, fall = _edges(t, current, top, dark, delay + edge + on, None)
    if out.get("absorbed", 1.0) < 1e-6:        # the edges are those of the numerical noise
        out["note"] = "no light enters the device: a contact or metal covers its whole surface"
        return out
    if rise is not None:
        out["t_rise_s"] = rise
    else:
        out["note"] = "the current has not reached 90 % of its steady value in the pulse: raise t.on"
    if fall is not None:
        out["t_fall_s"] = fall
    return out


# ---- inverter

def inverter_cards(values, number, magnitude, fmt):
    """The transistor with a load resistor to the supply and a capacitor at its output: transfer curve and switching."""
    from electrical import IDENTIFIER
    drain, gate, source = _identifiers(values, ("drain", "gate", "source"), IDENTIFIER)
    if len({name.casefold() for name in (drain, gate, source)}) != 3:
        raise ValueError("The drain, gate, and source labels must be distinct.")
    prefix = _prefix(values)
    vdd, load, cap = number("vdd"), magnitude("load"), _optional(values, "cap", number, 0.0)
    if vdd == 0:
        raise ValueError("Enter a supply voltage (vdd) that is not zero.")
    if cap < 0:
        raise ValueError("Enter a load capacitance (cap) of 0 or more.")
    step = magnitude("sweep_step")
    edge = magnitude("t_edge")
    # the output rises through the load: three time constants of it and an estimate of the device's own capacitance
    hold = _optional(values, "t_hold", magnitude, max(5 * load * (cap + 2e-15), 20 * edge))
    stop = 3 * edge + 2 * hold
    longest = _optional(values, "dt_max", magnitude, stop / 100)
    meta = {"kind": INVERTER, "prefix": prefix, "drain": drain, "gate": gate, "source": source, "vdd_V": vdd, "load_ohm": load,
            "cap_F": cap, "times": [edge, edge, hold, edge], "circuit": {"contact": drain, "Res": load, "Cap": cap},
            "x": f"Vapp({gate}) [V]", "y": f"P({drain}) [V]",
            "curves": [{"name": "Vout", "file": prefix + ".dat"}]}
    cards = ["SOLVE Type=Equilibrium"]
    _ramp(cards, drain, 0, vdd, max(step, abs(vdd) / 20), prefix + "_supply", fmt)
    _ramp(cards, gate, 0, vdd, step, prefix, fmt)
    cards.append(f"EXPORT VTKFile={prefix}_final.vtu")
    _ramp(cards, gate, vdd, 0, max(step, abs(vdd) / 20), prefix + "_return", fmt)
    _hold(cards, {drain: vdd}, fmt)
    cards += _pulse("V_in", gate, 0, vdd, edge, edge, hold, edge, fmt)
    cards += [TRANSIENT_METHOD, _solve(edge / 50, longest, stop, prefix + "_pulse", fmt, f" VStepMax={fmt(abs(vdd) / PULSE_STEPS)}")]
    return _deck(meta, cards)


def add_circuit(head, measurement):
    """The load of an inverter on the drain's contact card. The contact's own resistance is in series with it."""
    circuit = measurement.get("circuit")
    if not circuit:
        return head
    pattern = re.compile(rf"^((?:CONTACT|BOUNDARY)\b(?=.*\bID={re.escape(circuit['contact'])}(?:\s|$)).*?\bRes=)(\S+)(\s+Cap=)\S+",
                         flags=re.M | re.I)

    def loaded(match):
        measurement["contact_res_ohm"] = float(match[2])
        return f"{match[1]}{circuit['Res'] + float(match[2]):.12g}{match[3]}{circuit['Cap']:.12g}"
    head, found = pattern.subn(loaded, head, count=1)
    if not found:
        raise ValueError(f"The deck has no contact {circuit['contact']} for the inverter's load.")
    return head


def inverter_result(directory, measurement):
    import numpy as np
    prefix, drain, gate = measurement["prefix"], measurement["drain"], measurement["gate"]
    vdd, sign = abs(measurement["vdd_V"]), copysign(1.0, measurement["vdd_V"])
    table = _table(directory, prefix + ".dat")
    vin = sign * _column(table, f"Vapp({gate}) [V]")
    current = _column(table, f"I({drain}) [A]")
    # Vout is between the load and the contact resistance; the contact voltage is behind both
    supply = _column(table, f"Vapp({drain}) [V]")
    vout = sign * (supply - measurement["load_ohm"] * current)
    out = {"status": "curve_ready", "points": len(vin), "VOH_V": float(vout[0]), "VOL_V": float(vout[-1])}
    middle = _cross(vin, vout - vin, 0.0)
    if middle is not None:
        out["VM_V"] = middle
    gain = np.gradient(vout, vin)
    out["gain_max"] = float(-gain.min())
    notes = []
    below = np.flatnonzero(gain < -1)
    if len(below) and below[0] > 0 and below[-1] + 1 < len(vin):
        first, last = below[0], below[-1]
        between = lambda a, b: vin[a] + (vin[b] - vin[a]) * (-1 - gain[a]) / (gain[b] - gain[a])  # noqa: E731
        low, high = float(between(first - 1, first)), float(between(last, last + 1))
        out.update(VIL_V=low, VIH_V=high, NML_V=low - out["VOL_V"], NMH_V=out["VOH_V"] - high)
    else:
        notes.append("the gain does not pass 1 twice: no noise margins (a larger load resistor makes the inverter stronger)")
    out["P_static_W"] = float(np.abs(supply * current)[-1])
    pulse = directory / f"{prefix}_pulse.dat"
    if pulse.is_file():
        table = _table(directory, pulse.name)
        t, dt = _time(table)
        if len(t) > 5:
            delay, rise, hold, fall = measurement["times"]
            contact = sign * _column(table, f"P({drain}) [V]")
            high, low, half = out["VOH_V"], out["VOL_V"], vdd / 2
            to_low = _cross(t, contact, half, delay)
            to_high = _cross(t, contact, half, delay + rise + hold)
            if to_low is not None and to_low < delay + rise + hold:
                out["tpHL_s"] = to_low - (delay + rise / 2)
            if to_high is not None:
                out["tpLH_s"] = to_high - (delay + rise + hold + fall / 2)
            if "tpHL_s" in out and "tpLH_s" in out:
                out["tpd_s"] = 0.5 * (out["tpHL_s"] + out["tpLH_s"])
            if abs(contact[-1] - high) > 0.05 * abs(high - low):
                notes.append("the output has not come back at the end of the pulse: raise t.hold")
            through = (measurement["vdd_V"] - sign * contact) / (measurement["load_ohm"] + measurement.get("contact_res_ohm", 0.0))
            out["E_supply_J"] = float((measurement["vdd_V"] * through * dt).sum())
            report = {"kind": INVERTER, "prefix": prefix + "_pulse", "x": "Time [s]", "y": f"P({drain}) [V]", "y_label": "V [V]", "expected_curves": 2,
                      "simulator_status": "Completed",
                      "curves": [{"name": "Vin", "file": pulse.name, "y": f"Vapp({gate}) [V]"},
                                 {"name": "Vout", "file": pulse.name, "y": f"P({drain}) [V]"}]}
            path = directory / f"{prefix}_pulse.measurement.json"
            path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
            measurement["reports"] = [{"label": "Switching", "file": path.name}]
    if notes:
        out["note"] = "; ".join(notes)
    return out


CARDS = {TRANSIENT: transient_cards, SEE: see_cards, OPTICAL: optical_cards, INVERTER: inverter_cards}
RESULTS = {TRANSIENT: transient_result, SEE: see_result, OPTICAL: optical_result, INVERTER: inverter_result}
