"""Hysteresis and ageing of a transistor, and breakdown of its gate oxide.

* hysteresis: the gate goes up and down at given rates; traps that follow with a delay shift the two branches.
* bti (negative bias temperature stress), hci (hot carriers): the device is stressed at one operating point, Genius puts
  the damage of a time on every node of the gate interface from the field and the hot carriers there (AGING card), and the
  transfer curve is measured again. hci also gives how much faster the damage grows at the stress voltage than at the supply.
* tddb: the life of the oxide at stress voltages, from the field at every node of the gate interface.

The laws and their constants are below. What they were compared with, and how far they are off: the report
suprem4/doc/traps_reliability_20261231.md. In short: fitted to published samples that differ by a factor of two (bti) to
twenty (tddb) from one laboratory to the next, so a prediction for a process needs its own constants (the keys of the cards).
"""

from __future__ import annotations

import json
from math import copysign, exp, log

from curves import read_table
import time_tests

HYSTERESIS = "Hysteresis (gate up and down)"
BTI = "Bias temperature stress (NBTI)"
HCI = "Hot-carrier stress"
TDDB = "Oxide breakdown (TDDB)"
KINDS = (HYSTERESIS, BTI, HCI, TDDB)

KB = 8.617333e-5                  # eV/K
TEN_YEARS = 3.156e8               # s
MAX_TIMES, MAX_RATES, MAX_LEVELS = 12, 8, 12

# NBTI (Ogawa and Shiono, Phys. Rev. B 51, 4218 (1995)), with E in MV/cm, t in s and the oxide thickness in nm:
#   fixed charge    dNf  = NF E^1.5 t^0.14 exp(-0.15 eV/kT)
#   interface traps dNit = NIT E^1.5 t^0.25 exp(-0.20 eV/kT) / t_ox        (cm^-2)
# The two prefactors are fitted to six sets of 2.2-2.7 nm oxides from five laboratories
NF, NF_TIME, NF_EA = 1.35e11, 0.14, 0.15
NIT, NIT_TIME, NIT_EA = 2.2e12, 0.25, 0.20
NBTI_FIELD = 1.5

# Hot carriers: dNit = HC_RATE (K t)^HC_POWER. K: the lucky electrons that reach the interface (A/cm), the integral of
# J exp(-HC_ENERGY/(HC_LAMBDA F)) exp(-distance/HC_REACH)/HC_REACH over the silicon, F: force of the quasi-Fermi level (Genius, aging.cc).
# From one NMOS, 15 nm oxide, 0.7 um (Aminzadeh, Oregon State 1993): the rate from the loss of current at VG = 1.5 V, the power from
# its growth with time, the reach (cm) from the shift of VT. The mean free path (cm) fits the 50 measured substrate currents of the
# same transistors better than that of bulk silicon (10.6 nm); 3.7 eV from the literature
HC_RATE, HC_POWER, HC_ENERGY, HC_LAMBDA, HC_REACH = 7.6e12, 0.22, 3.7, 6.8e-7, 1.2e-6
# The holes of a PMOS have a shorter free path, by the ratio of Genius' two values for impact ionization (6.32e-7 and 1.045e-6 cm).
# No measurement of a PMOS backs the law: its place of the damage is an estimate, and it gives no life
HC_LAMBDA_HOLES = 0.605 * HC_LAMBDA

# Median life (s) of an oxide of 1e-3 cm^2 at the field E (MV/cm), from 22 nm oxide at 125-400 C:
#   E model    ln t = TDDB_E[0] + (TDDB_E[1] - TDDB_E[2] E)/kT
#   1/E model  ln t = TDDB_1E[0] + TDDB_1E[1]/E (1 + TDDB_1E[2]/kB (1/T - 1/300 K))
TDDB_E = (-9.356, 1.7901, 0.1225)
TDDB_1E = (-11.299, 247.2, 0.0237)
TDDB_AREA = 1e-3                  # cm^2; that of a similar experiment, the paper does not give it


def nbti(time, temperature, nf=NF, nit=NIT):
    """(fixed charge, interface traps x nm of oxide) in cm^-2 after a time at 1 MV/cm"""
    kt = KB * temperature
    return nf * time**NF_TIME * exp(-NF_EA / kt), nit * time**NIT_TIME * exp(-NIT_EA / kt)


def median_life(model, field, temperature):
    """Median life in s of TDDB_AREA at a field in MV/cm, model "e" or "1/e\""""
    if model == "e":
        a, h, p = TDDB_E
        power = a + (h - p * field) / (KB * temperature)
    else:
        a, g, d = TDDB_1E
        power = a + g / field * (1 + d / KB * (1 / temperature - 1 / 300))
    return exp(min(power, 600.0))


def device_life(model, fields, areas, temperature, slope):
    """t63 (s) of an oxide whose pieces (cm^2) have different fields: the weakest piece breaks first (Weibull)."""
    logs = [log(area / TDDB_AREA) - slope * log(median_life(model, field, temperature) * log(2) ** (-1 / slope))
            for field, area in zip(fields, areas) if field > 0 and area > 0]
    top = max(logs)
    return exp(-(top + log(sum(exp(x - top) for x in logs))) / slope)


class _Bias:
    """Writes the ramps of a test and remembers where each contact is."""

    def __init__(self, cards, ramp, fmt):
        self.cards, self.ramp, self.fmt, self.at = cards, ramp, fmt, {}

    def go(self, contact, value, output, step=None):
        time_tests._ramp(self.cards, contact, self.at.get(contact, 0.0), value, step or self.ramp, output, self.fmt)
        self.at[contact] = value


def _numbers(values, name, label, limit, positive=True):
    from electrical import number_list
    found = number_list(values.get(name), label, limit)
    if positive and any(value <= 0 for value in found):
        raise ValueError(f"The {label} must be positive.")
    return found


def _mos(values):
    from electrical import IDENTIFIER
    names = time_tests._identifiers(values, ("drain", "gate", "source"), IDENTIFIER)
    if len({name.casefold() for name in names}) != 3:
        raise ValueError("The drain, gate, and source labels must be distinct.")
    return names


def _window(number):
    start, stop, vds = number("start"), number("stop"), number("drain_bias")
    if start == stop:
        raise ValueError("The VGS start and stop must differ.")
    if vds == 0:
        raise ValueError("Use a nonzero VDS to measure VT.")
    return start, stop, vds


def _times(values):
    """The stress times in rising order, with ten years."""
    return sorted({*_numbers(values, "times", "stress times", MAX_TIMES), TEN_YEARS})


def time_name(seconds):
    if seconds == TEN_YEARS:
        return "10 years"
    for unit, size in (("d", 86400), ("h", 3600)):
        if seconds >= size and seconds % size == 0 and seconds / size < 1000:
            return f"{seconds / size:g} {unit}"
    return f"{seconds:g} s"


# ---- hysteresis

def hysteresis_cards(values, number, magnitude, fmt):
    """The gate from start to stop and back at each rate, after a steady state at the start."""
    drain, gate, source = _mos(values)
    prefix = time_tests._prefix(values)
    start, stop, vds = _window(number)
    step, ramp = magnitude("sweep_step"), magnitude("ramp_step")
    rates = sorted(_numbers(values, "rates", "rates (V/s)", MAX_RATES))
    if not rates:
        raise ValueError("Enter the rates (rates=) of the gate voltage in V/s.")
    span = abs(stop - start)
    meta = {"kind": HYSTERESIS, "prefix": prefix, "drain": drain, "gate": gate, "source": source, "Vds_V": vds,
            "direction": 1 if stop > start else -1, "criterion_A": magnitude("criterion"), "rates": rates,
            "x": f"Vapp({gate}) [V]", "y": f"I({drain}) [A]", "curves": []}
    cards = ["SOLVE Type=Equilibrium"]
    bias = _Bias(cards, ramp, fmt)
    bias.go(drain, vds, prefix + "_drain")
    bias.go(gate, start, prefix + "_gate")
    time_tests._hold(cards, {drain: vds}, fmt)
    for index, rate in enumerate(rates, 1):
        time, name = span / rate, f"{prefix}_r{index:02}"
        if index > 1:            # the traps come back to the steady state of the start
            cards.append(f"SOLVE Type=DCSWEEP VScan={gate} VStart={fmt(start)} VStep={fmt(copysign(step, stop - start))} "
                         f"VStop={fmt(start)} out.prefix={name}_start")
        cards += [f"VSOURCE Type=VPULSE ID=V_up_{index} Tdelay=0 Tr={fmt(time)} Tf={fmt(time)} Pw={fmt(time / 1000)} Pr={fmt(10 * time)} "
                  f"Vlo={fmt(start)} Vhi={fmt(stop)}", f"ATTACH Electrode={gate} VApp=V_up_{index}",
                  time_tests.TRANSIENT_METHOD,
                  time_tests._solve(time / 1000, time * step / span, 2.001 * time, name, fmt, f" VStepMax={fmt(step)}")]
        meta["curves"].append({"name": f"{rate:g} V/s", "file": name + ".dat"})
    return time_tests._deck(meta, cards)


def _crossing(volts, currents, criterion):
    """Gate voltage at which a branch passes the criterion, on the logarithm of the current."""
    for v0, v1, i0, i1 in zip(volts, volts[1:], currents, currents[1:]):
        if min(i0, i1) > 0 and (i0 < criterion) != (i1 < criterion):
            return float(v0 + (v1 - v0) * (log(criterion) - log(i0)) / (log(i1) - log(i0)))
    return None


def hysteresis_result(directory, measurement):
    import numpy as np
    gate, drain, source = (measurement[name] for name in ("gate", "drain", "source"))
    rows, kcl, fast = [], 0.0, set()
    for rate, curve in zip(measurement["rates"], measurement["curves"]):
        table = time_tests._table(directory, curve["file"])
        volts = time_tests._column(table, f"Vapp({gate}) [V]")
        # half the difference: the charging current of the gate goes to drain and source alike and drops out
        current = np.abs(time_tests._column(table, f"I({drain}) [A]") - time_tests._column(table, f"I({source}) [A]")) / 2
        turn = int((measurement["direction"] * volts).argmax())
        up = _crossing(volts[:turn + 1], current[:turn + 1], measurement["criterion_A"])
        down = _crossing(volts[turn:], current[turn:], measurement["criterion_A"])
        kcl = max(kcl, time_tests._kcl(table))
        if up is not None and down is not None:
            if abs(time_tests._column(table, f"I({gate}) [A]")).max() > measurement["criterion_A"]:
                fast.add(rate)          # the two halves of the charging current differ a little: a window without any trap
            rows.append((rate, up, down, 1000 * measurement["direction"] * (down - up)))
    if not rows:
        return {"status": "criterion_not_reached", "criterion_A": measurement["criterion_A"]}
    largest = max([row for row in rows if row[0] not in fast] or rows, key=lambda row: abs(row[3]))
    name = f"{measurement['prefix']}_window"
    _write(directory, measurement, name, "Window", ["Rate [V/s]", "VT up [V]", "VT down [V]", "Window [mV]"], rows, HYSTERESIS,
           "Window [mV]")
    note = {"note": f"from {min(fast):g} V/s on the charging current of the gate exceeds the current criterion: part of that window is not from "
                    "traps. Use a larger criterion="} if fast else {}
    return {"status": "curve_ready", "points": len(rows), "VT_V": rows[0][1], "criterion_A": measurement["criterion_A"],
            "Vds_V": measurement["Vds_V"], "window_mV": largest[3], "window_rate_V_s": largest[0], "kcl_error": kcl, **note,
            "per_rate": [{"rate_V_s": r, "VT_up_V": a, "VT_down_V": b, "window_mV": w} for r, a, b, w in rows]}


def _write(directory, measurement, name, label, columns, rows, kind, y, y_label=None):
    """A table of results, with a plot of its column y against the first."""
    lines = [",".join(columns), *(",".join("" if value is None else f"{value:.8g}" for value in row) for row in rows)]
    (directory / f"{name}.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    wanted = [y] if isinstance(y, str) else y
    report = {"kind": kind, "prefix": name, "x": columns[0], "y": wanted[0], "y_label": y_label or wanted[0], "log_x": columns[0].startswith(("Time", "Rate")), "log_y": "[s]" in wanted[0],
              "expected_curves": len(wanted), "simulator_status": "Completed",
              "curves": [{"name": column.rpartition(" [")[0] or column, "file": f"{name}.csv", "y": column} for column in wanted]}
    path = directory / f"{name}.measurement.json"
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    measurement.setdefault("reports", []).append({"label": label, "file": path.name})


# ---- ageing

def _ageing(kind, values, number, magnitude):
    drain, gate, source = _mos(values)
    start, stop, vds = _window(number)
    return {"kind": kind, "prefix": time_tests._prefix(values), "drain": drain, "gate": gate, "source": source, "Vds_V": vds,
            "direction": 1 if stop > start else -1, "criterion_A": magnitude("criterion"), "times": _times(values),
            "temperature_K": float(values.get("ambient") or 300.0), "x": f"Vapp({gate}) [V]", "y": f"I({drain}) [A]", "curves": []}


def bti_cards(values, number, magnitude, fmt):
    """Transfer curve, stress at a gate voltage with the other contacts at 0 V, and the curve after each time."""
    meta = _ageing(BTI, values, number, magnitude)
    drain, gate, prefix = meta["drain"], meta["gate"], meta["prefix"]
    start, stop, step = number("start"), number("stop"), magnitude("sweep_step")
    stress = number("gate_stress")
    if stress >= 0:
        raise ValueError("vgs.stress is negative: the law is that of negative bias stress (NBTI), which hurts a PMOS. Positive "
                         "bias stress has no model here; on SiO2 it does little.")
    meta.update(stress_V=stress, limit_V=magnitude("limit"))
    nf, nit = (time_tests._optional(values, name, number, default) for name, default in (("nf", NF), ("nit", NIT)))
    if nf < 0 or nit < 0:
        raise ValueError("The prefactors nf= and nit= are 0 or more.")
    cards = ["SOLVE Type=Equilibrium"]
    bias = _Bias(cards, magnitude("ramp_step"), fmt)
    bias.go(gate, start, prefix + "_ramp")
    bias.go(drain, meta["Vds_V"], prefix + "_ramp")
    bias.go(gate, stop, prefix + "_fresh", step)
    bias.go(drain, 0.0, prefix + "_ramp")
    bias.go(gate, stress, prefix + "_ramp")
    cards.append(f"AGING Type=Stress out.prefix={prefix}_stress")
    near = min((start, stop), key=lambda value: abs(value - stress))
    bias.go(gate, near, prefix + "_ramp")
    bias.go(drain, meta["Vds_V"], prefix + "_ramp")
    meta["curves"].append({"name": "fresh", "file": prefix + "_fresh.dat"})
    for index, time in enumerate(meta["times"], 1):
        name = f"{prefix}_t{index:02}"
        fixed, traps = nbti(time, meta["temperature_K"], nf, nit)
        cards.append(f"AGING Type=Damage Nf={fmt(fixed)} Nf.Power={NBTI_FIELD} Nit={fmt(traps)} Nit.Power={NBTI_FIELD} Nit.Tox=1 "
                     f"out.prefix={name}_damage")
        bias.go(gate, start if bias.at[gate] == stop else stop, name, step)
        meta["curves"].append({"name": time_name(time), "file": name + ".dat"})
    return time_tests._deck(meta, cards)


def hci_cards(values, number, magnitude, fmt):
    """Transfer curve and saturation current forward and with source and drain exchanged, before and after the stress."""
    meta = _ageing(HCI, values, number, magnitude)
    drain, gate, source, prefix = meta["drain"], meta["gate"], meta["source"], meta["prefix"]
    start, stop, step, vds = number("start"), number("stop"), magnitude("sweep_step"), meta["Vds_V"]
    high, stress, gate_stress = number("drain_bias_high"), number("drain_stress"), number("gate_stress")
    if not (high * vds > 0 and stress * vds > 0) or not abs(vds) < abs(high) < abs(stress):
        raise ValueError("vds, vds.high (the supply) and vds.stress have one sign and grow in this order.")
    rate, power = (magnitude(name) if (values.get(name) or "").strip() else default for name, default in (("rate", HC_RATE), ("power", HC_POWER)))
    loss, after = (magnitude(name) if (values.get(name) or "").strip() else None for name in ("measured_loss", "measured_time"))
    if (loss is None) != (after is None):
        raise ValueError("Give the measured loss of current (measured=, in %) and its stress time (measured.time=) together.")
    keep = (f"AGING Type=Stress HC.Energy={HC_ENERGY} HC.Lambda={fmt(HC_LAMBDA if vds > 0 else HC_LAMBDA_HOLES)} HC.Reach={fmt(HC_REACH)} "
            f"out.prefix={prefix}")
    meta.update(stress_V=stress, gate_stress_V=gate_stress, Vdd_V=high, limit_pct=magnitude("limit"), power=power, measured_pct=loss,
                measured_s=after, saturation=[])
    cards = ["SOLVE Type=Equilibrium"]
    bias = _Bias(cards, magnitude("ramp_step"), fmt)
    bias.go(gate, start, prefix + "_ramp")
    bias.go(drain, vds, prefix + "_ramp")

    def saturation(name):         # from and to the drain at vds
        bias.go(drain, high, name + "_forward")
        bias.go(drain, 0.0, prefix + "_ramp")
        bias.go(source, high, name + "_reverse")
        bias.go(source, 0.0, prefix + "_ramp")
        bias.go(drain, vds, prefix + "_ramp")
        meta["saturation"].append([name + "_forward.dat", name + "_reverse.dat"])

    def measure(name, label):
        if bias.at[gate] == start:
            bias.go(gate, stop, name, step)
            saturation(name)
        else:
            saturation(name)
            bias.go(gate, start, name, step)
        meta["curves"].append({"name": label, "file": name + ".dat"})
    measure(prefix + "_fresh", "fresh")
    bias.go(gate, gate_stress, prefix + "_ramp")
    bias.go(drain, high, prefix + "_ramp")
    cards.append(f"{keep}_supply")
    bias.go(drain, stress, prefix + "_ramp")
    cards.append(f"{keep}_stress")
    bias.go(drain, vds, prefix + "_ramp")
    bias.go(gate, stop, prefix + "_ramp")
    for index, time in enumerate(meta["times"], 1):
        name = f"{prefix}_t{index:02}"
        cards.append(f"AGING Type=Damage HC.Rate={fmt(rate * time**power)} HC.Power={fmt(power)} out.prefix={name}_damage")
        measure(name, time_name(time))
    return time_tests._deck(meta, cards)


def _life(times, damage, limit):
    """Time at which the damage reaches the limit, on a double logarithmic scale; None: not within the times."""
    points = [(t, abs(d)) for t, d in zip(times, damage) if d]
    for (t0, d0), (t1, d1) in zip(points, points[1:]):
        if d0 < limit <= d1:
            return exp(log(t0) + log(t1 / t0) * log(limit / d0) / log(d1 / d0))
    return None


def _power(times, damage):
    """Exponent of the time over all times."""
    points = [(log(t), log(abs(d))) for t, d in zip(times, damage) if d and abs(d) > 1e-12]
    if len(points) < 3:
        return None
    mx, my = (sum(p[k] for p in points) / len(points) for k in (0, 1))
    return sum((x - mx) * (y - my) for x, y in points) / sum((x - mx) ** 2 for x, _ in points)


def _aged(directory, measurement):
    """{number: metrics} of the curves that Genius finished: 0 the fresh one, k that after the k-th stress time."""
    from electrical import transfer_metrics
    tables = {}
    for k in range(len(measurement["times"]) + 1):
        try:
            table = read_table(directory / (f"{measurement['prefix']}_" + (f"t{k:02}.dat" if k else "fresh.dat")))
            volts = time_tests._column(table, measurement["x"])
            tables[k] = table, float(volts.max() - volts.min())
        except (OSError, ValueError):
            continue
    whole = max((span for _, span in tables.values()), default=0.0)
    return {k: transfer_metrics(*table, measurement) for k, (table, span) in tables.items() if span > 0.999 * whole}


def _largest_damage(directory, measurement, k):
    """(fixed charge, interface traps) in cm^-2 of the worst node after the k-th stress time"""
    table = time_tests._table(directory, f"{measurement['prefix']}_t{k:02}_damage.dat")
    return tuple(float(time_tests._column(table, column).max()) for column in ("dNf [cm-2]", "dNit [cm-2]"))


def _common(directory, measurement, finished=None):
    """What bti and hci share: (results, {k: (time, VT shift in mV, VT lin shift in mV, gm change in %, current change in %)}, notes)
    of the stress times whose curves are whole. finished: the numbers of those whose other curves are."""
    found = {k: m for k, m in _aged(directory, measurement).items() if finished is None or k in finished}
    if 0 not in found or len(found) < 2:
        return {"status": "no_curve"}, {}, []
    times, fresh = measurement["times"], found[0]
    ready = TEN_YEARS in [times[k - 1] for k in found if k]
    missing = [time_name(time) for k, time in enumerate(times, 1) if k not in found]
    notes = [f"Genius did not finish the curves after {', '.join(missing)} of stress"] if missing else []
    out = {"status": "curve_ready" if ready else "stopped_early", "points": len(found), "criterion_A": measurement["criterion_A"], "Vds_V": measurement["Vds_V"],
           "T_K": measurement["temperature_K"], "stress_V": measurement["stress_V"]}
    out.update({key: fresh[key] for key in ("VT_V", "VT_lin_V", "gm_max_S", "Ion_A") if key in fresh})
    difference = lambda m, key, scale=1000.0: scale * (m[key] - fresh[key]) if key in m and key in fresh else None  # noqa: E731
    change = lambda m, key: 100 * (m[key] / fresh[key] - 1) if key in m and fresh.get(key) else None  # noqa: E731
    rows = {k: (times[k - 1], difference(m, "VT_V"), difference(m, "VT_lin_V"), change(m, "gm_max_S"), change(m, "Ion_A"))
            for k, m in found.items() if k}
    return out, rows, notes


def _after_ten_years(rows):
    """(number, row) of the 10 years, None without its curve"""
    return next(((k, row) for k, row in rows.items() if row[0] == TEN_YEARS), None)


def bti_result(directory, measurement):
    out, rows, notes = _common(directory, measurement)
    if not rows:
        return out
    # one definition of VT for the whole series
    column = 1 if all(row[1] is not None for row in rows.values()) else 2
    if column == 2:
        notes.append("not every curve crosses the current criterion: the shifts are those of the linear threshold")
    times, shift = [row[0] for row in rows.values()], [row[column] for row in rows.values()]
    table = time_tests._table(directory, measurement["prefix"] + "_stress.dat")
    out["E_ox_MV_cm"] = float(abs(time_tests._column(table, "E_ox [V/cm]")).max()) / 1e6
    if last := _after_ten_years(rows):
        k, row = last
        fixed, traps = _largest_damage(directory, measurement, k)
        out.update({"dVT_mV": row[column], "dgm_pct": row[3], "dIon_pct": row[4], "dNf_cm2": fixed, "dNit_cm2": traps})
    power = _power(times, shift)
    if power is not None:
        out["n_time"] = power
    life = _life(times, shift, 1000 * measurement["limit_V"])
    _lifetime(out, notes, life, times, shift, 1000 * measurement["limit_V"], f"|dVT| = {1000 * measurement['limit_V']:g} mV")
    if notes:
        out["note"] = "; ".join(notes)
    _write(directory, measurement, f"{measurement['prefix']}_shift", "Shift against time",
           ["Time [s]", "dVT [mV]", "dVT (linear) [mV]", "dgm [%]", "dID [%]"], list(rows.values()), BTI, ("dVT [mV]", "dVT (linear) [mV]")[column - 1])
    return {key: value for key, value in out.items() if value is not None}


def _lifetime(out, notes, life, times, damage, limit, what):
    """The life, or why there is none: only what the finished curves show"""
    if life is not None:
        out["lifetime_s"] = life
    elif None in damage:
        notes.append(f"{what}: no threshold in some curves, so no life")
    elif abs(damage[0]) >= limit:
        notes.append(f"{what} is reached before {time_name(times[0])}")
    else:
        notes.append(f"{what} is not reached in {time_name(times[-1])}")


def _hottest(directory, name):
    """(hot carriers in A/cm, the field that heated them in V/cm, x in um) where most of them reach the interface"""
    table = time_tests._table(directory, name)
    hot, heat, x = (time_tests._column(table, column) for column in ("I_hot [A/cm]", "F_hot [V/cm]", "x [um]"))
    at = int(hot.argmax())
    return float(hot[at]), float(heat[at]), float(x[at])


def hci_result(directory, measurement):
    drive = {}
    for k, files in enumerate(measurement["saturation"]):
        pair = []
        for file, contact in zip(files, (measurement["drain"], measurement["source"])):
            try:
                table = time_tests._table(directory, file)
                if abs(time_tests._column(table, f"Vapp({contact}) [V]")[-1] - measurement["Vdd_V"]) < 1e-6:      # else it stopped on the way
                    pair.append(abs(float(time_tests._column(table, f"I({contact}) [A]")[-1])))
            except (OSError, ValueError, IndexError):
                continue
        if len(pair) == 2:
            drive[k] = pair
    out, rows, notes = _common(directory, measurement, drive)
    if not rows:
        return out
    change = lambda k, way: 100 * (drive[k][way] / drive[0][way] - 1)  # noqa: E731
    rows = {k: (*row, change(k, 0), change(k, 1)) for k, row in rows.items()}
    electrons = measurement["Vds_V"] > 0
    stressed, heat, x = _hottest(directory, measurement["prefix"] + "_stress.dat")
    supply, _, _ = _hottest(directory, measurement["prefix"] + "_supply.dat")
    out.update({"Idsat_A": drive[0][0], "F_heat_MV_cm": heat / 1e6, "x_damage_um": x, "n_time": measurement["power"]})
    if last := _after_ten_years(rows):
        k, row = last
        out.update({"dVT_mV": row[1], "dgm_pct": row[3], "dIdlin_pct": row[4], "dIdsat_pct": row[5], "dIdsat_rev_pct": row[6],
                    "dNit_cm2": _largest_damage(directory, measurement, k)[1]})
    if electrons and stressed > 0 and supply > 1e-290:
        out["life_ratio"] = stressed / supply
    if not electrons:
        notes.append("the law was fitted to an NMOS and no measurement backs it for a PMOS: no life is given, the density of the traps is a guess, "
                     "and electrons trapped in the oxide are not modelled")
    elif measurement["measured_pct"] and "life_ratio" in out:
        out["lifetime_s"] = measurement["measured_s"] * (measurement["limit_pct"] / measurement["measured_pct"]) ** (1 / measurement["power"]) * out["life_ratio"]
    else:
        notes.append("the losses of current are those of the transistor the law was fitted to, and were 2 to 5 times too large on a second "
                     "technology; a life needs one measured loss (measured=, measured.time=)")
    if electrons and abs(measurement["Vdd_V"]) < HC_ENERGY:
        notes.append(f"a supply of {abs(measurement['Vdd_V']):g} V cannot give a carrier {HC_ENERGY} eV in one pass, and the other ways it gets them "
                     "are not modelled: the real life is shorter than life_ratio says")
    if notes:
        out["note"] = "; ".join(notes)
    _write(directory, measurement, f"{measurement['prefix']}_shift", "Change against time",
           ["Time [s]", "dVT [mV]", "dVT (linear) [mV]", "dgm [%]", "dIDlin [%]", "dIDsat [%]", "dIDsat reversed [%]"], list(rows.values()), HCI,
           ["dIDlin [%]", "dIDsat [%]", "dIDsat reversed [%]"], "Change of the current [%]")
    return {key: value for key, value in out.items() if value is not None}


# ---- breakdown of the oxide

def tddb_cards(values, number, magnitude, fmt):
    """The field of the gate oxide at each stress voltage, the other contacts at 0 V."""
    from electrical import IDENTIFIER
    gate, = time_tests._identifiers(values, ("gate",), IDENTIFIER)
    prefix = time_tests._prefix(values)
    levels = sorted(_numbers(values, "levels", "gate stress voltages", MAX_LEVELS, positive=False), key=abs)
    if not levels or any(level * levels[0] <= 0 for level in levels):
        raise ValueError("Enter gate stress voltages (vgs.stress=) of one sign.")
    share = magnitude("share")
    if share >= 1e6:
        raise ValueError("ppm= is the share of failed devices in parts per million: below 1e6.")
    meta = {"kind": TDDB, "prefix": prefix, "gate": gate, "levels": levels, "slope": magnitude("slope"), "ppm": share,
            "width_um": magnitude("width"), "area_cm2": time_tests._optional(values, "area", magnitude, None),
            "temperature_K": float(values.get("ambient") or 300.0), "x": "x [um]", "y": "E_ox [V/cm]", "curves": []}
    cards = ["SOLVE Type=Equilibrium"]
    bias = _Bias(cards, magnitude("ramp_step"), fmt)
    for index, level in enumerate(levels, 1):
        name = f"{prefix}_v{index:02}"
        bias.go(gate, level, name + "_ramp")
        cards.append(f"AGING Type=Stress out.prefix={name}")
        meta["curves"].append({"name": f"VG = {fmt(level)} V", "file": name + ".dat"})
    return time_tests._deck(meta, cards)


def tddb_result(directory, measurement):
    temperature, slope = measurement["temperature_K"], measurement["slope"]
    early = (-log(1 - measurement["ppm"] * 1e-6)) ** (1 / slope)
    rows, thin = [], None
    for level, curve in zip(measurement["levels"], measurement["curves"]):
        table = time_tests._table(directory, curve["file"])
        field = abs(time_tests._column(table, "E_ox [V/cm]")) / 1e6
        areas = time_tests._column(table, "Length [um]") * measurement["width_um"] * 1e-8 * (field > 0)
        thickness = time_tests._column(table, "Insulator [nm]")
        thin = float(thickness[field > 0].min())
        own = float(areas.sum())
        if measurement["area_cm2"]:
            areas = areas * (measurement["area_cm2"] / own)
        life = [device_life(model, field, areas, temperature, slope) for model in ("e", "1/e")]
        rows.append((level, float(field.max()), life[0], life[1], life[0] * early, life[1] * early))
    first, whole = rows[-1], len(rows) == len(measurement["levels"])
    out = {"status": "curve_ready" if whole else "stopped_early", "points": len(rows), "T_K": temperature, "stress_V": first[0], "E_ox_MV_cm": first[1],
           "t63_E_s": first[2], "t63_1E_s": first[3], "t_ppm_E_s": first[4], "t_ppm_1E_s": first[5], "ppm": measurement["ppm"],
           "area_cm2": measurement["area_cm2"] or own}
    notes = []
    for key, column in (("V10y_E_V", 4), ("V10y_1E_V", 5)):
        for low, high in zip(rows, rows[1:]):
            if low[column] >= TEN_YEARS > high[column]:
                a, b = log(low[column]), log(high[column])
                out[key] = low[0] + (high[0] - low[0]) * (a - log(TEN_YEARS)) / (a - b)
    if not whole:
        notes.append(f"Genius stopped after VG = {first[0]:g} V")
    if "V10y_E_V" not in out:
        notes.append("the voltage for 10 years (E model) is outside " + ("vgs.stress" if whole else "the voltages it finished"))
    if thin is not None and thin < 5:
        notes.append(f"the oxide is {thin:.2g} nm: below about 5 nm life follows the gate voltage, and these laws do not hold")
    if notes:
        out["note"] = "; ".join(notes)
    _write(directory, measurement, f"{measurement['prefix']}_life", "Life against gate voltage",
           ["VG [V]", "E_ox [MV/cm]", "t63 E model [s]", "t63 1/E model [s]", f"t {measurement['ppm']:g} ppm E model [s]",
            f"t {measurement['ppm']:g} ppm 1/E model [s]"], rows, TDDB, ["t63 E model [s]", "t63 1/E model [s]"], "Time until 63 % fail [s]")
    return out


CARDS = {HYSTERESIS: hysteresis_cards, BTI: bti_cards, HCI: hci_cards, TDDB: tddb_cards}
RESULTS = {HYSTERESIS: hysteresis_result, BTI: bti_result, HCI: hci_result, TDDB: tddb_result}
