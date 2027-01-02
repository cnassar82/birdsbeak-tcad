"""Hysteresis and ageing of a transistor, and breakdown of its gate oxide.

* hysteresis: the gate goes up and down at given rates; traps that follow with a delay shift the two branches.
* bti (negative bias temperature stress), hci (hot carriers): the device is stressed at one operating point, Genius puts
  the damage of a time on every node of the gate interface from the field and the hot carriers there (AGING card), and the
  transfer curve is measured again. hci also gives how much longer the same loss of current takes at the supply.
* tddb: the life of the oxide at stress voltages, from the field at every node of the gate interface.

The laws and their constants are below. What they were compared with, and how far they are off: the report
suprem4/doc/traps_reliability_20261231.md. In short: fitted to published samples that differ by a factor of two (bti) to
twenty (tddb) from one laboratory to the next, so a prediction for a process needs its own constants (the keys of the cards).
"""

from __future__ import annotations

import json
from math import copysign, exp, inf, log, log1p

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
NIT_TOX = 1                       # power of 1 nm/t_ox

# Hot carriers: dNit = HC_RATE (K t)^HC_POWER. K: the lucky electrons that reach the interface (A/cm), the integral of
# J exp(-HC_ENERGY/(HC_LAMBDA F)) exp(-distance/HC_REACH)/HC_REACH over the silicon, F: force of the quasi-Fermi level, which the carriers
# take up and lose over HC_RELAX along their way (Genius, aging.cc): 65 nm, electrons in silicon (Slotboom et al., IEDM 1991), not fitted.
# From one NMOS, 15 nm oxide, 0.7 um (Aminzadeh, Oregon State 1993), refitted 2027-01-01: the rate and the mean free path (cm) from the
# loss of current after 10 stresses (VD 5.5 to 7.5 V, VG 1 to 3 V; the path from its growth with the drain voltage), the power from its
# growth with time, the reach (cm) from the shift of VT; 3.7 eV from the literature. Only energy/path counts. The path is an effective
# one: shorter than that behind impact ionization at the surface (6.8 nm)
HC_RATE, HC_POWER, HC_ENERGY, HC_LAMBDA, HC_REACH, HC_RELAX = 1.78e14, 0.22, 3.7, 4.9e-7, 9e-7, 6.5e-6
HC_MAX = 1e13                     # cm^-2, no more traps than this at any place
# Holes have a shorter free path, by the ratio of Genius' two values for impact ionization (6.32e-7 and 1.045e-6 cm). In an NMOS
# they matter only with impact=local, which makes them. No measurement of a PMOS backs the law: its place of the damage is an
# estimate, and it gives no life
HOLES = 0.605
# Two voltages are compared at a loss of current of about this damage (cm^-2 at the worst place), some 1 % in the NMOS above
HC_COMPARED = 1e12

# Median life (s) of an oxide of 1e-3 cm^2 at the field E (MV/cm), from 22 nm oxide at 125-400 C:
#   E model    ln t = TDDB_E[0] + (TDDB_E[1] - TDDB_E[2] E)/kT
#   1/E model  ln t = TDDB_1E[0] + TDDB_1E[1]/E (1 + TDDB_1E[2]/kB (1/T - 1/300 K))
TDDB_E = (-9.356, 1.7901, 0.1225)
TDDB_1E = (-11.299, 247.2, 0.0237)
TDDB_AREA = 1e-3                  # cm^2; that of a similar experiment, the paper does not give it


def nbti(time, temperature, nf=NF, nit=NIT, nf_time=NF_TIME, nf_ea=NF_EA, nit_time=NIT_TIME, nit_ea=NIT_EA):
    """(fixed charge, interface traps x nm of oxide) in cm^-2 after a time at 1 MV/cm"""
    kt = KB * temperature
    return nf * time**nf_time * exp(-nf_ea / kt), nit * time**nit_time * exp(-nit_ea / kt)


# Lives are kept as logarithms: at low field they go beyond the largest number, and at high field below the smallest

def ln_median_life(model, field, temperature, law=None):
    """ln of the median life in s of the law's area at a field in MV/cm, model "e" or "1/e"; law: other constants"""
    if model == "e":
        a, h, p = law or TDDB_E
        return a + (h - p * field) / (KB * temperature)
    a, g, _ = law or TDDB_1E
    return a + g / field * _field_factor(temperature, law)


def _field_factor(temperature, law=None):
    """How much steeper the 1/E model is than at 300 K, linear in 1/T as published; from 0 on it means nothing"""
    return 1 + (law or TDDB_1E)[2] / KB * (1 / temperature - 1 / 300)


def ln_device_life(model, fields, areas, temperature, slope, law=None, law_area=TDDB_AREA):
    """ln of t63 (s) of an oxide whose pieces (cm^2) have different fields: the weakest piece breaks first (Weibull)."""
    logs = [log(area / law_area) - slope * ln_median_life(model, field, temperature, law) + log(log(2))
            for field, area in zip(fields, areas) if field > 0 and area > 0]
    top = max(logs)
    return -(top + log(sum(exp(x - top) for x in logs))) / slope


def _seconds(ln_life):
    """A life from its logarithm, None beyond the range of numbers"""
    return exp(ln_life) if abs(ln_life) < 690 else None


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
            "direction": 1 if stop > start else -1, "start_V": start, "stop_V": stop, "criterion_A": magnitude("criterion"), "rates": rates,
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
        meta["curves"].append({"name": f"{rate:g} V/s", "file": name + ".dat", "rate": rate})
    return time_tests._deck(meta, cards)


def _crossing(volts, currents, criterion):
    """Gate voltage at which a branch passes the criterion, on the logarithm of the current."""
    for v0, v1, i0, i1 in zip(volts, volts[1:], currents, currents[1:]):
        if min(i0, i1) > 0 and (i0 < criterion) != (i1 < criterion):
            return float(v0 + (v1 - v0) * (log(criterion) - log(i0)) / (log(i1) - log(i0)))
    return None


def _rows(directory, name):
    """A table of Genius, None if it stopped before the first row"""
    try:
        table = time_tests._table(directory, name)
    except (OSError, ValueError, IndexError):
        return None
    return table if len(table[1]) else None


def hysteresis_result(directory, measurement):
    import numpy as np
    gate, drain, source = (measurement[name] for name in ("gate", "drain", "source"))
    rows, kcl, fast, finished = [], 0.0, set(), set()
    for curve in measurement["curves"]:
        rate = curve["rate"]
        table = _rows(directory, curve["file"])
        if table is None:
            continue
        volts = time_tests._column(table, f"Vapp({gate}) [V]")
        span = abs(measurement["stop_V"] - measurement["start_V"])
        if abs(volts - measurement["stop_V"]).min() < 0.01 * span and abs(volts[-1] - measurement["start_V"]) < 0.01 * span:
            finished.add(rate)          # to the stop and back; else Genius stopped on the way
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
    notes, missing = [], [f"{rate:g}" for rate in measurement["rates"] if rate not in finished]
    if missing:
        notes.append(f"Genius did not finish the loop at {', '.join(missing)} V/s")
    never = [f"{rate:g}" for rate in measurement["rates"] if rate in finished and rate not in [row[0] for row in rows]]
    if rows and never:
        notes.append(f"the current does not pass the criterion both ways at {', '.join(never)} V/s")
    if not rows:
        return {"status": "stopped_early" if missing else "criterion_not_reached", "criterion_A": measurement["criterion_A"],
                **({"note": notes[0]} if notes else {})}
    largest = max([row for row in rows if row[0] not in fast] or rows, key=lambda row: abs(row[3]))
    name = f"{measurement['prefix']}_window"
    _write(directory, measurement, name, "Window", ["Rate [V/s]", "VT up [V]", "VT down [V]", "Window [mV]"], rows, HYSTERESIS,
           "Window [mV]")
    if fast:
        notes.append(f"from {min(fast):g} V/s on the charging current of the gate exceeds the current criterion: part of that window is not from "
                     "traps. Use a larger criterion=")
    return {"status": "stopped_early" if missing else "curve_ready", "points": len(rows), "VT_V": rows[0][1], "criterion_A": measurement["criterion_A"],
            "Vds_V": measurement["Vds_V"], "window_mV": largest[3], "window_rate_V_s": largest[0], "kcl_error": kcl,
            **({"note": "; ".join(notes)} if notes else {}),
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
    """Transfer curve, stress at a gate voltage with the other contacts at 0 V, and the curve after each time.

    The published constants are those of negative bias stress. At a positive gate voltage electrons are trapped instead: that takes
    constants of the process, and the fixed charge is negative."""
    meta = _ageing(BTI, values, number, magnitude)
    drain, gate, prefix = meta["drain"], meta["gate"], meta["prefix"]
    start, stop, step = number("start"), number("stop"), magnitude("sweep_step")
    stress = number("gate_stress")
    if stress == 0:
        raise ValueError("vgs.stress= is the gate voltage of the stress, not 0: negative for NBTI, which hurts a PMOS.")
    given = lambda name: bool((values.get(name) or "").strip())  # noqa: E731
    if stress > 0 and not (given("nf") or given("nit")):
        raise ValueError("The built-in constants are those of a negative vgs.stress (NBTI). Positive bias stress hurts little on SiO2; for other "
                         "gate stacks give the constants of your process (nf=, the trapped electrons, and nit=).")
    meta.update(stress_V=stress, limit_V=magnitude("limit"))
    nf, nit, nf_time, nf_ea, nit_time, nit_ea, power, tox = (time_tests._optional(values, name, number, default) for name, default in (
        ("nf", NF if stress < 0 else 0.0), ("nit", NIT if stress < 0 else 0.0), ("nf_time", NF_TIME), ("nf_ea", NF_EA), ("nit_time", NIT_TIME),
        ("nit_ea", NIT_EA), ("field_power", NBTI_FIELD), ("nit_tox", NIT_TOX if stress < 0 else 0)))
    nf_power, nit_power = (time_tests._optional(values, name, number, power) for name in ("nf_field", "nit_field"))
    if nf < 0 or nit < 0 or tox < 0:
        raise ValueError("The prefactors nf= and nit= and the power nit.tox= are 0 or more.")
    if not (0 < nf_time < 1 and 0 < nit_time < 1) or min(nf_power, nit_power) <= 0:
        raise ValueError("nf.time= and nit.time= are powers between 0 and 1, and field.power=, nf.field= and nit.field= are above 0.")
    meta["nit_tox"], meta["has_nit"] = tox, nit > 0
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
        fixed, traps = nbti(time, meta["temperature_K"], nf, nit, nf_time, nf_ea, nit_time, nit_ea)
        cards.append(f"AGING Type=Damage {'Field=Positive ' if stress > 0 else ''}Nf={fmt(fixed)} Nf.Power={fmt(nf_power)} "
                     f"Nit={fmt(traps)} Nit.Power={fmt(nit_power)} Nit.Tox={fmt(tox)} out.prefix={name}_damage")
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
    supply = time_tests._optional(values, "gate_supply", number, gate_stress)
    if gate_stress * vds < 0 or supply * vds < 0:
        raise ValueError("vgs.stress and vgs.supply have the sign of vds: with the other one the transistor is off and no current gets hot.")
    if vds > 0 and supply > high:          # a PMOS gets no life, so its supply is not simulated
        raise ValueError(f"The gate voltage at the supply ({supply:g} V) is above vds.high: the transistor hardly saturates there, its carriers stay "
                         "cold, and the life would come out far too long. Give vgs.supply=, the worst gate voltage at the supply (about half of it).")
    rate, power, energy, path, reach, most = (magnitude(name) if (values.get(name) or "").strip() else default for name, default in (
        ("rate", HC_RATE), ("power", HC_POWER), ("energy", HC_ENERGY), ("free_path", HC_LAMBDA if vds > 0 else HOLES * HC_LAMBDA),
        ("reach", HC_REACH), ("most", HC_MAX)))
    relax = time_tests._optional(values, "relax", number, HC_RELAX)
    if relax < 0:
        raise ValueError("relax= is a length in cm, or 0: the carriers then have the energy of the field at their place.")
    loss, after = (magnitude(name) if (values.get(name) or "").strip() else None for name in ("measured_loss", "measured_time"))
    if (loss is None) != (after is None):
        raise ValueError("Give the measured loss of current (measured=, in %) and its stress time (measured.time=) together.")
    # the free path of the card is that of the channel's carriers, the other one keeps the ratio of the two
    electrons, holes = (path, HOLES * path) if vds > 0 else (path / HOLES, path)
    keep = (f"AGING Type=Stress HC.Energy={fmt(energy)} HC.LambdaN={fmt(electrons)} HC.LambdaP={fmt(holes)} HC.Reach={fmt(reach)} HC.Relax={fmt(relax)} "
            f"out.prefix={prefix}")
    law = f"HC.Power={fmt(power)} HC.Max={fmt(most)}"
    meta.update(stress_V=stress, gate_stress_V=gate_stress, gate_supply_V=supply, Vdd_V=high, limit_pct=magnitude("limit"), rate=rate, power=power,
                energy_eV=energy, most_cm2=most, measured_pct=loss, measured_s=after, saturation=[])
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
    if vds > 0:
        # the supply, and the loss of current that damage in its place causes: hci_result finds the time of the same loss under stress
        bias.go(gate, supply, prefix + "_ramp")
        bias.go(drain, high, prefix + "_ramp")
        cards.append(f"{keep}_supply")
        bias.go(drain, vds, prefix + "_ramp")
        bias.go(gate, stop, prefix + "_ramp")
        compared = min(HC_COMPARED, most / 2)
        cards.append(f"AGING Type=Damage HC.Peak={fmt(compared)} {law} out.prefix={prefix}_supply_damage")
        bias.go(drain, high, prefix + "_supply_forward")
        bias.go(drain, vds, prefix + "_ramp")
        cards.append("AGING Type=Damage HC.Rate=0")
        meta["supply"] = {"file": prefix + "_supply_forward.dat", "peak_cm2": compared}
    bias.go(gate, gate_stress, prefix + "_ramp")
    bias.go(drain, stress, prefix + "_ramp")
    cards.append(f"{keep}_stress")
    bias.go(drain, vds, prefix + "_ramp")
    bias.go(gate, stop, prefix + "_ramp")
    if vds > 0:          # the same damage in the place of the stress: the two losses are compared near each other, far from max=
        cards.append(f"AGING Type=Damage HC.Peak={fmt(compared)} {law} out.prefix={prefix}_matched_damage")
        bias.go(drain, high, prefix + "_matched_forward")
        bias.go(drain, vds, prefix + "_ramp")
        meta["matched"] = prefix + "_matched_forward.dat"
    for index, time in enumerate(meta["times"], 1):
        name = f"{prefix}_t{index:02}"
        cards.append(f"AGING Type=Damage HC.Rate={fmt(rate * time**power)} {law} out.prefix={name}_damage")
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
    """(fixed charge, interface traps) in cm^-2 of the worst node after the k-th stress time, (None, None) if missing"""
    table = _rows(directory, f"{measurement['prefix']}_t{k:02}_damage.dat")
    if table is None:
        return None, None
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


def _threshold(rows, notes):
    """Column of the VT shift, one definition for the whole series: constant current, or linear if a curve does not cross the criterion"""
    if all(row[1] is not None for row in rows.values()):
        return 1
    notes.append("not every curve crosses the current criterion: the shifts are those of the linear threshold")
    return 2


def bti_result(directory, measurement):
    out, rows, notes = _common(directory, measurement)
    if not rows:
        return out
    column = _threshold(rows, notes)
    times, shift = [row[0] for row in rows.values()], [row[column] for row in rows.values()]
    table = _rows(directory, measurement["prefix"] + "_stress.dat")
    if table is None:
        return {"status": "stopped_early", "note": "Genius wrote no stress field table"}
    positive = measurement["stress_V"] > 0          # only a field that pulls holes, here electrons, to the surface does damage
    field, _, thickness = _oxide(table)
    field = (1 if positive else -1) * field
    out["E_ox_MV_cm"] = max(0.0, float(field.max(initial=0.0)))
    if out["E_ox_MV_cm"] == 0:
        out.update({"status": "no_oxide_field", "note": "no damage was calculated: there is no gate within 2 um of the silicon, or its field "
                    f"does not pull {'electrons' if positive else 'holes'} to the surface"})
        return out
    if measurement.get("has_nit", not positive) and measurement.get("nit_tox") and float(thickness.min()) > 5:
        notes.append("the law of the interface traps, 1/thickness, comes from 2.2-2.7 nm oxides and is not checked at "
                     f"{float(thickness.min()):.3g} nm; nit={NIT / 2.5:.2g} nit.tox=0 gives as many as in those oxides")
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


def _oxide(table):
    """(field at the silicon in MV/cm, length in um, distance to the gate in nm) of the nodes straight below a gate"""
    below = time_tests._column(table, "Below gate") > 0
    return (time_tests._column(table, "E_ox [V/cm]")[below] / 1e6, time_tests._column(table, "Length [um]")[below],
            time_tests._column(table, "Insulator [nm]")[below])


def _lifetime(out, notes, life, times, damage, limit, what):
    """The life, or why there is none: only what the finished curves show"""
    if life is not None:
        out["lifetime_s"] = life
        return
    if None in damage:
        notes.append(f"{what}: no threshold in some curves, so no life")
        return
    beyond = next((k for k, d in enumerate(damage) if abs(d) >= limit), None)
    if beyond is None:
        notes.append(f"{what} is not reached in {time_name(times[-1])}")
    elif beyond == 0:
        notes.append(f"{what} is reached before {time_name(times[0])}")
    else:            # no damage at all before, so there is no slope
        notes.append(f"{what} is reached between {time_name(times[beyond - 1])} and {time_name(times[beyond])}")


def _ln_time_of(points, loss, power):
    """ln of the stress time that costs as much current, from points (ln of the time, loss): between them on a double logarithmic scale,
    beyond them with the power of the law"""
    points = sorted(point for point in points if point[1] > 0)
    if not points or loss <= 0:
        return None
    for (t0, x0), (t1, x1) in zip(points, points[1:]):
        if x0 <= loss <= x1 and x0 < x1:
            return t0 + (t1 - t0) * log(loss / x0) / log(x1 / x0)
    t, x = min(points, key=lambda point: abs(log(point[1] / loss)))
    return t + log(loss / x) / power


def _matched(directory, measurement, file, stress, fresh):
    """(ln of the time, loss of the saturation current) when the worst place has the damage at which voltages are compared; None: not to be had"""
    try:
        end = _end(directory, file, measurement["drain"], measurement["Vdd_V"])
        hottest, _, _ = _hottest(directory, f"{measurement['prefix']}_{stress}.dat")
    except (OSError, ValueError, IndexError):
        return None
    if end is None or hottest <= 0 or fresh <= 0:
        return None
    return log(measurement["supply"]["peak_cm2"] / measurement["rate"]) / measurement["power"] - log(hottest), 1 - end / fresh


def _ln_life_ratio(directory, measurement, drive, full):
    """ln of the life at the supply over that under stress, for the same loss of the saturation current; None: not to be had.

    Not the ratio of the hot carriers where most arrive: that place lies in the drain extension, where traps cost little
    current, and moves with the voltage. full: the stress times after which the traps are at their limit; the loss then stands still
    and says nothing about time."""
    fresh = drive[0][0]
    supply = _matched(directory, measurement, measurement["supply"]["file"], "supply", fresh)
    if supply is None:
        return None
    points = [(log(measurement["times"][k - 1]), 1 - drive[k][0] / fresh) for k in drive if k and k not in full]
    points.append(_matched(directory, measurement, measurement["matched"], "stress", fresh))
    stress = _ln_time_of([point for point in points if point], supply[1], measurement["power"])
    return None if stress is None else supply[0] - stress


def _end(directory, file, contact, bias):
    """Current of a contact at the end of its sweep to a bias, None: it stopped on the way"""
    table = time_tests._table(directory, file)
    if abs(time_tests._column(table, f"Vapp({contact}) [V]")[-1] - bias) >= 1e-6:
        return None
    return abs(float(time_tests._column(table, f"I({contact}) [A]")[-1]))


def _hottest(directory, name):
    """(hot carriers in A/cm, the field that heated them in V/cm, x in um) where most of them reach the interface"""
    table = _rows(directory, name)
    if table is None:
        raise ValueError(f"{name}: empty stress table")
    hot, heat, x = (time_tests._column(table, column) for column in ("I_hot [A/cm]", "F_hot [V/cm]", "x [um]"))
    at = int(hot.argmax())
    return float(hot[at]), float(heat[at]), float(x[at])


def hci_result(directory, measurement):
    drive = {}
    for k, files in enumerate(measurement["saturation"]):
        pair = []
        for file, contact in zip(files, (measurement["drain"], measurement["source"])):
            try:
                end = _end(directory, file, contact, measurement["Vdd_V"])
            except (OSError, ValueError, IndexError):
                continue
            if end is not None:
                pair.append(end)
        if len(pair) == 2:
            drive[k] = pair
    out, rows, notes = _common(directory, measurement, drive)
    if not rows:
        return out
    change = lambda k, way: 100 * (drive[k][way] / drive[0][way] - 1) if drive[0][way] > 0 else None  # noqa: E731
    rows = {k: (*row, change(k, 0), change(k, 1)) for k, row in rows.items()}
    electrons = measurement["Vds_V"] > 0
    try:
        _, heat, x = _hottest(directory, measurement["prefix"] + "_stress.dat")
    except (OSError, ValueError, IndexError):
        return {"status": "stopped_early", "note": "Genius wrote no hot-carrier stress table"}
    out.update({"Idsat_A": drive[0][0], "F_heat_MV_cm": heat / 1e6, "x_damage_um": x, "n_time": measurement["power"],
                "Vgs_stress_V": measurement["gate_stress_V"]})
    if last := _after_ten_years(rows):
        k, row = last
        column = _threshold(rows, notes)
        out.update({"dVT_mV": row[column], "dgm_pct": row[3], "dIdlin_pct": row[4], "dIdsat_pct": row[5], "dIdsat_rev_pct": row[6],
                    "dNit_cm2": _largest_damage(directory, measurement, k)[1]})
    full = [k for k in drive if k and (_largest_damage(directory, measurement, k)[1] or 0.0) > 0.999 * measurement["most_cm2"]]
    full_rows = [k for k in rows if k in full]
    if full_rows:
        notes.append(f"after {time_name(rows[min(full_rows)][0])} the traps reach max= ({measurement['most_cm2']:g} cm-2): the law was fitted to less than 1e12, "
                     "so the later losses are no prediction")
    ln_ratio = _ln_life_ratio(directory, measurement, drive, full) if electrons else None
    if electrons:
        if ln_ratio is None:
            notes.append("no life_ratio: the damage of the supply cost no current, or Genius did not finish its curve")
        elif _seconds(ln_ratio) is None:
            notes.append(f"the life at the supply is 1e{ln_ratio / log(10):.0f} times that under stress: no number for a life")
        else:
            out.update({"life_ratio": exp(ln_ratio), "Vgs_supply_V": measurement["gate_supply_V"]})
    if not electrons:
        notes.append("the law was fitted to an NMOS and no measurement backs it for a PMOS: no life is given, the density of the traps is a guess, "
                     "and electrons trapped in the oxide are not modelled")
    elif measurement["measured_pct"] and "life_ratio" in out:
        ln_life = log(measurement["measured_s"]) + log(measurement["limit_pct"] / measurement["measured_pct"]) / measurement["power"] + ln_ratio
        life = _seconds(ln_life)
        if life is None:
            notes.append(f"the extrapolated life is 1e{ln_life / log(10):.0f} s: no number for a life")
        else:
            out["lifetime_s"] = life
    else:
        notes.append("the losses of current are those of the transistor the law was fitted to; on two other technologies they were up to 2 times too "
                     "large and 3 to 5 times too small; a life needs one measured loss (measured=, measured.time=)")
    if electrons and abs(measurement["Vdd_V"]) < measurement["energy_eV"]:
        notes.append(f"a supply of {abs(measurement['Vdd_V']):g} V cannot give a carrier {measurement['energy_eV']:g} eV in one pass, and the other ways it gets them "
                     "are not modelled: the real life is shorter than life_ratio says")
    if notes:
        out["note"] = "; ".join(notes)
    _write(directory, measurement, f"{measurement['prefix']}_shift", "Change against time",
           ["Time [s]", "dVT [mV]", "dVT (linear) [mV]", "dgm [%]", "dIDlin [%]", "dIDsat [%]", "dIDsat reversed [%]"], list(rows.values()), HCI,
           ["dIDlin [%]", "dIDsat [%]", "dIDsat reversed [%]"], "Change of the current [%]")
    return {key: value for key, value in out.items() if value is not None}


# ---- breakdown of the oxide

def _constants(values, name, label, default):
    """The three constants of a law: numbers, the last two above 0 (life falls with the field)"""
    from electrical import numbers
    found = numbers(values.get(name), f"three constants of {label}")
    if not found:
        return list(default)
    if len(found) != 3 or min(found[1:]) <= 0:
        raise ValueError(f"{label} takes three constants, the last two above 0, for example {','.join(f'{x:g}' for x in default)}.")
    return found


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
            "law_e": _constants(values, "law_e", "law.e=", TDDB_E), "law_1e": _constants(values, "law_1e", "law.1e=", TDDB_1E),
            "law_area_cm2": time_tests._optional(values, "law_area", magnitude, TDDB_AREA),
            "temperature_K": float(values.get("ambient") or 300.0), "x": "x [um]", "y": "E_ox [V/cm]", "curves": []}
    if _field_factor(meta["temperature_K"], meta["law_1e"]) <= 0:
        raise ValueError(f"law.1e=: with this third constant life would grow with the field at {meta['temperature_K']:g} K. It is at most "
                         f"{KB / (1 / 300 - 1 / meta['temperature_K']):.3g} eV there.")
    cards = ["SOLVE Type=Equilibrium"]
    bias = _Bias(cards, magnitude("ramp_step"), fmt)
    for index, level in enumerate(levels, 1):
        name = f"{prefix}_v{index:02}"
        bias.go(gate, level, name + "_ramp")
        cards.append(f"AGING Type=Stress out.prefix={name}")
        meta["curves"].append({"name": f"VG = {fmt(level)} V", "file": name + ".dat", "level": level})
    return time_tests._deck(meta, cards)


def tddb_result(directory, measurement):
    temperature, slope = measurement["temperature_K"], measurement["slope"]
    early = log(-log1p(-measurement["ppm"] * 1e-6)) / slope          # ln of the time of the first failures over t63
    rows, thin, own = [], inf, 0.0                                    # the lives as logarithms
    for curve in measurement["curves"]:
        table = _rows(directory, curve["file"])
        if table is None:
            continue
        field, areas, distance = _oxide(table)
        field, areas = abs(field), areas * measurement["width_um"] * 1e-8
        if not ((areas > 0) & (field > 0)).any():
            continue
        thin = min(thin, float(distance.min()))
        own = float(areas.sum())
        if measurement["area_cm2"]:
            areas = areas * (measurement["area_cm2"] / own)
        life = [ln_device_life(model, field, areas, temperature, slope, measurement[law], measurement["law_area_cm2"])
                for model, law in (("e", "law_e"), ("1/e", "law_1e"))]
        rows.append((curve["level"], float(field.max()), life[0], life[1], life[0] + early, life[1] + early))
    if not rows:
        return {"status": "no_oxide_field", "note": "there is no gate within 2 um of the silicon, or it is at 0 V"}
    missing = [f"{level:g}" for level in measurement["levels"] if level not in [row[0] for row in rows]]
    first = rows[-1]
    out = {"status": "stopped_early" if missing else "curve_ready", "points": len(rows), "T_K": temperature, "stress_V": first[0], "E_ox_MV_cm": first[1],
           **{key: _seconds(first[k]) for k, key in enumerate(("t63_E_s", "t63_1E_s", "t_ppm_E_s", "t_ppm_1E_s"), 2)}, "ppm": measurement["ppm"],
           "area_cm2": measurement["area_cm2"] or own}
    notes, outside = [], []
    for key, column, model in (("V10y_E_V", 4, "E"), ("V10y_1E_V", 5, "1/E")):
        for low, high in zip(rows, rows[1:]):
            if low[column] >= log(TEN_YEARS) > high[column]:          # ln t is linear in VG, in the other model in 1/VG
                share = (low[column] - log(TEN_YEARS)) / (low[column] - high[column])
                out[key] = low[0] + (high[0] - low[0]) * share if model == "E" else 1 / (1 / low[0] + (1 / high[0] - 1 / low[0]) * share)
        if key not in out:
            outside.append(model)
    if missing:
        notes.append(f"Genius gave no field at VG = {', '.join(missing)} V")
    if outside:
        notes.append(f"the voltage for 10 years ({' and '.join(outside)} model) is outside " + ("the voltages it finished" if missing else "vgs.stress"))
    if thin < 5:
        notes.append(f"the oxide is {thin:.2g} nm: below about 5 nm life follows the gate voltage, and these laws do not hold")
    if notes:
        out["note"] = "; ".join(notes)
    _write(directory, measurement, f"{measurement['prefix']}_life", "Life against gate voltage",
           ["VG [V]", "E_ox [MV/cm]", "t63 E model [s]", "t63 1/E model [s]", f"t {measurement['ppm']:g} ppm E model [s]",
            f"t {measurement['ppm']:g} ppm 1/E model [s]"], [(*row[:2], *map(_seconds, row[2:])) for row in rows], TDDB,
           ["t63 E model [s]", "t63 1/E model [s]"], "Time until 63 % fail [s]")
    return {key: value for key, value in out.items() if value is not None}


CARDS = {HYSTERESIS: hysteresis_cards, BTI: bti_cards, HCI: hci_cards, TDDB: tddb_cards}
RESULTS = {HYSTERESIS: hysteresis_result, BTI: bti_result, HCI: hci_result, TDDB: tddb_result}
