"""The electrical tests of a mask deck's devices: what the Wafer Fab page edits.

A device runs `genius/<device>.inp` or the file its devices.json entry names (device_deck). This module
gives the page

* the devices and their Genius files (device_files), and the GDS labels in each device's cut, which the
  CONTACT cards name (cut_labels);
* the forms of the `test` cards (TEST_FORMS: the fields and hints of the Electrical
  wizard, biases in the device's own polarity) and the card a form's values write (test_card,
  checked by device_deck's parser);
* the forms of the CONTACT and physics cards and the cards they write;
* a starter file for a device by its type (nmos, pmos, npn), with contacts on the labels of its cut;
* creating that file and linking it (create_file).
"""

from __future__ import annotations

from dataclasses import fields
import json
from pathlib import Path
import re

from contact_export import BBT_CONSTANTS, BBT_MODELS, GATE_TUNNELING, TAT_MODELS, QUANTUM_MODELS, MOBILITY_MODELS, DeviceModels
import device_deck
import device_specs
from thermal import SELF_HEATING

SHORT = {short: kind for short, kind in device_deck.KINDS.items()}
TITLES = {"transfer": "ID–VGS transfer (VT, gm, SS, DIBL, Idlin, Idsat, Ioff)",
          "output": "ID–VDS output family", "bvdss": "BVDSS (drain breakdown)",
          "cv": "C–V & carriers vs VGB (MOS CAP)",
          "diode": "Diode I–V (forward & reverse)",
          "ac": "AC / RF: Y, S, Cgg, Cgs, Cgd, gm, fT, fmax",
          "transient": "Voltage pulse: delays, gate charge, reverse recovery",
          "see": "Particle strike (single event): current spike, collected charge",
          "optical": "Light: photocurrent, quantum efficiency, pulse response",
          "inverter": "Inverter with a load resistor: VM, noise margins, delays",
          "hysteresis": "Hysteresis: VT with the gate going up and down at given rates",
          "bti": "Bias temperature stress (NBTI): VT shift up to 10 years",
          "hci": "Hot-carrier stress: where the damage goes, life at the supply",
          "tddb": "Gate-oxide life (TDDB) at stress voltages",
          "gummel": "Gummel plot (IC, IB–VBE)", "icvce": "IC–VCE family (gain, Early voltage)",
          "custom": "Generic solve (Equilibrium / DC sweep → .vtu / .dat)"}
PMOS_LIKE = {"pmos", "pnp", "pfet"}
BIPOLAR = {"npn", "pnp"}
CAP_LIKE = {"cap", "moscap", "capacitor"}
DIODE_LIKE = {"diode", "pn"}


def _f(name, label, hint="", default="", choices=None):
    out = {"name": name, "label": label, "hint": hint, "default": default}
    if choices:
        out["choices"] = [{"value": c, "label": c} for c in choices]
    return out


# One form per test kind: field names are the measurement fields device_deck.test_card writes.
# Voltages are for an n-type device; negate() gives a p-type device's.
TEST_FORMS = {
    "transfer": [
        _f("drain_bias", "Fixed VDS (V)", "The linear-region drain bias: VT, gm, SS and Idlin.", "0.1"),
        _f("start", "VGS start (V)", "", "0"),
        _f("stop", "VGS stop (V)", "Usually the supply. Idlin is the current here at the fixed VDS.", "3.3"),
        _f("sweep_step", "VGS step (V)", "", "0.05"),
        _f("drain_bias_high", "High VDS (V)", "Optional. A second sweep at this VDS (the supply) gives DIBL, "
           "Idsat (Ion) and Ioff.", "3.3"),
        _f("criterion", "VT current criterion (A)", "Optional. Constant-current VT; leave empty for the "
           "linear extrapolation only. Per µm of width for a 2D device, the device's own current in 3D.", "1e-7"),
        _f("body_biases", "Body biases (V)", "Optional. One curve per VBS, for example 0, -1, -2 (start with 0).", ""),
        _f("phi_b", "2φF for body effect (V)", "Optional. With body biases, gives γ.", ""),
        _f("ramp_step", "Ramp step (V)", "Step of the bias ramps between sweeps.", "0.1"),
        _f("temperatures", "Temperatures (K)", "Optional. Runs the test at each, for example 250, 300, 350, 400: dVT/dT, Ioff(T) "
           "and its activation energy.", ""),
    ],
    "output": [
        _f("levels", "Gate biases (V)", "Fixed VGS values, separated by commas.", "1, 2, 3.3"),
        _f("stop", "VDS stop (V)", "The sweep starts at 0 V.", "3.3"),
        _f("sweep_step", "VDS step (V)", "", "0.1"),
        _f("ramp_step", "Ramp step (V)", "", "0.1"),
    ],
    "bvdss": [
        _f("stop", "VDS stop (V)", "VGS is held at 0 V. Breakdown is where |ID| reaches the criterion.", "20"),
        _f("sweep_step", "VDS step (V)", "", "0.1"),
        _f("criterion", "Drain current criterion (A)", "Current of the simulated mesh: per µm of width for a 2D device, the device's own in 3D.", "2.5e-4"),
        _f("impact", "Impact ionization", "", "Existing model", ["Existing model", "Local"]),
    ],
    "cv": [
        _f("start", "VG start (V)", "Accumulation end for an NMOS.", "-3"),
        _f("stop", "VG stop (V)", "", "3"),
        _f("sweep_step", "VG step (V)", "", "0.1"),
        _f("x_center", "Charge window centre x (µm)", "Optional. Default: the middle of the gate oxide.", ""),
        _f("half_width", "Charge window half-width (µm)", "", "0.2"),
        _f("frequency", "Frequency (Hz)", "Optional. Adds the curve at this frequency, for example 1e6. Empty: quasi-static only.", ""),
    ],
    "ac": [
        _f("gate_bias", "VGS (V)", "", "1.5"),
        _f("drain_bias", "VDS (V)", "", "3.3"),
        _f("f_start", "First frequency (Hz)", "gm and the capacitances are those at this frequency.", "1e6"),
        _f("f_stop", "Last frequency (Hz)", "Above fT and fmax, or they are not found.", "1e12"),
        _f("per_decade", "Frequencies per decade", "", "5"),
        _f("width", "Width for the S-parameters (µm)", "2D devices: the width in µm. 3D devices: how many in parallel. "
           "fT, fmax and the capacitances do not use it.", "100"),
        _f("z0", "Reference impedance (Ω)", "For the S-parameters.", "50"),
        _f("ramp_step", "Ramp step (V)", "", "0.1"),
    ],
    "diode": [
        _f("v_forward", "Forward stop (V)", "Anode bias for forward sweep (empty or 0 to skip). For N+ top on P-sub, put cathode on top and anode on backside, or negate biases.", "1.2"),
        _f("v_reverse", "Reverse stop (V)", "Anode bias for reverse sweep (empty or 0 to skip).", "-5"),
        _f("sweep_step", "Forward step (V)", "", "0.05"),
        _f("reverse_step", "Reverse step (V)", "", "0.2"),
        _f("criterion", "Forward Vf current criterion (A/µm)", "Optional. Current at which turn-on voltage Vf is extracted.", "1e-5"),
        _f("rev_criterion", "Reverse breakdown criterion (A/µm)", "Optional. Current at which breakdown Vbr is extracted.", "2.5e-4"),
        _f("impact", "Reverse impact ionization", "Optional. Enables avalanche on the reverse leg only.", "Existing model", ["Existing model", "Local"]),
        _f("temperatures", "Temperatures (K)", "Optional. Runs the test at each, for example 250, 300, 350, 400: dVf/dT and the "
           "activation energy of the reverse current.", ""),
    ],
    "transient": [
        _f("v_low", "Low level (V)", "The pulsed contact's voltage before and after the pulse.", "0"),
        _f("v_high", "High level (V)", "", "3.3"),
        _f("bias", "Bias of the measured contact (V)", "For example VDS. Leave empty when both contacts are the same (a diode).", "3.3"),
        _f("t_rise", "Rise time (s)", "", "2e-11"),
        _f("t_hold", "Time at the high level (s)", "", "2e-10"),
        _f("t_fall", "Fall time (s)", "", "2e-11"),
        _f("t_stop", "End (s)", "Optional. Default: the pulse and once more its length.", ""),
        _f("dt_max", "Longest time step (s)", "Optional. Default: 1/50 of the whole time.", ""),
        _f("ramp_step", "Ramp step (V)", "", "0.1"),
    ],
    "see": [
        _f("bias", "Bias of the struck contact (V)", "Its current spike is measured, for example VDS with the gate off.", "3.3"),
        _f("gate_bias", "Gate bias (V)", "Optional. Default 0.", ""),
        _f("let", "LET (MeV·cm²/mg)", "Energy loss in silicon: 1 creates 10.3 fC per µm of track.", "10"),
        _f("x", "Track at x (µm)", "Optional. Where the track crosses the depth below. Default: the middle of the struck contact.", ""),
        _f("y", "at depth y (µm)", "Optional. Default 0, the original wafer surface.", ""),
        _f("angle", "Angle from vertical (°)", "Optional. Positive: towards larger x with depth.", ""),
        _f("radius", "Track radius (µm)", "Gaussian. In a 2D device the charge is spread evenly over 1 µm of width.", "0.05"),
        _f("t_char", "Duration (s)", "Gaussian in time.", "2e-12"),
        _f("t_stop", "End (s)", "Long enough for the current to decay.", "1e-9"),
        _f("dt_max", "Longest time step (s)", "Optional. Default: 1/100 of the whole time.", ""),
        _f("ramp_step", "Ramp step (V)", "", "0.1"),
    ],
    "optical": [
        _f("bias", "Bias of the measured contact (V)", "", "3.3"),
        _f("wavelength", "Wavelength (µm)", "", "0.633"),
        _f("intensity", "Intensity (W/cm²)", "Light from above, over the whole simulated device. Metal reflects it.", "1"),
        _f("t_on", "Light pulse (s)", "Its length after the steady photocurrent was measured.", "1e-9"),
        _f("t_edge", "Edges of the pulse (s)", "Optional. Default: 1/100 of the pulse.", ""),
        _f("t_stop", "End (s)", "Optional. Default: the pulse and once more its length.", ""),
        _f("ramp_step", "Ramp step (V)", "", "0.1"),
    ],
    "inverter": [
        _f("vdd", "Supply VDD (V)", "", "3.3"),
        _f("load", "Load resistor (Ω)", "From the supply to the drain, for the simulated device: per µm of width in 2D "
           "(a 10 µm wide device takes a tenth).", "1e5"),
        _f("cap", "Load capacitance (F)", "Optional. At the output, per µm of width in 2D, for example 1e-14.", ""),
        _f("sweep_step", "VIN step (V)", "", "0.05"),
        _f("t_edge", "Edges of the input pulse (s)", "", "2e-11"),
        _f("t_hold", "Time at each level (s)", "Optional. Default: five time constants of the load.", ""),
        _f("dt_max", "Longest time step (s)", "Optional. Default: 1/100 of the whole time.", ""),
    ],
    "hysteresis": [
        _f("drain_bias", "Fixed VDS (V)", "", "0.05"),
        _f("start", "VGS start (V)", "The traps are in steady state here before each rate. Well below VT, or some are full from the start.", "0"),
        _f("stop", "VGS stop (V)", "Where the gate turns back.", "3.3"),
        _f("sweep_step", "VGS step (V)", "The largest change in one time step.", "0.02"),
        _f("rates", "Rates (V/s)", "One loop for each. The window is widest when the ramp takes about as long as the traps need.", "1e4, 1e6, 1e8"),
        _f("criterion", "VT current criterion (A/µm)", "", "1e-7"),
        _f("ramp_step", "Ramp step (V)", "", "0.1"),
        _f("temperatures", "Temperatures (K)", "Optional. Runs the test at each.", ""),
    ],
    "bti": [
        _f("gate_stress", "Gate stress (V)", "Negative for every device: negative bias stress, with the other contacts at 0 V. It hurts "
           "PMOS transistors, most when hot: set the temperature in Physics. Positive needs the prefactors of your process.", "-4"),
        _f("drain_bias", "VDS of the measurement (V)", "", "0.05"),
        _f("start", "VGS start (V)", "", "0"),
        _f("stop", "VGS stop (V)", "", "3.3"),
        _f("sweep_step", "VGS step (V)", "", "0.05"),
        _f("times", "Stress times (s)", "10 years is always added.", "1, 100, 1e4, 1e6"),
        _f("limit", "Largest VT shift allowed (V)", "Gives the lifetime.", "0.05"),
        _f("criterion", "VT current criterion (A/µm)", "", "1e-7"),
        _f("nf", "Fixed-charge prefactor", "Optional: your process (cm⁻² at 1 MV/cm and 1 s, without the temperature factor). Default 1.35e11, "
           "from published 2.2–2.7 nm oxides that differ by a factor of two.", ""),
        _f("nit", "Interface-trap prefactor", "Optional: the same, times nm of oxide. Default 2.2e12.", ""),
        _f("nf_time", "Fixed charge: power of the time", "Optional. Default 0.14.", ""),
        _f("nf_ea", "Fixed charge: activation energy (eV)", "Optional. Default 0.15. The prefactor belongs to it.", ""),
        _f("nit_time", "Interface traps: power of the time", "Optional. Default 0.25.", ""),
        _f("nit_ea", "Interface traps: activation energy (eV)", "Optional. Default 0.20. The prefactor belongs to it.", ""),
        _f("field_power", "Power of the oxide field", "Optional, of both. Default 1.5.", ""),
        _f("nf_field", "Fixed charge: power of the field", "Optional. Default: that of both.", ""),
        _f("nit_field", "Interface traps: power of the field", "Optional. Default: that of both.", ""),
        _f("nit_tox", "Interface traps: power of 1/oxide thickness", "Optional. Default 1, from 2.2–2.7 nm oxides. 0: the thickness does not "
           "count, which thick oxides may be closer to; the prefactor then is the traps themselves.", ""),
        _f("ramp_step", "Ramp step (V)", "", "0.1"),
        _f("temperatures", "Temperatures (K)", "Optional. Stress and measurement at each, for example 350, 400.", ""),
    ],
    "hci": [
        _f("drain_stress", "Drain stress (V)", "Above the supply.", "5"),
        _f("gate_stress", "Gate stress (V)", "Interface damage is largest at a gate voltage a little above VT.", "1.5"),
        _f("drain_bias", "Low VDS (V)", "VT and the linear current are measured here.", "0.05"),
        _f("drain_bias_high", "Supply VDS (V)", "The saturation current, forward and with source and drain exchanged; and how much longer the "
           "device lives here than at the stress.", "3.3"),
        _f("gate_supply", "Gate voltage at the supply (V)", "Optional: the worst one there, usually about half of the supply. Default: the gate stress, "
           "which then may not be above the supply.", ""),
        _f("start", "VGS start (V)", "", "0"),
        _f("stop", "VGS stop (V)", "", "3.3"),
        _f("sweep_step", "VGS step (V)", "", "0.05"),
        _f("times", "Stress times (s)", "10 years is always added.", "1, 100, 1e4, 1e6"),
        _f("measured_loss", "Measured loss of current (%)", "Optional: of your transistor after a stress at these voltages. Gives the life at the supply.", ""),
        _f("measured_time", "Stress time of that measurement (s)", "", ""),
        _f("limit", "Largest loss allowed (%)", "For the life; of the same current as the measured loss.", "10"),
        _f("criterion", "VT current criterion (A/µm)", "", "1e-7"),
        _f("rate", "Damage prefactor", "Optional: your process. Default 1.78e14 (cm⁻²), from one 0.7 µm NMOS with lightly doped drains.", ""),
        _f("power", "Power of the time", "Optional. Default 0.22, the same transistor; 0.5 to 0.7 is usual without lightly doped drains.", ""),
        _f("free_path", "Mean free path (cm)", "Optional. Default 4.9e-7 for an NMOS, 3.0e-7 for a PMOS. Shorter: the loss grows faster with the drain "
           "voltage. Fit the substrate current of your transistor first.", ""),
        _f("reach", "Reach (cm)", "Optional. Default 9e-7: how far hot carriers get to the interface. Larger: more traps in the channel, and a "
           "larger shift of VT for the same loss of current.", ""),
        _f("relax", "Energy relaxation length (cm)", "Optional. Default 6.5e-6, electrons in silicon: over this distance the carriers take up the energy "
           "of the field. 0: at once, which makes short, steep junctions too hot.", ""),
        _f("energy", "Energy that breaks a bond (eV)", "Optional. Default 3.7. Only its ratio to the mean free path counts: fit one of them.", ""),
        _f("most", "Largest trap density (cm⁻²)", "Optional. Default 1e13.", ""),
        _f("ramp_step", "Ramp step (V)", "", "0.1"),
    ],
    "tddb": [
        _f("levels", "Gate stress voltages (V)", "At least two, around the voltage for 10 years. Oxide above 5 nm.", "8, 9, 10"),
        _f("width", "Gate width (µm)", "The gate area is this times the simulated length.", "1"),
        _f("area", "Total gate area (cm²)", "Optional: that of a whole chip. Empty: this one transistor.", ""),
        _f("slope", "Weibull slope", "Spread of the lives. Smaller in thinner oxide; measure it on your process.", "2"),
        _f("share", "Failures allowed (ppm)", "", "100"),
        _f("law_e", "E model a, H, γ", "Optional: your oxide. Median life ln t = a + (H − γ E)/kT, with t in s, E in MV/cm, H and γE in eV. "
           "Default -9.356, 1.7901, 0.1225.", ""),
        _f("law_1e", "1/E model a, G, δ", "Optional. ln t = a + G/E (1 + δ/k (1/T − 1/300 K)), G in MV/cm, δ in eV. Default -11.299, 247.2, 0.0237.", ""),
        _f("law_area", "Gate area of these lives (cm²)", "Optional: of the samples the constants come from. Default 1e-3.", ""),
        _f("ramp_step", "Ramp step (V)", "", "0.2"),
        _f("temperatures", "Temperatures (K)", "Optional. The life at each.", ""),
    ],
    "gummel": [
        _f("collector_bias", "Fixed VCE (V)", "", "2"),
        _f("start", "VBE start (V)", "", "0"),
        _f("stop", "VBE stop (V)", "Gives peak gain, the ideality factors and IS.", "0.9"),
        _f("sweep_step", "VBE step (V)", "", "0.02"),
    ],
    "icvce": [
        _f("levels", "Base currents (A/µm)", "One IC–VCE curve per base current.", "1e-6, 2e-6, 3e-6, 4e-6"),
        _f("stop", "VCE stop (V)", "Gives the gain and the Early voltage.", "10"),
        _f("sweep_step", "VCE step (V)", "", "0.1"),
    ],
    "custom": [
        _f("mode", "Solve type", "Equilibrium solves at 0 V; DC sweep ramps an electrode to a target bias.",
           "Equilibrium", ["Equilibrium", "DC sweep"]),
        _f("scan_electrode", "Sweep electrode", "For DC sweep: electrode to sweep (CONTACT ID).", ""),
        _f("start", "Start voltage (V)", "For DC sweep.", "0"),
        _f("stop", "Stop voltage (V)", "For DC sweep: target bias on the sweep electrode.", "1.0"),
        _f("sweep_step", "Sweep step (V)", "For DC sweep.", "0.1"),
        _f("bias_electrode", "Fixed bias electrode", "Optional: hold a second electrode at a fixed bias before sweeping.", ""),
        _f("bias_voltage", "Fixed bias (V)", "Optional: voltage for the fixed bias electrode.", ""),
        _f("ramp_step", "Ramp step (V)", "Step for ramping to fixed bias / non-zero start.", "0.1"),
        _f("export_vtu", "Export .vtu", "Structure & field output for the viewer (current, E-field, depletion).",
           "Final state", ["Final state", "Every step", "None"]),
        _f("export_dat", "Export .dat", "Write terminal I–V table (<prefix>.dat) during DC sweep.",
           "Yes", ["Yes", "No"]),
    ],
}
TERMINALS = {"transfer": ("drain", "gate", "source", "body"), "output": ("drain", "gate", "source"),
             "bvdss": ("drain", "gate", "source"), "cv": ("gate", "body"),
             "diode": ("anode", "cathode"), "ac": ("drain", "gate", "source"),
             "transient": ("contact", "sense"), "see": ("contact", "gate"), "optical": ("contact",),
             "inverter": ("drain", "gate", "source"), "hysteresis": ("drain", "gate", "source"),
             "bti": ("drain", "gate", "source"), "hci": ("drain", "gate", "source"), "tddb": ("gate",),
             "gummel": ("emitter", "base", "collector"), "icvce": ("emitter", "base", "collector"),
             "custom": ()}
VOLTAGES = {"gate_bias", "drain_bias", "drain_bias_high", "start", "stop", "levels", "body_biases", "collector_bias", "bias_voltage",
            "v_low", "v_high", "bias", "vdd", "drain_stress", "gate_supply"}
KINDS_FOR = {
    "mos": ("transfer", "output", "bvdss", "cv", "ac", "transient", "inverter", "see", "optical", "diode", "hysteresis", "bti", "hci", "tddb",
            "custom"),
    "cap": ("cv", "diode", "tddb", "custom"),
    "diode": ("diode", "transient", "see", "optical", "cv", "custom"),
    "bipolar": ("gummel", "icvce", "diode", "transient", "see", "optical", "custom"),
    "generic": ("custom", "cv", "ac", "diode", "gummel", "icvce", "transfer", "output", "bvdss",
                "transient", "see", "optical", "inverter", "hysteresis", "bti", "hci", "tddb"),
}

# Which contact a form offers for the electrodes of these tests, by the names a device file usually has.
USUAL = {"contact": ("drain", "cathode", "collector"), "sense": ("drain", "cathode", "collector")}


def negate(value: str) -> str:
    """A bias list in the other polarity: '0.1' -> '-0.1', '1, 2' -> '-1, -2', '' stays ''."""
    def flip(item):
        item = item.strip()
        if not item or item in {"0", "0.0"}:
            return item
        return item[1:] if item.startswith("-") else "-" + item
    return ", ".join(flip(item) for item in value.split(",")) if value.strip() else value


def test_form(kind: str, device_type: str = "nmos", contacts: list[str] | None = None) -> dict:
    """{kind, title, fields} of a test card, its biases in the device's polarity and its electrodes
    defaulting to the file's contacts of the same name."""
    if kind not in TEST_FORMS:
        raise ValueError(f"Unknown test {kind!r}.")
    p_type = device_type.casefold() in PMOS_LIKE
    names = [c for c in (contacts or [])]
    out = []
    for name in TERMINALS[kind]:
        usual = ("gate", "anode", "base") if (kind, name) == ("transient", "contact") else USUAL.get(name, (name,))
        match = next((c for want in usual for c in names if c.casefold() == want), None) or next(
            (c for want in usual for c in names if want in c.casefold()), None)
        default = "" if name == "body" and kind == "transfer" else (match or usual[0])
        hint = {("transfer", "body"): "Needed only for body biases.", ("see", "gate"): "Needed only for a gate bias.",
                ("transient", "contact"): "The voltage pulse is on this contact.",
                ("transient", "sense"): "Its current is measured. A diode's reverse recovery: the pulsed contact itself.",
                }.get((kind, name), "A CONTACT ID of this file.")
        label = {"contact": "Pulsed" if kind == "transient" else "Measured", "sense": "Measured"}.get(name, name.capitalize())
        field = _f(name, f"{label} electrode", hint, default)
        if names:
            field["choices"] = [{"value": c, "label": c} for c in ([""] if name == "body" else []) + names]
            field["free"] = True
        out.append(field)
    for field in TEST_FORMS[kind]:
        field = dict(field)
        if kind == "custom" and field["name"] in {"scan_electrode", "bias_electrode"} and names:
            field["choices"] = [{"value": c, "label": c} for c in ["", *names]]
            field["free"] = True
            if field["name"] == "scan_electrode" and not field["default"]:
                field["default"] = names[0]
        if p_type and kind != "cv" and (field["name"] in VOLTAGES or (kind, field["name"]) == ("hci", "gate_stress")):   # C-V sweeps both signs already
            field["default"] = negate(field["default"])
        out.append(field)
    default_prefix = "solve" if kind == "custom" else device_deck.DEFAULTS[kind]["prefix"]
    out.append(_f("prefix", "Output prefix", "Names its output files (.vtu / .dat); each test needs its own.",
                  default_prefix))
    return {"kind": kind, "title": TITLES[kind], "fields": out}


def _signed_step(start_s: str, stop_s: str, step_s: str) -> str:
    """Return `step_s` signed toward `stop_s - start_s` when numeric, or raw `step_s` for DOE factors."""
    step_s = step_s.strip()
    if "{{" in start_s or "{{" in stop_s or "{{" in step_s:
        return step_s
    try:
        a, b, s = float(start_s), float(stop_s), abs(float(step_s))
    except ValueError as exc:
        raise ValueError("Enter numeric voltages and a positive step.") from exc
    if s <= 0:
        raise ValueError("Step must be positive.")
    if a == b:
        return f"{s:g}"
    val = min(s, abs(b - a))
    return f"{(-val if b < a else val):g}"


def _custom_test_card(values: dict) -> str:
    prefix = (values.get("prefix") or "solve").strip()
    if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.-]*", prefix):
        raise ValueError("Use an output prefix starting with a letter or underscore.")
    mode = (values.get("mode") or "Equilibrium").strip()
    export_vtu = (values.get("export_vtu") or "Final state").strip()
    export_dat = (values.get("export_dat") or "Yes").strip()
    lines = [f"test custom prefix={prefix}"]
    if mode == "Equilibrium":
        if export_vtu in {"Final state", "Every step"}:
            lines.append(f"EXPORT VTKFile={prefix}.vtu")
    else:
        scan = (values.get("scan_electrode") or "").strip()
        if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.:-]*", scan):
            raise ValueError("Enter the Sweep electrode (a CONTACT ID of this file).")
        start = (values.get("start") or "0").strip()
        stop = (values.get("stop") or "").strip()
        step = (values.get("sweep_step") or "0.1").strip()
        ramp = (values.get("ramp_step") or "0.1").strip()
        if not stop:
            raise ValueError("Enter Stop voltage (V).")
        if export_vtu == "Every step":
            lines.append("HOOK Load=vtk")
        bias_el = (values.get("bias_electrode") or "").strip()
        bias_v = (values.get("bias_voltage") or "").strip()
        if bias_el and bias_v:
            if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.:-]*", bias_el):
                raise ValueError("Enter a valid Fixed bias electrode name.")
            rstep = _signed_step("0", bias_v, ramp)
            dat = f" out.prefix={prefix}_bias" if export_dat == "Yes" else ""
            lines.append(f"SOLVE Type=DCSWEEP VScan={bias_el} VStart=0 VStep={rstep} VStop={bias_v}{dat}")
        elif bias_v and not bias_el:
            raise ValueError("Enter the Fixed bias electrode for the fixed bias voltage.")
        # Ramp to non-zero start voltage if needed
        need_start_ramp = "{{" in start
        if not need_start_ramp:
            try:
                need_start_ramp = float(start) != 0.0
            except ValueError:
                raise ValueError("Start voltage must be numeric (or a {{factor}}).") from None
        if need_start_ramp:
            rstep = _signed_step("0", start, ramp)
            dat = f" out.prefix={prefix}_start" if export_dat == "Yes" else ""
            lines.append(f"SOLVE Type=DCSWEEP VScan={scan} VStart=0 VStep={rstep} VStop={start}{dat}")
        sstep = _signed_step(start, stop, step)
        dat = f" out.prefix={prefix}" if export_dat == "Yes" else ""
        lines.append(f"SOLVE Type=DCSWEEP VScan={scan} VStart={start} VStep={sstep} VStop={stop}{dat}")
        if export_vtu == "Final state":
            lines.append(f"EXPORT VTKFile={prefix}.vtu")
    word, params = device_deck.tokens(lines[0])
    device_deck.test(params, 1)
    return "\n".join(lines)


def test_card(kind: str, values: dict) -> str:
    """The `test` card of a form's values, checked by the parser."""
    if kind not in TEST_FORMS:
        raise ValueError(f"Unknown test {kind!r}.")
    if kind == "custom":
        return _custom_test_card(values)
    merged = {**device_deck.DEFAULTS[kind], **{k: str(v) for k, v in values.items() if v is not None}}
    card = device_deck.test_card(SHORT[kind], merged)
    for key in device_deck.REQUIRED[kind]:
        if f"{key}=" not in card:
            field = device_deck.KEYS[kind][key]
            label = next((f["label"] for f in TEST_FORMS.get(kind, []) if f["name"] == field), key)
            raise ValueError(f"Enter {label}.")
    word, params = device_deck.tokens(card)
    device_deck.test(params, 1)
    return card


# ---- CONTACT and physics cards

CONTACT_FORM = [
    _f("id", "Electrode name (ID)", "What the tests call it: drain, gate, source, body, anode, cathode, emitter, base, collector...", ""),
    _f("type", "Type", "", "OhmicContact", ["OhmicContact", "GateContact", "SchottkyContact"]),
    _f("label", "Placement / GDS label", "A GDS label of the cut; top: top conductor/silicon/oxide (1D); "
       "backside: wafer backside; internal: buried majority-only base contact (1D BJT); a+b: Kelvin pair.", ""),
    _f("depth", "Internal depth (µm)", "Only for Label=internal: depth below silicon surface. Leave empty to auto-detect the buried base layer.", ""),
    _f("workfunction", "Work function (eV)", "Gate or Schottky contacts: n+ poly 4.17, p+ poly 5.29, Al 4.1, Mo 4.6, TiSi2 4.77, CoSi2/NiSi 4.82, NiSi2 4.83.", "4.17"),
    _f("material", "Conductor", "Optional: the conductor under the label (or top) to contact.", "",
       ["", "poly", "aluminum", "titanium", "tisi2", "molybdenum", "cobalt", "cosi", "cosi2", "nickel", "nisi", "nisi2"]),
]


def contact_card(values: dict) -> str:
    name = (values.get("id") or "").strip()
    if not re.fullmatch(r"[\w.:-]+", name):
        raise ValueError("Enter the electrode name (letters, digits, _ . : -): the tests call it by this ID.")
    kind = values.get("type") or "OhmicContact"
    words = [f"CONTACT Type={kind}", f"ID={name}"]
    if kind in {"GateContact", "SchottkyContact"}:
        words.append(f"WorkFunction={(values.get('workfunction') or '4.82' if kind == 'SchottkyContact' else values.get('workfunction') or '4.17').strip()}")
    label = (values.get("label") or "").strip()
    if label and label != name:
        words.append(f"Label={label}")
    depth = (values.get("depth") or "").strip()
    if depth:
        words.append(f"Depth={depth}")
    if (values.get("material") or "").strip():
        words.append(f"Material={values['material'].strip()}")
    card = " ".join(words)
    device_deck.contact(device_deck.tokens(card)[1], 1)
    return card


TRAP_FORM = [
    _f("type", "Where", "interface: at every silicon/insulator interface. bulk: everywhere in the silicon.", "interface", ["interface", "bulk"]),
    _f("charge", "Charge", "acceptor: negative when occupied; donor: positive when empty.", "acceptor", ["acceptor", "donor"]),
    _f("density", "Density", "cm⁻² at interfaces, cm⁻³ in the bulk. For a tail: at the band edge, per eV.", "1e11"),
    _f("shape", "Energy", "level: one energy. tail: falls off exponentially from the band edge (acceptors from the conduction band, donors "
       "from the valence band); one of each and the uniform interface traps of Physics make a U.", "level", ["level", "tail"]),
    _f("energy", "Level (eV from midgap)", "Positive towards the conduction band.", "0"),
    _f("width", "Decay of the tail (eV)", "", "0.05"),
    _f("sigma", "Capture cross section (cm²)", "Sets how fast the traps follow. It belongs to a thermal velocity of 1e7 cm/s at 300 K.", "1e-15"),
    _f("sigman", "… for electrons (cm²)", "Optional: in place of the one above. 0: the trap takes no electrons from the conduction band.", ""),
    _f("sigmap", "… for holes (cm²)", "Optional: in place of the one above. Not both 0.", ""),
]


def trap_card(values: dict) -> str:
    tail = values.get("shape") == "tail"
    words = ["trap"]
    for field in TRAP_FORM:
        name = field["name"]
        value = str(values.get(name, field["default"])).strip()
        if name == ("energy" if tail else "width") or not value or (name == "shape" and not tail):
            continue
        words.append(f"{name}={value}")
    card = " ".join(words)
    device_deck.trap(device_deck.tokens(card)[1], 1)
    return card


THERMAL = {"temp": "Ambient temperature (K)", "self_heating": "Self-heating", "rth": "Thermal resistance (K·µm/W)"}
# The Physics form's last section: every mechanism that carries leakage current, each with its own switch.
LEAKAGE = {
    "srh": "SRH generation (thermal)", "srh_tau": "SRH lifetime (s)", "tat": "Trap-assisted tunneling",
    "bbt": "Band-to-band tunneling", "bbt_constants": "Band-to-band constants", "impact": "Impact ionization", "auger": "Auger recombination",
    "surface_recomb": "Surface recombination (cm/s)", "dit": "Interface traps (cm⁻² eV⁻¹)",
    "gate_tunneling": "Gate tunneling", "hot_carrier": "Hot-carrier injection", "schottky_tunneling": "Schottky tunneling",
    "schottky_mn": "Schottky electron mass (m₀)", "schottky_mp": "Schottky hole mass (m₀)",
}


def physics_form(current: dict | None = None) -> list[dict]:
    current = current or {}
    defaults = DeviceModels()
    hints = {"mobility": "IALM: the calibrated inversion-layer model of these examples.",
             "qf": "Fixed charge on every Si/insulator interface (cm⁻²).",
             "vandort": "van Dort quantum correction in the inversion layer (raises |VT| about 0.1 V at 10 nm oxide).",
             "contact_res": "Lumped resistance of each source/drain contact (Ω·µm).",
             "dit": "Traps at every silicon/insulator interface, uniform over the gap. 0: off.",
             "srh": "Thermal generation and recombination at midgap traps: the ordinary junction leakage.",
             "srh_tau": "At low doping, both carriers; τ/(1 + N/5e16). Junction leakage goes as 1/τ. Genius's default is 1e-7.",
             "tat": "Leakage of junctions above about 1e17 cm⁻³, through the SRH traps. hurkx: the field shortens the SRH lifetime; "
                    "nonlocal: carriers tunnel along paths to the traps, also below 250 K and at gate corners, slower, 2D only.",
             "impact": "Avalanche in every test (Valdinoci). For a breakdown sweep, use the test's own impact ionization instead: it traces the curve.",
             "auger": "Matters at high densities: heavily doped regions and forward bias.",
             "surface_recomb": "Recombination velocity of the silicon surface under insulators. 0: off.",
             "gate_tunneling": "direct: tunneling through the gate oxide at every voltage, for thin oxide; fn: the Fowler-Nordheim formula alone (above about 5 nm, high field).",
             "hot_carrier": "Channel carriers that the drain field lifts over the oxide barrier, as gate current. Not compared with measurements.",
             "nint": "Interface charge that scatters the channel carriers (cm⁻², IALM only). A property of the process: "
                     "use one value for its NMOS and PMOS. Empty: Genius's default; 0: none.",
             "quantum": "Density gradient in silicon (thin oxides, fins and films): on for electrons (NMOS), holes for a PMOS, both; replaces van Dort.",
             "bbt": "Gate-induced drain leakage and heavily doped junctions. local: the field alone; hurkx: with the carrier factor; "
                    "nonlocal: along the path between the bands, 2D only, mesh of 1 nm at the junction.",
             "bbt_constants": "For local and hurkx. genius: Genius's own; indirect: the published silicon constants "
                              "(Hurkx 1992), closer to measured diodes.",
             "fermi": "Fermi-Dirac statistics.", "poly_depletion": "Poly gate as a doped semiconductor.",
             "poly_active_max": "Cap on the active poly doping (cm⁻³; 0 = none).", "damping": "Potential damping.",
             "silicide_resistive": "Solve silicide regions (TiSi₂, CoSi, CoSi₂, NiSi, NiSi₂) with finite bulk resistivity (Genius ResistiveMetal).",
             "schottky_tunneling": "Schottky contacts: tunneling through the barrier and image-force lowering. off: thermionic emission only.",
             "temp": "Ambient temperature (K) of every test. A test's own temperatures replace it.",
             "self_heating": "lattice: the device heats itself (heat equation); energy: with electron and hole temperatures too, "
                             "slow, drain steps of 0.1 V or less. All heat leaves through the wafer backside.",
             "rth": "Thermal resistance from the simulated backside to the ambient, for 1 µm of width (K·µm/W); divide by the width "
                    "for K/W. 0: the backside stays at the ambient temperature. Needs self-heating.",
             "schottky_mn": "Electron tunneling mass of Schottky contacts (m₀).",
             "schottky_mp": "Hole tunneling mass of Schottky contacts (m₀)."}
    out = []
    known = {item.name: item for item in fields(DeviceModels) if item.name != "traps"}      # cards of their own
    for item in [i for i in known.values() if i.name not in {**LEAKAGE, **THERMAL}] + [known[n] for n in (*THERMAL, *LEAKAGE)]:
        value = current.get(item.name, getattr(defaults, item.name))
        if item.name == "mobility":
            out.append(_f("mobility", "Mobility", hints["mobility"], value, list(MOBILITY_MODELS)))
        elif item.name == "bbt":
            out.append(_f("bbt", "bbt", hints["bbt"], value, list(BBT_MODELS)))
        elif item.name in ("bbt_constants", "tat"):
            out.append(_f(item.name, "", hints[item.name], value, list(TAT_MODELS if item.name == "tat" else BBT_CONSTANTS)))
        elif item.name == "gate_tunneling":
            out.append(_f("gate_tunneling", "", hints["gate_tunneling"], value, list(GATE_TUNNELING)))
        elif item.name == "self_heating":
            out.append(_f("self_heating", "", hints["self_heating"], value, list(SELF_HEATING)))
        elif item.name == "quantum":
            out.append(_f("quantum", "quantum", hints["quantum"], value, list(QUANTUM_MODELS)))
        elif isinstance(getattr(defaults, item.name), bool):
            out.append(_f(item.name, item.name.replace("_", " "), hints.get(item.name, ""),
                          "on" if value else "off", ["on", "off"]))
        elif value is None:         # not set: Genius's default
            out.append(_f(item.name, item.name, hints.get(item.name, ""), ""))
        else:
            out.append(_f(item.name, item.name.replace("_", " "), hints.get(item.name, ""), f"{value:g}".replace("e+", "e").replace("e-0", "e-")))
        for names, section in ((THERMAL, "Temperature"), (LEAKAGE, "Leakage and generation")):
            if item.name in names:
                out[-1].update(label=names[item.name], section=section)
    return out


def physics_card(values: dict) -> str:
    defaults = DeviceModels()
    words = ["physics"]
    for item in fields(DeviceModels):
        if item.name == "traps":
            continue
        value = str(values.get(item.name, "")).strip()
        if not value:
            continue
        default = getattr(defaults, item.name)
        if item.name == "mobility":
            if value != default:
                words.append(f"mobility={'default' if value == 'Genius default' else value}")
        elif item.name in ("bbt", "bbt_constants", "tat", "quantum", "gate_tunneling", "self_heating"):
            if value != default:
                words.append(f"{item.name}={value}")
        elif isinstance(default, bool):
            if (value == "on") != default:
                words.append(f"{item.name}={value}")
        elif float(value) != default:
            words.append(f"{item.name}={value}")
    card = " ".join(words)
    device_deck.physics(device_deck.tokens(card)[1], 1)
    return card


def file_physics(text: str) -> dict:
    """The physics card's values of a file (for the form)."""
    for raw in text.splitlines():
        card = device_deck.COMMENT.sub(lambda m: m[1] or "", raw).strip()
        if card.casefold().startswith("physics"):
            try:
                return device_deck.physics(device_deck.tokens(card)[1], 1).to_dict()
            except ValueError:
                return {}
    return {}


def file_contacts(text: str) -> list[str]:
    return re.findall(r"^\s*CONTACT\b[^#\n]*?\bID\s*=\s*([\w.:-]+)", text, re.I | re.M)


# ---- devices, files and labels

def device_type(entry: dict) -> str:
    return str(entry.get("type") or ("pmos" if "pmos" in str(entry.get("cell", "")).casefold() else "nmos"))


def cut_labels(deck_text: str, layout: Path, device: str) -> list[str]:
    """The GDS labels in a device's cut or 3D window (what CONTACT Label= names, and in 3D the
    contacts themselves), or [] without a readable layout."""
    from runner import maskdeck     # runner puts suprem4/tools on the path
    try:
        layers = maskdeck.parse_layers(deck_text)
        layer_map = {n: layer.gds for n, layer in layers.items()}
        spec = (json.loads(Path(layout).read_text(encoding="utf-8")).get("devices") or {}).get(device)
        if isinstance(spec, dict) and isinstance(spec.get("join"), dict) and "cut" not in spec and "window" not in spec:
            device = spec["join"].get("base") or device       # a 2.5D device's contacts are its base cut's
            spec = {}
        if isinstance(spec, dict) and "window" in spec and "cut" not in spec:
            import sys
            sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
            from process3d import masks
            return sorted(masks.load_layout3d(Path(layout), device, layer_map).labels)
        cut = maskdeck.load_layout(Path(layout), device, layer_map)
    except (ImportError, OSError, ValueError, KeyError):
        return []
    return sorted(cut.labels)


def looks_1d_deck(deck_text: str) -> bool:
    """True when an unmasked SUPREM-IV deck has a uniform 1D-style X grid (only two `line x` cards
    and no polygon/left/right/x= patterned etches)."""
    x_lines = re.findall(r"^\s*line\s+x\b", deck_text, re.I | re.M)
    patterned = re.search(r"^\s*etch\b[^\n#]*(?:\bleft\b|\bright\b|\bstart\b|\bp1\.x\b)", deck_text, re.I | re.M)
    return 1 <= len(x_lines) <= 2 and not patterned


def device_files(deck: Path, deck_text: str, layout: Path | None, devices: list[str]) -> dict:
    """{devices: [{device, type, file, exists, labels, dim}], files: {file: {text, users, problems}}}."""
    folder = Path(deck).parent / device_deck.FOLDER
    out, files = [], {}
    if layout is None:
        found = device_deck.device_file(Path(deck), None, None)
        name = found.name if found is not None else "device.inp"
        path = found if found is not None else folder / name
        dim = 1 if looks_1d_deck(deck_text) else 2
        inferred = "cap" if dim == 1 else "generic"
        if path.is_file():
            txt = path.read_text(encoding="utf-8")
            if re.search(r"^\s*test\s+(?:gummel|icvce)\b", txt, re.I | re.M):
                inferred = "npn"
            elif re.search(r"^\s*test\s+diode\b", txt, re.I | re.M):
                inferred = "diode"
            elif re.search(r"^\s*test\s+cv\b", txt, re.I | re.M):
                inferred = "cap"
            elif re.search(r"^\s*test\s+transfer\b", txt, re.I | re.M):
                inferred = "nmos"
            files[name] = {"text": txt, "users": ["device"], "problems": []}
        out.append({"device": "device", "type": inferred, "file": name, "named": False,
                    "exists": path.is_file(), "labels": [], "dim": dim,
                    "mesh3d": None, "extrude": None, "width_um": None, "unmasked": True})
    else:
        data = json.loads(Path(layout).read_text(encoding="utf-8"))
        for device in devices:
            entry = data.get("devices", {}).get(device) or {}
            named = entry.get("genius") if isinstance(entry.get("genius"), str) else None
            name = named or f"{device}.inp"
            path = folder / name
            window = isinstance(entry, dict) and "window" in entry and "cut" not in entry
            joined = isinstance(entry, dict) and isinstance(entry.get("join"), dict) and "cut" not in entry and not window
            point = isinstance(entry, dict) and "point" in entry and "cut" not in entry and not window and not joined
            out.append({"device": device, "type": device_type(entry), "file": name, "named": bool(named),
                        "exists": path.is_file(), "labels": cut_labels(deck_text, layout, device),
                        "dim": 3 if window else 2.5 if joined else 1 if point else 2, "mesh3d": entry.get("mesh3d") or {} if window else None,
                        "extrude": entry.get("extrude") or {} if joined else None,
                        "width_um": entry.get("width_um") if window or joined else None})
            if path.is_file():
                item = files.setdefault(name, {"text": path.read_text(encoding="utf-8"), "users": [], "problems": []})
                item["users"].append(device)
    for name, item in files.items():
        item["problems"] = check(item["text"], name)
        item["contacts"] = file_contacts(item["text"])
        item["physics"] = file_physics(item["text"])
    return {"devices": out, "files": files, "folder": str(folder)}


def check(text: str, name: str = "") -> list[str]:
    """What the parser says about a Genius file (its {{factor}} defaults filled in)."""
    from runner import factors, render_deck
    try:
        device_deck.parse(render_deck(text, factors(text)), name)
    except (ValueError, KeyError) as error:
        return [str(error)]
    return []


def starter(device: str, kind: str, labels: list[str], *, dim: int = 2, n_on_p: bool = False,
            quick: bool = False) -> str:
    """A starter Genius file for a device of type `kind` with contacts on its cut's labels (or
    geometry-based top/backside/internal contacts for 1D devices). n_on_p: a diode whose top is n-type.
    quick: a transistor's sweeps in larger steps, about a third of the bias points."""
    kind = kind.casefold()
    p_type = kind in PMOS_LIKE
    lower = {label.casefold(): label for label in labels}

    def on(name, fallback=""):
        label = lower.get(name) or next((v for k, v in lower.items() if name in k), None)
        if label:
            return f" Label={label}" if label != name else ""
        if fallback:
            return f" Label={fallback}"
        return "  # no label named " + name

    # 1D MOS CAP (explicit cap/moscap, or a 1D point typed nmos/pmos without source/drain labels)
    if kind in CAP_LIKE or (dim == 1 and kind in {"nmos", "pmos", "nfet", "pfet"}
                            and "source" not in lower and "drain" not in lower):
        work = "5.29" if p_type else "4.17"
        gate_lbl = on("gate", "top")
        return "\n".join([
            f"# Genius MOS CAP / carrier vs VG tests of {device} (1D): run on its final process structure.",
            "# Label=top contacts the top gate conductor (or bare gate oxide); Label=backside contacts the silicon bottom.",
            "physics mobility=IALM qf=1e10 vandort=on",
            "",
            f"CONTACT Type=GateContact  ID=gate WorkFunction={work}" + gate_lbl,
            "CONTACT Type=OhmicContact ID=body Label=backside",
            "",
            "# Quasi-static C-V and electron/hole concentrations vs gate-to-body bias",
            "test cv gate=gate body=body vg.start=-3 vg.stop=3 vg.step=0.1",
            ""])

    if kind in DIODE_LIKE:
        anode_lbl, cathode_lbl = on("anode", "top"), on("cathode", "backside")
        if n_on_p:
            anode_lbl, cathode_lbl = on("anode", "backside"), on("cathode", "top")
        return "\n".join([
            f"# Genius P-N diode I-V tests of {device}: forward and reverse characteristics.",
            "# Label=top contacts the top silicon or metal; Label=backside contacts the silicon bottom.",
            "# N+ on a P substrate: the cathode is on top, the anode on the backside." if n_on_p else
            "# For an N+ top on P-substrate, swap anode/cathode (cathode on top, anode on backside) or negate biases.",
            "physics mobility=IALM",
            "",
            "CONTACT Type=OhmicContact ID=anode" + anode_lbl,
            "CONTACT Type=OhmicContact ID=cathode" + cathode_lbl,
            "",
            "test diode anode=anode cathode=cathode v.forward=1.2 v.reverse=-5 v.step=0.05 reverse.step=0.2",
            ""])

    if kind not in {"nmos", "pmos", "nfet", "pfet", "npn", "pnp"}:
        contacts = []
        for label in labels:
            if "gate" in label.casefold():
                contacts.append(f"CONTACT Type=GateContact  ID={label} WorkFunction=4.17")
            else:
                contacts.append(f"CONTACT Type=OhmicContact ID={label}")
        if not contacts:
            contacts.append("CONTACT Type=OhmicContact ID=top Label=top")
        if not any(k in lower for k in ("backside", "collector", "cathode", "body", "substrate")):
            contacts.append("CONTACT Type=OhmicContact ID=backside Label=backside")
        return "\n".join([
            f"# Genius tests of {device} ({kind.upper()}): run on its final process structure.",
            "# CONTACT ID=<name> sits on a GDS label, Label=top, Label=backside, or Label=internal.",
            "physics mobility=IALM",
            "",
            *contacts,
            "",
            "test custom prefix=solve",
            "EXPORT VTKFile=solve.vtu",
            ""])
    if kind in BIPOLAR:
        sign = "-" if kind == "pnp" else ""
        if dim == 1:
            return "\n".join([
                f"# Genius 1D {kind.upper()} BJT tests of {device}: emitter at top, collector at backside, internal base.",
                "# Label=internal places a majority-carrier-only base contact automatically at the buried base peak",
                "# (or add Depth=<um> to set its depth below the silicon surface).",
                "physics mobility=default",
                "",
                "CONTACT Type=OhmicContact ID=emitter" + on("emitter", "top"),
                "CONTACT Type=OhmicContact ID=base Label=internal",
                "CONTACT Type=OhmicContact ID=collector" + on("collector", "backside"),
                "",
                f"test gummel vce={sign}2 vbe.stop={sign}0.9",
                f"test icvce ib={sign}1e-6,{sign}2e-6,{sign}3e-6 vce.stop={sign}10",
                ""])
        return "\n".join([
            f"# Genius tests of {device} ({kind.upper()}): run on its final process structure.",
            "# CONTACT ID=<name> sits on the conductor under the GDS label of that name in the device's cut.",
            "physics mobility=default",
            "",
            "CONTACT Type=OhmicContact ID=emitter" + on("emitter"),
            "CONTACT Type=OhmicContact ID=base" + on("base"),
            "CONTACT Type=OhmicContact ID=collector" + on("collector"),
            "",
            f"test gummel vce={sign}2 vbe.stop={sign}0.9",
            f"test icvce ib={sign}1e-6,{sign}2e-6,{sign}3e-6 vce.stop={sign}10",
            ""])
    sign = "-" if p_type else ""
    work = "5.29" if p_type else "4.17"
    body = "" if "body" in lower else " Label=backside"
    return "\n".join([
        f"# Genius tests of {device} ({kind.upper()}): run on its final process structure.",
        "# CONTACT ID=<name> sits on the conductor under the GDS label of that name in the device's cut",
        "# (Label=backside: the wafer backside). Biases are in this device's own polarity.",
        f"# Gate work function: {'p+ poly 5.29 eV (n+ poly: 4.17)' if p_type else 'n+ poly 4.17 eV (p+ poly: 5.29)'}.",
        "physics mobility=IALM qf=1e10 vandort=on",
        "",
        "CONTACT Type=OhmicContact ID=body" + (body or on("body")),
        "CONTACT Type=OhmicContact ID=drain" + on("drain"),
        f"CONTACT Type=GateContact  ID=gate WorkFunction={work}" + on("gate"),
        "CONTACT Type=OhmicContact ID=source" + on("source"),
        "",
        "# VT, gm, SS and Idlin at the low VDS; DIBL, Idsat and Ioff at the high VDS",
        *(["# Large steps, for a quick first run: without vgs.step and vds.step the curves are finer"] if quick else []),
        f"test transfer vds={sign}0.1 vds.high={sign}3.3 vgs.stop={sign}3.3" + (" vgs.step=0.15" if quick else "")
        + " criterion=1e-7",
        f"test output vgs={sign}2,{sign}3.3 vds.stop={sign}3.3 vds.step=0.3" if quick else
        f"test output vgs={sign}1,{sign}2,{sign}3.3 vds.stop={sign}3.3",
        ""])


def safe_name(name: str) -> str:
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*\.inp", name or ""):
        raise ValueError("Name the file like nmos.inp (letters, digits, _ . -).")
    return name


def create_file(deck: Path, layout: Path | None, device: str, *, name: str | None = None, share: str | None = None,
                deck_text: str = "", kind: str | None = None, n_on_p: bool = False, quick: bool = False) -> str:
    """Give a device a Genius file: a new starter file (name, default <device>.inp) or an existing file
    of the genius folder to share (share). When layout is None (unmasked deck), writes genius/device.inp
    (or the chosen name) with a starter for `kind`. Returns the file name."""
    folder = Path(deck).parent / device_deck.FOLDER
    if layout is None:
        name = safe_name(name or "device.inp")
        path = folder / name
        if path.exists():
            raise ValueError(f"{device_deck.FOLDER}/{name} exists already.")
        folder.mkdir(parents=True, exist_ok=True)
        dim = 1 if looks_1d_deck(deck_text) else 2
        dev_kind = (kind or ("cap" if dim == 1 else "generic")).strip()
        path.write_text(starter(Path(deck).stem, dev_kind, [], dim=dim), encoding="utf-8")
        return name
    data = json.loads(Path(layout).read_text(encoding="utf-8"))
    entry = data.get("devices", {}).get(device)
    if entry is None:
        raise ValueError(f"{Path(layout).name} has no device {device}.")
    if share:
        name = safe_name(share)
        if not (folder / name).is_file():
            raise ValueError(f"{device_deck.FOLDER}/{name} does not exist.")
    else:
        name = safe_name(name or f"{device}.inp")
        path = folder / name
        if path.exists():
            raise ValueError(f"{device_deck.FOLDER}/{name} exists already: share it instead, or choose another name.")
        folder.mkdir(parents=True, exist_ok=True)
        is_1d = isinstance(entry, dict) and "point" in entry and "cut" not in entry and "window" not in entry and "join" not in entry
        dev_kind = (kind or device_type(entry)).strip()
        path.write_text(starter(device, dev_kind, cut_labels(deck_text, layout, device), dim=1 if is_1d else 2,
                                n_on_p=n_on_p, quick=quick), encoding="utf-8")
    if name == f"{device}.inp":            # found by its name: devices.json need not name it
        if "genius" not in entry:
            return name
        entry.pop("genius")
    else:
        entry["genius"] = name
    device_specs.save(Path(layout), data)
    return name


def vocabulary() -> dict:
    """Completion of the page's Genius editor: the workbench cards and their keywords."""
    tests = [{"name": kind, "detail": "test kind"} for kind in device_deck.KINDS]
    seen = set()
    for keys in device_deck.KEYS.values():
        for key in keys:
            if key not in seen:
                seen.add(key)
                tests.append({"name": key, "detail": ""})
    return {
        "physics": [{"name": item.name, "detail": ""} for item in fields(DeviceModels) if item.name != "traps"],
        "trap": [{"name": item["name"], "detail": item["label"]} for item in TRAP_FORM],
        "contact": [{"name": n, "detail": d} for n, d in (("Type", "GateContact | OhmicContact | SchottkyContact"), ("ID", "electrode"),
                    ("WorkFunction", "eV"), ("Label", "GDS label | top | backside | internal | a+b"),
                    ("Depth", "µm below Si surface (internal)"), ("Y", "absolute Y µm (internal)"),
                    ("Side", "both | left | right (internal)"), ("Material", "conductor"))],
        "test": tests,
        "method": [{"name": n, "detail": ""} for n in ("Type", "NS", "LS", "MaxIteration")],
    }


# ---- the device mesh of a 3D device (devices.json "mesh3d", fab_3d.mesh_options)

MESH3D_FORM = [
    _f("elements", "Elements", "prism: boxes split in two prisms (exact, largest). hybrid: the plane re-triangulated "
       "to the doping, far fewer nodes (the shipped 3D example).", "prism", ["prism", "hybrid"]),
    _f("depth", "Silicon depth (µm)", "Silicon kept below the active surface; the body contact is its bottom.", "2.5"),
    _f("h_field", "Spacing above the surface (µm)", "Largest y spacing over poly, LOCOS and spacers: 0.05 cuts the "
       "nodes about 3x with Id within 0.5 %.", "0.02"),
    _f("ratio", "Spacing growth", "y spacing growth per level away from interfaces (1.4: fewer nodes).", "1.25"),
    _f("h_surface", "Spacing at the silicon surface (µm)", "y spacing at the silicon surface and the gate "
       "dielectric.", "0.001"),
    _f("h_bulk", "Largest spacing in the silicon (µm)", "y spacing in the substrate.", "0.2"),
    _f("follow", "Levels follow the surface", "yes: smooth levels along the silicon surface (planar and LOCOS "
       "devices). no: flat levels, for fins and other vertical silicon walls.", "yes", ["yes", "no"]),
    _f("field_depth", "Fine levels down to (µm)", "Optional: depth below the active surface that keeps the spacing "
       "above the surface (fins: the fin height plus about 0.02). Empty: the deepest silicon surface.", ""),
    _f("active_mask", "Active silicon mask", "The mask drawn over the active silicon (a fin mask).",
       "ACTIVE"),
    _f("crop_x", "Crop x (µm)", "Optional: low, high in window coordinates. Crop to the contacts plus about 0.4 µm "
       "of field; leave empty for the whole window.", ""),
    _f("crop_z", "Crop z (µm)", "Optional: low, high in window coordinates (the gate pad can go).", ""),
    _f("width_um", "Drawn width (µm)", "Divides the 3D currents in the Results table to compare with 2D (per µm), "
       "and turns the physics card's contact_res (Ω·µm) into Ω per contact.", ""),
]


MESH3D_WORDS = ("elements", "active_mask")


def mesh3d_values(values: dict) -> tuple[dict, float | None]:
    """(the "mesh3d" entry, width_um) from the form's text values; defaults are left out."""
    defaults = {f["name"]: f["default"] for f in MESH3D_FORM}
    out = {}
    for key in ("elements", "active_mask", "depth", "h_surface", "h_field", "h_bulk", "field_depth", "ratio"):
        value = str(values.get(key, "")).strip()
        if value and value != defaults[key]:
            out[key] = value if key in MESH3D_WORDS else _number(value, key)
    if str(values.get("follow", "")).strip() == "no":
        out["follow"] = False
    for key in ("crop_x", "crop_z"):
        value = str(values.get(key, "")).strip()
        if value:
            parts = [part for part in re.split(r"[,\s]+", value) if part]
            if len(parts) != 2:
                raise ValueError(f"{key}: write low, high (µm).")
            low, high = (_number(part, key) for part in parts)
            if low >= high:
                raise ValueError(f"{key}: low must be below high.")
            out[key] = [low, high]
    width = str(values.get("width_um", "")).strip()
    return out, (_number(width, "width_um") if width else None)


def _number(text: str, what: str) -> float:
    try:
        value = float(text)
    except ValueError:
        raise ValueError(f"{what}: {text!r} is not a number.") from None
    if not value > 0 and what not in {"crop_x", "crop_z"}:
        raise ValueError(f"{what} must be positive.")
    return value


def mesh3d_form(entry: dict) -> list[dict]:
    """The form of a 3D device's mesh settings, filled from its devices.json entry."""
    mesh = entry.get("mesh3d") or {}
    out = []
    for field in MESH3D_FORM:
        field = dict(field)
        key = field["name"]
        if key == "width_um" and entry.get("width_um") is not None:
            field["default"] = f"{entry['width_um']:g}"
        elif key in ("crop_x", "crop_z") and key in mesh:
            field["default"] = ", ".join(f"{v:g}" for v in mesh[key])
        elif key in mesh:
            field["default"] = ("yes" if mesh[key] else "no") if key == "follow" else (
                str(mesh[key]) if key in MESH3D_WORDS else f"{mesh[key]:g}")
        out.append(field)
    return out


def save_mesh3d(layout: Path, device: str, values: dict) -> dict:
    """Write a 3D device's mesh settings (and width) into devices.json; gives the new entry."""
    import fab_3d
    data = json.loads(Path(layout).read_text(encoding="utf-8"))
    entry = (data.get("devices") or {}).get(device)
    if not (isinstance(entry, dict) and "window" in entry and "cut" not in entry):
        raise ValueError(f"{device} is not a 3D window.")
    mesh, width = mesh3d_values(values)
    shown = {f["name"] for f in MESH3D_FORM}      # settings the form does not show stay (top_cap, half_z)
    mesh = {**{k: v for k, v in (entry.get("mesh3d") or {}).items() if k not in shown}, **mesh}
    fab_3d.check_mesh(mesh, device)          # what the run will accept, before anything is written
    if mesh:
        entry["mesh3d"] = mesh
    else:
        entry.pop("mesh3d", None)
    if width is None:
        entry.pop("width_um", None)
    else:
        entry["width_um"] = width
    device_specs.save(Path(layout), data)
    return entry


# ---- the joined mesh of a 2.5D device (devices.json "extrude", fab_25d)

EXTRUDE_FORM = [
    _f("width_um", "Drawn width (µm)", "The channel width. The mesh models half of it (Z = 0 is the middle of the channel, "
       "on the base cut): the Results table divides the currents by width_um / 2 to give them per µm.", ""),
    _f("half_width", "Active edge at Z (µm)", "Optional: where the active area ends across the width, from the base cut. "
       "Empty: width_um / 2.", ""),
    _f("dy_step", "Surface drop per Z plane (µm)", "The Z planes follow the width cuts' silicon surface: a new plane "
       "once it has dropped this much (or its whole drop so far, if more) since the last one, so the bird's beak tip "
       "is resolved finely and the thick field oxide coarsely. Smaller: more planes; each adds one copy of the base "
       "cut's nodes.", "0.02"),
    _f("dz_max", "Largest Z plane spacing (µm)", "Where the surface does not change (the middle of the channel, under "
       "the field oxide) the planes are at most this far apart.", "0.5"),
    _f("recess", "Carve below the surface (µm)", "Each width cut sits with its silicon surface at the base cut on the "
       "base cut's surface; its oxide is carved only where its silicon lies deeper than this below that surface "
       "(the LOCOS edge), so that Å differences between the two process runs do not cut into the channel.", "0.005"),
    _f("blend", "Doping from the width cuts", "scale: the base cut's doping, changed across the width as the width "
       "cut's changes from its value at the base cut (a S/D that ends at the active edge falls off, a field implant "
       "is added); Z = 0 stays the 2D device. max: the larger of the two. add: summed. replace: the width cut's.",
       "scale", ["scale", "max", "add", "replace"]),
    _f("carve", "Carve their oxide", "yes: silicon where a width cut has oxide becomes oxide (LOCOS bird's beak, "
       "field oxide under the poly).", "yes", ["yes", "no"]),
    _f("crop_x", "Crop X (µm)", "Optional: low, high in base cut X. Smaller meshes run faster; keep the contacts.", ""),
    _f("y_max", "Depth (µm)", "Optional: the deepest y kept (the body contact is the bottom of the silicon).", ""),
]


def extrude_form(entry: dict) -> list[dict]:
    """The form of a 2.5D device's joined mesh, filled from its devices.json entry; one X-range field
    per width cut (empty: where its masks match, fab_25d.plan_join)."""
    raw = entry.get("extrude") or {}
    out = []
    for field in EXTRUDE_FORM:
        field = dict(field)
        key = field["name"]
        if key == "width_um" and entry.get("width_um") is not None:
            field["default"] = f"{entry['width_um']:g}"
        elif key == "crop_x" and key in raw:
            field["default"] = ", ".join(f"{v:g}" for v in raw[key])
        elif key == "carve" and key in raw:
            field["default"] = "yes" if raw[key] else "no"
        elif key in raw:
            field["default"] = str(raw[key]) if key == "blend" else f"{raw[key]:g}"
        out.append(field)
    for cut in (entry.get("join") or {}).get("cuts") or []:
        spans = (raw.get("x_ranges") or {}).get(cut)
        out.append(_f("x_ranges:" + cut, f"X ranges of {cut} (µm)", "Optional: where this width cut applies along the base "
                      "cut, as low-high, low-high. Empty: where the masks across the width match its own (Devices shows it).",
                      ", ".join(f"{lo:g}-{hi:g}" for lo, hi in spans) if spans else ""))
    return out


def extrude_values(values: dict) -> tuple[dict, float | None]:
    """(the "extrude" entry, width_um) from the form's text values; defaults are left out."""
    import fab_25d
    out = {}
    for key in ("half_width", "dy_step", "dz_max", "recess", "y_max"):
        value = str(values.get(key, "")).strip()
        if value and not (key in fab_25d.DEFAULTS and float(value or 0) == fab_25d.DEFAULTS[key]):
            out[key] = _number(value, key)
    blend = str(values.get("blend", "")).strip() or fab_25d.DEFAULTS["blend"]
    if blend != fab_25d.DEFAULTS["blend"]:
        out["blend"] = blend
    if str(values.get("carve", "yes")).strip() == "no":
        out["carve"] = False
    value = str(values.get("crop_x", "")).strip()
    if value:
        parts = [part for part in re.split(r"[,\s]+", value) if part]
        if len(parts) != 2:
            raise ValueError("crop_x: write low, high (µm).")
        out["crop_x"] = [float(parts[0]), float(parts[1])]
    ranges = {}
    for key, value in values.items():
        if key.startswith("x_ranges:") and str(value).strip():
            spans = []
            for part in re.split(r"[,;]\s*", str(value).strip()):
                match = re.fullmatch(r"\s*(-?[\d.eE+]+)\s*(?:-|to|–)\s*(-?[\d.eE+]+)\s*", part)
                if not match:
                    raise ValueError(f"{key[9:]}: write the X ranges as low-high, low-high (µm).")
                spans.append([float(match[1]), float(match[2])])
            ranges[key[9:]] = spans
    if ranges:
        out["x_ranges"] = ranges
    width = str(values.get("width_um", "")).strip()
    return out, (_number(width, "width_um") if width else None)


def save_extrude(layout: Path, device: str, values: dict) -> dict:
    """Write a 2.5D device's mesh settings (and width) into devices.json; gives the new entry."""
    import fab_25d
    data = json.loads(Path(layout).read_text(encoding="utf-8"))
    entry = (data.get("devices") or {}).get(device)
    if not fab_25d.is_joined(entry):
        raise ValueError(f"{device} is not a 2.5D device.")
    raw, width = extrude_values(values)
    fab_25d.check_extrude(raw, device)       # what the run will accept, before anything is written
    if raw:
        entry["extrude"] = raw
    else:
        entry.pop("extrude", None)
    if width is None:
        entry.pop("width_um", None)
    else:
        entry["width_um"] = width
    device_specs.save(Path(layout), data)
    return entry
