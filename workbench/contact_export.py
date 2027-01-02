"""Prepare explicitly assigned SUPREM4 contacts for the existing Genius exporter."""

from dataclasses import asdict, dataclass, fields, replace
from math import exp, isfinite
from pathlib import Path
import re
import shutil
import sys
import tempfile

from electrical import IDENTIFIER
import thermal
from runner import ROOT

VIEWER_DIR = str(ROOT / "suprem_viewer")
if VIEWER_DIR not in sys.path:
    sys.path.insert(0, VIEWER_DIR)

from make_genius_contacts import (  # noqa: E402
    SILICIDE_TIF_MATERIALS, SUPREM_MATERIAL_TO_TIF, ContactSpec, build_edges, insulator_interfaces, write_deck, write_tif,
)

HEAT_SINK = "heat sink"            # the kind of a boundary that only takes heat (thermal.add_thermal gives it its resistance)
TERMINALS = {
    "MOSFET": (("Source", "ohmic"), ("Drain", "ohmic"), ("Gate", "gate"), ("Body", "ohmic")),
    "Diode": (("Anode", "ohmic"), ("Cathode", "ohmic")),
    "BJT": (("Emitter", "ohmic"), ("Base", "ohmic"), ("Collector", "ohmic")),
    "Custom": (),
}
SILICIDES = frozenset(SILICIDE_TIF_MATERIALS)         # TiSi2, CoSi, CoSi2, NiSi, NiSi2
RESISTIVE_TIF_MATERIALS = {
    4: "Al", 6: "Al", 9: "Al", 10: "TiSi2", 11: "Al",
    12: "Al", 13: "CoSi2", 14: "Al", 15: "NiSi", 16: "NiSi2", 17: "CoSi",
}
CONDUCTORS = {4, 6, 9, 10, 11, 12, 13, 14, 15, 16, 17}    # poly, Al, Ti, TiSi2, Mo, Co, CoSi2, Ni, NiSi, NiSi2, CoSi


def active_conductors(models=None):
    """Material IDs treated as equipotential electrodes (merged on contact) for the given models."""
    c = set(CONDUCTORS)
    if models is not None and models.poly_depletion:
        c.discard(4)
    if models is not None and models.silicide_resistive:
        c -= SILICIDES
    return c


def conductor_regions(triangles, regions, conductors=CONDUCTORS):
    """Regions that are equipotential electrodes: those of the conductor materials and, with resistive silicides,
    a silicide on a poly gate.  It carries no direct current, and solved as a film it would cut the poly off from
    the metal above (export failed until 2026-12-30).  A silicide that also touches silicon stays resistive."""
    found = {index for index, region in regions.items() if region.mat_id in conductors}
    if 4 in conductors and not SILICIDES <= set(conductors):
        touches = {index: set() for index, region in regions.items() if region.mat_id in SILICIDES}
        for shared in build_edges(triangles)[2].values():
            for index in shared & touches.keys():
                touches[index].update(regions[other].mat_id for other in shared)
        found |= {index for index, mats in touches.items() if 4 in mats and 3 not in mats}
    return found


BBT_MODELS = ("off", "local", "hurkx", "nonlocal")
BBT_CONSTANTS = ("genius", "indirect")
TAT_MODELS = ("off", "hurkx", "nonlocal")
# Kane's constants for phonon-assisted tunneling in silicon, 4e14 F^2.5 exp(-1.9e7 V/cm / F) (Hurkx, Klaassen, Knuvers 1992),
# in Genius' form A / sqrt(Eg) F^P exp(-B Eg^1.5 / F) with Eg = 1.124 eV
BBT_INDIRECT = "real<A.BTBT>=4.241e14 real<B.BTBT>=1.594e7 real<P.BTBT>=2.5"
GATE_TUNNELING = ("off", "direct", "fn")
SRH_OFF = 1e30       # lifetime (s) that turns Shockley-Read-Hall off
QUANTUM_MODELS = ("off", "on", "holes", "both")
MOBILITY_MODELS = ("Genius default", "IALM", "Lucent", "Philips", "Lombardi", "HP", "Constant")
# A deck line "# @env NAME=VALUE" sets NAME in that Genius job's environment (runner.deck_environment);
# Genius reads some model switches, such as the van Dort quantum correction, from its environment.
ENV_DIRECTIVE = "# @env"


@dataclass(frozen=True)
class TrapCard:
    """One `trap` card of a device file: traps in the silicon (bulk) or at its insulator interfaces."""
    type: str = "interface"
    charge: str = "acceptor"     # acceptor: negative when occupied; donor: positive when empty
    density: float = 0.0         # level: cm^-3 or cm^-2; tail: at the band edge, per eV
    energy: float = 0.0          # level: eV from midgap, positive towards the conduction band
    sigma: float = 1e-15         # capture cross section for electrons and holes, cm^2
    sigma_n: float | None = None
    sigma_p: float | None = None
    shape: str = "level"         # tail: density exp(-(distance from the band edge)/width): acceptors below the
    width: float = 0.05          #       conduction band, donors above the valence band

    def check(self):
        if self.type not in ("bulk", "interface"):
            raise ValueError("trap type= is bulk or interface.")
        if self.charge not in ("acceptor", "donor"):
            raise ValueError("trap charge= is acceptor or donor.")
        if self.shape not in ("level", "tail"):
            raise ValueError("trap shape= is level or tail.")
        if not isfinite(self.density) or not 0 < self.density <= (1e21 if self.type == "bulk" else 1e15):
            raise ValueError("trap needs density= above 0: cm^-3 up to 1e21 in the bulk, cm^-2 up to 1e15 at interfaces (shape=tail: per eV).")
        if not isfinite(self.energy) or abs(self.energy) > 0.56:
            raise ValueError("trap energy= is in eV from midgap, between -0.56 (valence band) and 0.56 (conduction band).")
        if not isfinite(self.width) or not 0.005 <= self.width <= 0.5:
            raise ValueError("trap width= is the decay of a tail in eV, between 0.005 and 0.5.")
        for sigma in (self.sigma, self.sigma_n, self.sigma_p):
            if sigma is not None and (not isfinite(sigma) or not 0 <= sigma <= 1e-10):
                raise ValueError("trap sigma= is a capture cross section between 0 and 1e-10 cm^2.")
        if not any(self.sigmas()):       # Genius would leave the trap out with no more than a warning
            raise ValueError("trap sigma= is 0 for electrons and for holes: such a trap is never filled. Give one of them a cross section.")

    def sigmas(self):
        """(for electrons, for holes)"""
        return tuple(self.sigma if value is None else value for value in (self.sigma_n, self.sigma_p))

    def levels(self):
        """[(energy, density)]: a level, or a tail as up to TRAP_LEVELS levels, each with its share at its mean energy."""
        if self.shape == "level":
            return [(self.energy, self.density)]
        end = min(8 * self.width, 0.56)
        step, out = end / TRAP_LEVELS, []
        for k in range(TRAP_LEVELS):
            a, b = k * step / self.width, (k + 1) * step / self.width
            share = exp(-a) - exp(-b)
            depth = self.width * ((a + 1) * exp(-a) - (b + 1) * exp(-b)) / share
            out.append(((0.56 - depth) * (1 if self.charge == "acceptor" else -1), self.density * self.width * share))
        return out

    def cards(self, region, interfaces):
        """The Genius cards in one silicon region."""
        where = ([f"string<Type>=Interface string<interface>={name}" for name in own_interfaces(region, interfaces)]
                 if self.type == "interface" else ["string<Type>=Bulk"])
        density = "IF.Density" if self.type == "interface" else "Bulk.Density"
        electrons, holes = self.sigmas()
        return [f"PMI Region={region} Type=Trap {place} string<chargetype>={self.charge.capitalize()} double<energy>={energy:.4f} "
                f"double<{density}>={value:.5g} double<sigman>={electrons:g} double<sigmap>={holes:g}"
                for place in where for energy, value in self.levels()]


@dataclass(frozen=True)
class DeviceModels:
    """Genius physics written into the equilibrium deck.  The defaults keep the plain export; the
    UCB CMOS180 Table 6 runs (decks/ucbcmos180/prepare_electrical.py) used CMOS180."""
    mobility: str = "Genius default"
    # fixed charge on every semiconductor/insulator interface (Si, PolySi with Ox, Nit; cm^-2).  Written
    # for every such interface, also when 0: Genius' own default is +1e10 (2026-12-02, audit G5)
    qf: float = 0.0
    fermi: bool = False          # Fermi-Dirac statistics (Boltzmann when False)
    damping: bool = True         # potential damping, 80 Newton iterations (robust start)
    # Gate depletion (2026-11-30): keep the poly a doped semiconductor (Genius PolySi) contacted by
    # the silicide / metal on top, instead of an ideal metal gate.  poly_active_max caps the
    # electrically active poly doping (cm^-3; 0 = SUPREM's value): SUPREM-IV activates all poly
    # dopant, but real poly holds much of it inactive at grain boundaries (CMOS161 C-V: 2e19).
    poly_depletion: bool = False
    poly_active_max: float = 0.0
    # van Dort (1994) quantum-mechanical band-gap widening in the inversion layer (Genius
    # GENIUS_VANDORT=1).  It raises |Vt| by roughly 0.1 V at 10 nm oxides (CMOS161 calibration).
    vandort: bool = False
    # Lumped resistance of each source/drain contact (ohm x um of width; Genius CONTACT Res for its
    # Z.Width = 1 um). For example CMOS161 Table 8: Rc 79 / 16 ohm on W = 2.5 um -> 198 / 40 ohm um.
    contact_res: float = 0.0
    # Interface trap density (cm^-2 eV^-1) on every Si / insulator interface, uniform over the gap:
    # acceptor-like above midgap, donor-like below, as 12 Genius trap levels 0.1 eV apart (2026-12-10).
    # Low-temperature films need it: the SiOG PFET (Nassar 2011, 50 nm LPCVD oxide, 600 C) fits 1e12.
    dit: float = 0.0
    # Charge that scatters the channel carriers of IALM (its NINT, cm^-2, one value for both carriers). It
    # belongs to the process: set the same value on the NMOS and the PMOS of one process. It changes only the
    # mobility, not the electrostatics (that is qf and dit). None = Genius' default; 0 = no such scattering.
    nint: float | None = None
    # off; on = density-gradient electrons, holes = holes, both = both, in silicon (Genius Type=QDDM; replaces the van
    # Dort correction). The carrier of the channel is the one that needs it; both also covers accumulation. Thin
    # fins and films, where both surfaces confine the carriers (2026-12-22, 6-14 nm slabs against
    # Schroedinger-Poisson).
    quantum: str = "off"
    # Band-to-band tunneling (gate-induced drain leakage): local = the field alone, A F^P exp(-B/F);
    # hurkx = the same times Hurkx's carrier factor (no net tunneling in equilibrium). The factor can lower
    # the leakage 100x (10 nm FinFET, 2026-12-22), so A and B fitted without it need local. Parameters:
    # Genius' Si defaults unless the file has a PMI Type=Band card (A.BTBT, B.BTBT, P.BTBT) or bbt_constants = indirect.
    # nonlocal = along the path from the valence to the conduction band, holes and electrons at its two ends (2D; 2026-12-31).
    bbt: str = "off"
    bbt_constants: str = "genius"    # of local and hurkx: genius = its direct-gap formula; indirect = BBT_INDIRECT
    # Resistive silicide mode (TiSi2, CoSi2, NiSi, NiSi2): keep silicide regions as Genius Resistance
    # regions with their real bulk conductivity (15 uOhm*cm CoSi2/NiSi, 45 uOhm*cm NiSi2, 16 uOhm*cm C54 TiSi2)
    # and enable GLOBAL ResistiveMetal=true instead of collapsing silicide into an ideal Elec electrode.
    silicide_resistive: bool = False
    # Schottky contacts: thermionic-field and field emission through the barrier, with image-force
    # lowering (Genius Tunneling=, 2026-12-30). off = thermionic emission over the barrier only. The masses
    # (in m0) are silicon's: electrons 0.19 = complex band structure of Si[111] at CoSi2/Si; holes 0.16 = the
    # light-hole mass (matches NiSi on p+ Si, Stavitski 2008, with the image-rounded WKB barrier).
    schottky_tunneling: bool = True
    schottky_mn: float = 0.19
    schottky_mp: float = 0.16
    # Leakage and generation in silicon, one switch each (bbt, dit and schottky_tunneling above are the others).
    # The defaults are Genius' own, so a deck without them is unchanged.
    srh: bool = True             # Shockley-Read-Hall recombination and generation at midgap traps
    srh_tau: float = 1e-7        # its lifetime at low doping (s, both carriers): tau / (1 + N / 5e16 cm^-3)
    auger: bool = True
    # Trap-assisted tunneling. hurkx = the field shortens the SRH lifetimes (Hurkx 1992; on means this one); nonlocal = the
    # traps exchange carriers with the bands along paths (2D, slower, also below 250 K). 2026-12-31
    tat: str = "off"
    impact: bool = False         # impact ionization (Valdinoci) in every test; a test's impact= turns it on for that test
    surface_recomb: float = 0.0  # recombination velocity of the silicon surface under insulators (cm/s, both carriers)
    # Current through the gate insulator, solved together with the device: it leaves the channel and enters the gate.
    # direct = tunneling at every oxide voltage, Fowler-Nordheim included; fn = the Fowler-Nordheim formula alone;
    # hot_carrier = lucky electrons and holes from the channel. Data: suprem4/doc/gate_tunneling_validation.md
    gate_tunneling: str = "off"
    hot_carrier: bool = False
    # The ambient temperature (K), and self-heating (thermal.py): off = the whole device stays at temp; lattice = with the
    # heat equation; energy = with the carrier temperatures too. rth: thermal resistance from the simulated backside to the
    # ambient, K um/W (for 1 um of width); 0 = the backside stays at temp.
    temp: float = 300.0
    self_heating: str = "off"
    rth: float = 0.0
    traps: tuple = ()            # the `trap` cards of the device file (TrapCard), besides dit

    def __post_init__(self):
        object.__setattr__(self, "traps", tuple(trap if isinstance(trap, TrapCard) else TrapCard(**trap) for trap in self.traps))
        if isinstance(self.quantum, bool):          # projects saved before holes were an option
            object.__setattr__(self, "quantum", "on" if self.quantum else "off")     # the class is frozen
        if isinstance(self.tat, bool) or self.tat == "on":
            object.__setattr__(self, "tat", "hurkx" if self.tat else "off")

    @property
    def density_gradient(self) -> str:
        """The MODEL parameter of the density-gradient carrier, or an empty string."""
        return {"on": "DG.Elec=true", "holes": "DG.Hole=true", "both": "DG.Elec=true DG.Hole=true"}.get(self.quantum, "")

    @property
    def schottky_options(self) -> str:
        """The settings of a Schottky card that differ from Genius' defaults."""
        if not self.schottky_tunneling:
            return " Tunneling=false"
        return "".join(f" {key}={value:g}" for key, value, default in (
            ("Tunnel.mn", self.schottky_mn, 0.19), ("Tunnel.mp", self.schottky_mp, 0.16)) if value != default)

    def check(self):
        for value in (self.schottky_mn, self.schottky_mp):
            if not isfinite(value) or not 0.01 <= value <= 5:
                raise ValueError("Enter a tunneling mass (schottky_mn, schottky_mp) between 0.01 and 5 m0.")
        if self.quantum not in QUANTUM_MODELS:
            raise ValueError(f"quantum= is one of {', '.join(QUANTUM_MODELS)}.")
        if self.mobility not in MOBILITY_MODELS:
            raise ValueError(f"Unknown mobility model {self.mobility}.")
        if self.bbt not in BBT_MODELS:
            raise ValueError(f"bbt= is one of {', '.join(BBT_MODELS)}.")
        if self.bbt_constants not in BBT_CONSTANTS:
            raise ValueError(f"bbt_constants= is one of {', '.join(BBT_CONSTANTS)}.")
        if self.bbt_constants != "genius" and self.bbt not in ("local", "hurkx"):
            raise ValueError("bbt_constants=indirect belongs to bbt=local and bbt=hurkx (bbt=nonlocal has these constants already).")
        if self.tat not in TAT_MODELS:
            raise ValueError(f"tat= is one of {', '.join(TAT_MODELS)}.")
        if not isfinite(self.qf) or abs(self.qf) > 1e14:
            raise ValueError("Enter an interface charge between -1e14 and 1e14 cm^-2.")
        if not isfinite(self.poly_active_max) or not 0 <= self.poly_active_max <= 1e22:
            raise ValueError("Enter an active poly limit between 0 (none) and 1e22 cm^-3.")
        if not isfinite(self.contact_res) or not 0 <= self.contact_res <= 1e6:
            raise ValueError("Enter a contact resistance between 0 and 1e6 ohm um.")
        if not isfinite(self.dit) or not 0 <= self.dit <= 1e14:
            raise ValueError("Enter an interface trap density between 0 and 1e14 cm^-2 eV^-1.")
        if self.gate_tunneling not in GATE_TUNNELING:
            raise ValueError(f"gate_tunneling= is one of {', '.join(GATE_TUNNELING)}.")
        if not isfinite(self.srh_tau) or not 1e-15 <= self.srh_tau <= 1:
            raise ValueError("Enter an SRH lifetime (srh_tau) between 1e-15 and 1 s.")
        if not isfinite(self.surface_recomb) or not 0 <= self.surface_recomb <= 1e8:
            raise ValueError("Enter a surface recombination velocity between 0 (off) and 1e8 cm/s.")
        if self.tat != "off" and not self.srh:
            raise ValueError(f"tat={self.tat} acts on the SRH traps: it needs srh=on.")
        if "nonlocal" in (self.bbt, self.tat) and self.self_heating != "off":
            raise ValueError("bbt=nonlocal and tat=nonlocal do not work with self_heating=. Use bbt=hurkx and tat=hurkx there.")
        thermal.check(self)
        for trap in self.traps:
            trap.check()
        if self.nint is not None:
            if not isfinite(self.nint) or not 0 <= self.nint <= 1e14:
                raise ValueError("Enter a scattering charge (nint) between 0 and 1e14 cm^-2.")
            if self.mobility != "IALM":
                raise ValueError("nint= is a parameter of the IALM mobility: it needs mobility=IALM.")


    def to_dict(self):
        return asdict(self)

    @classmethod
    def from_dict(cls, data, **overrides):
        """Models from a saved project; unknown keys are rejected, missing keys keep their defaults."""
        known = {field.name for field in fields(cls)}
        values = {**(data or {}), **overrides}
        unknown = sorted(set(values) - known)
        if unknown:
            raise ValueError(f"Unknown device model setting(s): {', '.join(unknown)}.")
        models = cls(**values)
        models.check()
        return models


CMOS180 = DeviceModels(mobility="Lucent", qf=1e10, fermi=False, damping=True)
# The calibrated device set of the 2026 release (CMOS161 benchmark, suprem4/doc/ucb_cmos161_benchmark.md):
# IALM mobility with its calibrated Si MOS defaults and the van Dort QM correction.
CALIBRATED_2026 = DeviceModels(mobility="IALM", qf=1e10, fermi=False, damping=True, vandort=True)


def contact_mesh(triangles, regions, contacts, conductors=CONDUCTORS):
    if not contacts:
        raise ValueError("Assign at least one contact before generating a Genius deck.")
    unsupported = {region.mat_id for region in regions.values()} - SUPREM_MATERIAL_TO_TIF.keys()
    if unsupported:
        materials = ", ".join(map(str, sorted(unsupported)))
        raise ValueError(f"The Genius exporter cannot translate SUPREM4 material IDs {materials}. "
                         "Use a device checkpoint with supported materials.")
    names = [contact.name.casefold() for contact in contacts]
    if any(not IDENTIFIER.fullmatch(contact.name) for contact in contacts) or len(set(names)) != len(names):
        raise ValueError("Contact names must be unique Genius labels, without spaces.")
    edges, numbers, owners = build_edges(triangles)
    by_number = {numbers[edge]: edge for edge in edges}
    links = {index: set() for index in conductor_regions(triangles, regions, conductors)}
    for shared in owners.values():
        conductive = shared & links.keys()
        for index in conductive:
            links[index].update(conductive - {index})

    # a contact wired to several conductors (Label=a+b: force and sense fingers) is one electrode
    for contact in contacts:
        for other in contact.tied or ():
            if contact.region in links and other in links:
                links[contact.region].add(other)
                links[other].add(contact.region)

    group_of = {}
    for index in links:
        if index in group_of:
            continue
        stack = [index]
        group_of[index] = index
        while stack:
            for other in links[stack.pop()]:
                if other not in group_of:
                    group_of[other] = index
                    stack.append(other)

    assigned_groups = {}
    selected_edges = set()
    for contact in contacts:
        if contact.kind not in {"ohmic", "gate", "schottky"}:
            raise ValueError(f"Unsupported contact type for {contact.name}.")
        if contact.kind in {"gate", "schottky"} and (not isfinite(contact.work_function) or contact.work_function <= 0):
            raise ValueError(f"Enter a positive work function for {contact.name}.")
        if contact.target == "region":
            group = group_of.get(contact.region)
            if group is None and contact.region in regions and regions[contact.region].mat_id in SILICIDES:
                # A directly contacted resistive silicide (no metal pad above it) stays an unmerged region.
                group = contact.region
            if group is None:
                raise ValueError(f"Select a metal or polysilicon region for {contact.name}. "
                                 "Use exposed edges for a direct semiconductor contact."
                                 + (" With gate depletion on, contact the gate on the silicide or metal "
                                    "above the poly." if 4 not in conductors else ""))
            if group in assigned_groups:
                other = assigned_groups[group]
                raise ValueError(f"{other} and {contact.name} are on the same connected conductor.")
            assigned_groups[group] = contact.name
            continue
        if contact.target != "boundary":
            raise ValueError(f"Unsupported contact target for {contact.name}.")
        if not contact.edges:
            raise ValueError(f"Select at least one exposed boundary edge for {contact.name}.")
        allowed_mats = ({1, 2, 5} | ({4} if 4 not in conductors else set())) if contact.kind == "gate" else (
            {3} | ({4} if 4 not in conductors else set())
        )
        for number in contact.edges:
            adjoining = owners.get(by_number.get(number), ())
            if len(adjoining) != 1 or regions[next(iter(adjoining))].mat_id not in allowed_mats:
                what = "insulator or PolySi" if contact.kind == "gate" else "exposed silicon"
                raise ValueError(f"{contact.name} includes an edge that is not {what}.")
            if number in selected_edges:
                raise ValueError(f"An edge for {contact.name} is already assigned to another contact.")
            selected_edges.add(number)

    unassigned = sorted(set(group_of.values()) - assigned_groups.keys())
    if unassigned:
        ids = ", ".join(map(str, unassigned))
        raise ValueError(f"Assign a terminal to each conductive island before export. Unassigned regions: {ids}.")

    representatives = sorted({group_of.get(i, i) for i in regions})
    renumber = {old: i for i, old in enumerate(representatives, start=1)}

    def region_number(index):
        return renumber[group_of.get(index, index)]

    new_regions = {number: replace(regions[index], idx=number)
                   for index, number in renumber.items()}
    new_tris = [replace(tri, region=region_number(tri.region)) for tri in triangles]
    _, new_edge_numbers, _ = build_edges(new_tris)
    new_contacts = [
        replace(contact, region=region_number(contact.region)) if contact.target == "region"
        else replace(contact, edges=sorted(new_edge_numbers[by_number[edge]] for edge in contact.edges))
        for contact in contacts
    ]
    return new_tris, new_regions, new_contacts


def tif_region_names(tif):
    """region index -> (TIF material, name) as written in the TIF file"""
    names = {}
    for line in Path(tif).read_text().splitlines():
        if line.startswith("r "):
            _, idx, material, name = line.split()[:4]
            names[int(idx)] = (material, name)
    return names


TRAP_LEVELS = 12   # 0.1 eV apart over the Si gap, the midgap at the boundary between them
OXYNITRIDE_PERMITTIVITY = 6.5   # relative permittivity of SUPREM OxNi (mat_id=5) in Genius SiO2 PMI


def own_interfaces(region, interfaces):
    return [name for name in interfaces if name.startswith(f"{region}_to_") or name.endswith(f"_to_{region}")]


def trap_lines(region, interfaces, dit):
    """Genius PMI trap cards for a uniform Dit (cm^-2 eV^-1) on each insulator interface of a Si region.
    Energies are from midgap (Genius Et); the upper half is acceptor-like, the lower half donor-like, so
    the interface is neutral with the Fermi level at midgap."""
    if not dit > 0:
        return []
    step = 1.12 / TRAP_LEVELS
    lines = []
    for name in own_interfaces(region, interfaces):
        for k in range(TRAP_LEVELS):
            energy = -0.56 + (k + 0.5) * step
            kind = "Acceptor" if energy > 0 else "Donor"
            lines.append(f"PMI Region={region} Type=Trap string<Type>=Interface string<interface>={name} "
                         f"string<chargetype>={kind} double<energy>={energy:.4f} "
                         f"double<IF.Density>={dit * step:.4g} double<sigman>=1e-15 double<sigmap>=1e-15")
    return lines


def leakage_cards(region, interfaces, models):
    """(PMI cards, MODEL words) of the leakage and generation mechanisms in one Si region, as far as they differ
    from Genius' defaults."""
    band = []
    if not models.srh or models.srh_tau != 1e-7:
        tau = models.srh_tau if models.srh else SRH_OFF
        band += [f"real<TAUN0>={tau:g}", f"real<TAUP0>={tau:g}"]
    if not models.auger:
        band += ["real<AUGN>=0", "real<AUGP>=0"]
    if models.bbt_constants == "indirect":
        band.append(BBT_INDIRECT)
    if models.surface_recomb > 0:
        band += [f"real<STAUN>={models.surface_recomb:g}", f"real<STAUP>={models.surface_recomb:g}"]
    cards = trap_lines(region, interfaces, models.dit)
    for trap in models.traps:
        cards += trap.cards(region, interfaces)
    if band:
        cards.append(f"PMI Region={region} Type=Band Model=Default {' '.join(band)}")
    if models.impact:
        cards.append(f"PMI Region={region} Type=Impact Model=Valdinoci")
    words = ["Trap=true"] if models.dit > 0 or models.traps else []
    if models.density_gradient:
        words.append(models.density_gradient)
    if models.bbt != "off":
        words.append(f"BBT={models.bbt}")
    if models.tat != "off":
        words.append(f"TAT={models.tat}")
    if models.impact:
        words += ["II=Local", "II.Force=GradQf"]
    if models.gate_tunneling != "off":
        words.append({"direct": "Dir.Tunneling=true", "fn": "FN.Tunneling=true"}[models.gate_tunneling])
    if models.hot_carrier:
        words.append("HotCarrier=true")
    if models.gate_tunneling != "off" or models.hot_carrier:
        words.append("Tunneling.SelfConsistent=true")
    return cards, words


def add_leakage(head, region, models):
    """A Genius deck header with the leakage settings of a Si region, where it does not have them yet: the 3D device
    mesh writes its own header (process3d.device), which knows only band-to-band tunneling."""
    interfaces = re.findall(r"^BOUNDARY\s+Type=InsulatorInterface\s+ID=(\S+)", head, flags=re.M)
    cards, words = leakage_cards(region, interfaces, models)
    cards = [card for card in cards if card not in head]

    def model(match):
        have = {word.split("=", 1)[0].casefold() for word in match[0].split()}
        return " ".join([match[0].rstrip(), *(w for w in words if w.split("=", 1)[0].casefold() not in have)])
    head = re.sub(rf"^MODEL\s+Region={re.escape(region)}\b.*$", model, head, flags=re.M)
    return re.sub(rf"^MODEL\s+Region={re.escape(region)}\b", lambda m: "\n".join([*cards, m[0]]), head, count=1, flags=re.M)


def write_model_deck(deck, tif, triangles, contacts, models, regions=None):
    """the equilibrium deck with the chosen models (Genius interface IDs are the sorted region names)"""
    models.check()
    names = tif_region_names(tif)
    silicon = [name for material, name in names.values() if material == "Si"]
    poly = [name for material, name in names.values() if material == "PolySi"]
    oxynitrides = [names[idx][1] for idx, reg in (regions or {}).items()
                   if reg.mat_id == 5 and idx in names]
    resistive_sil = models.silicide_resistive and any(
        mat in SILICIDE_TIF_MATERIALS.values() for mat, _ in names.values()
    )
    # every Si/PolySi - Ox/Nit interface (2026-12-02, audit G5); contact_mesh gives dense region ids,
    # so the TIF indices are the triangle region ids
    interfaces = insulator_interfaces(triangles, names)
    # Map region adjacency when resistive silicides are present so Schottky contacts on Al/metal
    # over a resistive silicide place MetalSchottkyInterface on the silicide/semiconductor interface,
    # and gate contacts set the gate metal's work function via PMI AFFINITY.
    sil_schottky_ifaces = []
    sil_affinities = {}
    if resistive_sil and regions:
        _, _, edge_owners = build_edges(triangles)
        adj = {idx: set() for idx in names}
        for shared in edge_owners.values():
            if len(shared) == 2:
                a, b = tuple(shared)
                if a in adj and b in adj:
                    adj[a].add(b)
                    adj[b].add(a)
        sil_ids = {idx for idx, (mat, _) in names.items() if mat in SILICIDE_TIF_MATERIALS.values()}
        semi_ids = {idx for idx, (mat, _) in names.items() if mat in {"Si", "PolySi"}}
        for contact in contacts:
            reg_id = getattr(contact, "region", None)
            if contact.kind == "schottky" and reg_id in adj:
                for s_id in sorted((adj[reg_id] | {reg_id}) & sil_ids):
                    sil_name = names[s_id][1]
                    if contact.work_function > 0:
                        sil_affinities[sil_name] = contact.work_function
                    for sc_id in sorted(adj[s_id] & semi_ids):
                        pair = sorted((sil_name, names[sc_id][1]))
                        sil_schottky_ifaces.append(f"{pair[0]}_to_{pair[1]}")
            elif contact.kind == "gate" and contact.target == "boundary" and not models.poly_depletion and reg_id in names and contact.work_function > 0:
                sil_affinities[names[reg_id][1]] = contact.work_function
    lines = [f"{ENV_DIRECTIVE} GENIUS_VANDORT=1"] if models.vandort and not models.density_gradient else []
    rm_flag = " ResistiveMetal=true" if resistive_sil else ""
    lines += [f"GLOBAL TExternal=300 DopingScale=1e18 Z.Width=1.0{rm_flag}", "", f'IMPORT TIFFile="{Path(tif).name}"', ""]
    for contact in contacts:
        if contact.target == "region":
            if contact.kind == "gate" and models.poly_depletion:   # electrode on the doped poly
                lines.append(f"CONTACT  Type=OhmicContact ID={contact.name} Res=0 Cap=0 Ind=0")
            elif contact.kind == "gate":
                lines.append(f"CONTACT  Type=GateContact  ID={contact.name} "
                             f"WorkFunction={contact.work_function:g} Res=0 Cap=0 Ind=0")
            elif contact.kind == "schottky":
                lines.append(f"CONTACT  Type=SchottkyContact ID={contact.name} "
                             f"WorkFunction={contact.work_function:g} Res={models.contact_res:g} Cap=0 Ind=0{models.schottky_options}")
            else:   # a source / drain (or other ohmic) electrode: the lumped contact resistance
                lines.append(f"CONTACT  Type=OhmicContact ID={contact.name} Res={models.contact_res:g} Cap=0 Ind=0")
    boundary_mats = {}
    if regions:
        _, edge_numbers, edge_owners = build_edges(triangles)
        by_num = {num: edge for edge, num in edge_numbers.items()}
        for contact in contacts:
            if contact.target == "boundary" and contact.edges:
                mats = {regions[next(iter(edge_owners[by_num[e]]))].mat_id
                        for e in contact.edges if e in by_num and by_num[e] in edge_owners}
                boundary_mats[contact.name] = mats
    for contact in contacts:
        if contact.target == "boundary":
            mats = boundary_mats.get(contact.name, set())
            if resistive_sil and mats and mats <= (CONDUCTORS - ({4} if models.poly_depletion else set())):
                res = 0.0 if contact.kind == "gate" else models.contact_res
                lines.append(f"BOUNDARY Type=SolderPad ID={contact.name} Res={res:g} Cap=0 Ind=0")
            elif contact.kind == "gate" and models.poly_depletion and mats == {4}:
                lines.append(f"BOUNDARY Type=OhmicContact ID={contact.name} Res=0 Cap=0 Ind=0")
            elif contact.kind == "gate":
                lines.append(f"BOUNDARY Type=GateContact ID={contact.name} "
                             f"WorkFunction={contact.work_function:g} Res=0 Cap=0 Ind=0")
            elif contact.kind == "schottky":
                lines.append(f"BOUNDARY Type=SchottkyContact ID={contact.name} "
                             f"WorkFunction={contact.work_function:g} Res=0 Cap=0 Ind=0{models.schottky_options}")
            elif contact.kind == HEAT_SINK:
                lines.append(f"BOUNDARY Type=Neumann ID={contact.name}")
            elif contact.majority_only:
                lines.append(f"BOUNDARY Type=OhmicContact ID={contact.name} Majority.Only=true Res=0 Cap=0 Ind=0")
            else:
                lines.append(f"BOUNDARY Type={contact.genius_type} ID={contact.name} Res=0 Cap=0 Ind=0")
    for iface in dict.fromkeys(sil_schottky_ifaces):
        lines.append(f"BOUNDARY Type=MetalSchottkyInterface ID={iface}{models.schottky_options}")
    for sil_name, wf in sil_affinities.items():
        lines.append(f"PMI Region={sil_name} Type=Basic real<AFFINITY>={wf:g}")
    # unconditional, QF=0 included (Genius would otherwise apply +1e10) (2026-12-02, audit G5)
    lines += [f"BOUNDARY Type=InsulatorInterface ID={name} QF={models.qf:g}" for name in interfaces]
    for region in oxynitrides:
        lines.append(f"PMI Region={region} Type=Basic real<PERMITTI>={OXYNITRIDE_PERMITTIVITY:g}")
    for region in silicon:
        if models.mobility != "Genius default":
            charge = "" if models.nint is None else f" real<NINT>={models.nint:g}"
            lines.append(f"PMI Region={region} Type=Mobility Model={models.mobility}{charge}")
        cards, words = leakage_cards(region, interfaces, models)
        lines += cards
        lines.append(" ".join([f"MODEL Region={region} Fermi={'true' if models.fermi else 'false'}", *words]))
    # Heavily doped polysilicon gates (~1e19-4e19 cm^-3) are degenerate: always use Fermi-Dirac
    # statistics in PolySi so gate workfunction and poly depletion are accurate even when the Si
    # channel uses Boltzmann statistics.
    for region in poly:
        lines.append(f"MODEL Region={region} Fermi=true")
    method = "MaxIteration=80 Damping=Potential" if models.damping else "MaxIt=30"
    lines += ["", f"METHOD Type={'QDDM' if models.density_gradient else 'DDML1'} NS=Basic LS=MUMPS {method}", "SOLVE Type=EQUILIBRIUM", "",
              f"EXPORT VTKFile={Path(tif).stem}_equilibrium.vtu", "", "END"]
    Path(deck).write_text("\n".join(lines) + "\n")


def add_heat_sink(nodes, triangles, contacts):
    """The contacts with the bottom of the mesh as a heat sink, where no contact lies on it: an SOI or glass substrate."""
    _, numbers, owners = build_edges(triangles)
    bottom = max(node.y for node in nodes.values())
    edges = {}
    for edge, shared in owners.items():
        if len(shared) == 1 and all(abs(nodes[node].y - bottom) <= 1e-6 for node in edge):
            edges.setdefault(next(iter(shared)), []).append(numbers[edge])
    taken = {number for contact in contacts for number in contact.edges or ()}
    if any(taken & set(found) for found in edges.values()):
        return contacts
    # one boundary belongs to one region: the one with the longest part of the bottom
    by_number = {number: edge for edge, number in numbers.items()}
    def length(found):
        return sum(abs(nodes[by_number[k][0]].x - nodes[by_number[k][1]].x) for k in found)
    return [*contacts, ContactSpec(thermal.HEAT_SINK, HEAT_SINK, "boundary", edges=sorted(max(edges.values(), key=length)))]


def export_device(destination, source, nodes, triangles, regions, codes, rows, contacts, models=None):
    depletion = models is not None and models.poly_depletion
    resistive = models is not None and models.silicide_resistive and any(
        r.mat_id in SILICIDES for r in regions.values()
    )
    triangles, regions, contacts = contact_mesh(triangles, regions, contacts, active_conductors(models))
    region_materials = {}
    if resistive:
        # In Genius ResistiveMetal=true mode, material "Elec" cannot touch a Resistance metal region:
        # export conductors as Resistance materials (Al, TiSi2, CoSi, CoSi2, NiSi, NiSi2) and place
        # SolderPad terminals on the exposed outer boundary edges of each contacted metal/silicide
        # region.  A buried electrode that has no exposed outer boundary and touches no other metal or
        # silicide (e.g. a poly+TiSi2 gate encapsulated under ILD) stays an "Elec" CONTACT region.
        _, edge_numbers, edge_owners = build_edges(triangles)
        node_regions: dict[int, set[int]] = {}
        for tri in triangles:
            for nid in tri.nodes:
                node_regions.setdefault(nid, set()).add(tri.region)
        reg_adj: dict[int, set[int]] = {idx: set() for idx in regions}
        for owners in edge_owners.values():
            if len(owners) == 2:
                a, b = tuple(owners)
                reg_adj[a].add(b)
                reg_adj[b].add(a)
        metal_mats = CONDUCTORS - ({4} if depletion else set())
        converted = []
        for contact in contacts:
            if contact.target == "region":
                all_exposed = sorted(
                    edge_numbers[edge] for edge, owners in edge_owners.items()
                    if len(owners) == 1 and next(iter(owners)) == contact.region
                )
                # Prefer exposed edges whose endpoints do not touch another region (e.g. the top of
                # an Al pad above a silicide) so Genius SolderPadBC never overlaps ResistanceResistanceBC.
                clean_exposed = sorted(
                    edge_numbers[edge] for edge, owners in edge_owners.items()
                    if len(owners) == 1 and next(iter(owners)) == contact.region
                    and all(node_regions[nid] == {contact.region} for nid in edge)
                )
                exposed = clean_exposed or all_exposed
                if exposed:
                    converted.append(replace(contact, target="boundary", edges=exposed))
                elif not any(regions[nb].mat_id in metal_mats for nb in reg_adj.get(contact.region, ())):
                    region_materials[contact.region] = "Elec"
                    converted.append(contact)
                else:
                    raise ValueError(f"Contact {contact.name}: no exposed outer boundary on resistive metal region.")
            else:
                converted.append(contact)
        contacts = converted
    if models is not None and models.self_heating != "off":
        contacts = add_heat_sink(nodes, triangles, contacts)
    folder = Path(tempfile.mkdtemp(prefix=f"{source.stem}-device-", dir=destination))
    tif = folder / "device.tif"
    deck = folder / "device.inp"
    try:
        mat_map = dict(SUPREM_MATERIAL_TO_TIF)
        if resistive:
            mat_map.update(RESISTIVE_TIF_MATERIALS)
        if depletion:
            mat_map[4] = "PolySi"
        if depletion or resistive:
            write_tif(tif, nodes, triangles, regions, codes, rows, body_tol=1e-6, contacts=contacts,
                      material_map=mat_map,
                      doping_cap={4: models.poly_active_max} if (depletion and models.poly_active_max) else None,
                      region_materials=region_materials or None)
        else:
            write_tif(tif, nodes, triangles, regions, codes, rows, body_tol=1e-6, contacts=contacts)
        if models is None:
            write_deck(deck, tif, contacts)
        else:
            write_model_deck(deck, tif, triangles, contacts, models, regions=regions)
    except (OSError, ValueError, RuntimeError):
        shutil.rmtree(folder)
        raise
    return deck, tif
