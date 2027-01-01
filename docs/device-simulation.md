# Device Simulation (Genius)

Process simulation gives you geometry and active doping; device simulation turns them into electrical characteristics. After SUPREM-IV writes a device's final 2D structure (or after Wafer Fab builds a 2.5D or 3D mesh), Bird's Beak TCAD generates a dedicated device mesh, maps electrodes onto the structure, writes the physical models, runs the electrical tests in Genius, and extracts standard MOSFET, capacitor, diode, and bipolar parameters into JSON tables.

In a mask deck, each device's electrical setup lives in a single Genius input file, `genius/<device>.inp`, which you can edit directly or through forms in Wafer Fab's **Electrical** view (see [Device Genius Files](#device-genius-files)).

## The device mesh

Genius does not solve directly on the process mesh. After the last process step of a 1D or 2D wafer, Wafer Fab runs `regrid device` in a short handoff step and writes a separate device copy, `study-device-mesh.str`, while keeping the original process result as `study-device.str`. The device mesh leaves the physics and geometry intact and changes only the triangulation:

- Every boundary and interface vertex is preserved, so layer geometry and contact locations stay exactly as the process left them.
- Doping fields are transferred with total dose conserved.
- Thin gate dielectrics are layered cleanly across their thickness.
- Silicon under thin gate dielectrics receives a structured layer of right-angled cells: the first row sits 0.2 to 1 nm below the interface, as thin as the inversion layer of the channel's doping (see below; 0.25 nm for a device with `quantum=`), row spacings grow by a factor of 1.3, and the layer extends 25 nm deep (`surf.depth=0.025` µm, or up to twice the local oxide thickness, capped at 0.25 µm, for thicker oxides). This structured layer applies under polysilicon, metal, and fully silicided (FUSI) gates (aluminum, titanium, molybdenum, cobalt, nickel, and silicides `TiSi2`, `CoSi`, `CoSi2`, `NiSi`, and `NiSi2`) on oxide or oxynitride up to 0.1 µm thick (**Device mesh: thickest gate oxide (µm)** in **Settings…**, environment variable `SUPREM4_DEVICE_GATE_OXIDE_MAX_UM`), and continues 25 nm laterally past the gate edges where current spreads into the source and drain.
- Polysilicon gates receive matching structured rows on the gate side of the dielectric to resolve gate depletion when `poly_depletion=on`.

Process meshes are sized for dopant diffusion: their first silicon row under the gate is typically 2 to 6 nm thick, often with obtuse triangles in the channel. On raw process meshes, a 0.4 µm NMOS with fixed doping showed a 2.6× spread in linear transconductance across meshes. On the structured device mesh, that spread drops to 2 %, and halving the first row to 0.5 nm shifts transconductance by about 1 %. If `regrid device` cannot build a valid device mesh, SUPREM-IV reports why in the run log and Genius falls back to `study-device.str`.

You can also call `regrid device` directly in a SUPREM-IV deck when exporting standalone structures (see [Process Modeling](process-modeling.md) and [Meshing Strategy & Best Practices](meshing.md)). Its optional parameters are `surf.first` (first-row depth, µm, default `0.001`, at least `0.0001`), `surf.depth` (structured-layer depth, µm, default `0.025`), and `dpsi` (equilibrium-potential refinement step across junctions, V, default `0` = off).

## Electrodes

Bird's Beak TCAD places Genius electrodes from `CONTACT` cards in the device file so the same test setup works across gate lengths and process variations without hard-coded coordinates:

- **From GDS labels (2D and 3D).** `CONTACT Type=OhmicContact ID=source` places electrode `source` on the conductor (polysilicon, aluminum, titanium, silicide `TiSi2`, `CoSi`, `CoSi2`, `NiSi`, `NiSi2`, cobalt, nickel, or molybdenum) lying under the GDS text label `source` in the device's cut or 3D window. Touching conductors merge into one electrode. Use `Label=` when the GDS label differs from `ID`, or `Label=a+b` to tie conductors under multiple labels into a single electrode (for example Kelvin force and sense fingers in `decks/rit_siog_tft`). Use `Material=` (`poly`, `aluminum`, `titanium`, `tisi2`, `molybdenum`, `cobalt`, `cosi`, `cosi2`, `nickel`, `nisi`, or `nisi2`) only when multiple distinct conductors lie under the same label.
- **Schottky contacts.** `CONTACT Type=SchottkyContact ID=<name> WorkFunction=<eV>` creates a rectifying or tunneling metal/silicide–silicon contact whose n-type barrier is $\phi_{Bn} = \text{WorkFunction} - 4.17\,\text{eV}$ (Genius's silicon electron affinity). It works on region contacts (silicide or metal pads), exposed silicon boundaries (`Label=top` or `backside`), and resistive silicide interfaces (`MetalSchottkyInterface` when `silicide_resistive=on`). Tunneling and image-force lowering are enabled by default so the same card models both Schottky diodes and heavily doped source/drain silicide contacts without adding `contact_res=`. See [Schottky Contacts and Resistive Silicides](#schottky-contacts-and-resistive-silicides) for barrier heights, tunneling masses, and contact meshing.
- **Geometry-based placement (1D and backside).** `Label=backside` contacts the bottom of the silicon substrate. `Label=top` (or `Label=topside`) contacts the top conductor, silicon, or bare gate oxide (commonly used in 1D MOS capacitors, diodes, and BJTs; `Material=` may also be supplied). In 1D bipolar structures, `Label=internal` (`Type=OhmicContact` only) places a majority-carrier-only base contact on the buried base layer, auto-detected at the base peak unless you specify `Depth=` (µm below the silicon surface) or `Y=` (absolute Y coordinate in µm), with `Side=both|left|right` (default `both`).
- **Gates and poly depletion.** A `GateContact` requires `WorkFunction=` in eV (accepted range 2.0 to 7.0 eV). Typical values are 4.17 eV for n⁺ poly, 5.29 eV for p⁺ poly, 4.10 eV for aluminum, and 4.6 eV for sputtered molybdenum. With `physics poly_depletion=on`, polysilicon stays a doped semiconductor (Genius `PolySi`, always solved with Fermi-Dirac statistics and Slotboom/Klaassen bandgap narrowing) and the gate electrode becomes an ohmic contact on the conductor above it (or on the poly surface), so gate depletion follows the simulated poly doping (optionally capped by `poly_active_max`).
- **Series contact resistance.** `physics contact_res=` (Ω·µm) adds a lumped series resistance to each ohmic region contact (for example source and drain; boundary contacts such as `Label=backside` keep `Res=0`). In 3D devices with `width_um` set, Wafer Fab converts Ω·µm to Ω per contact using the simulated width. Use it to include measured extrinsic contact and access resistance, as in `decks/ucbcmos161`.
- **Placing contacts in Wafer Fab.** Click **Layout…** to add or move GDS text labels on your masks, or open **Electrical → + Contact…** to insert `CONTACT` cards (including `Label=top`, `Label=backside`, `Label=internal`, and `Label=a+b`) directly into `genius/<device>.inp`.

## Physical Models

The `physics` card generates the Genius `BOUNDARY`, `PMI`, and `MODEL` cards for every semiconductor region and semiconductor/insulator interface of the exported mesh:

| Option | Default | Meaning and valid values |
|---|---|---|
| `mobility=` | `default` | Silicon mobility model: `IALM` (calibrated inversion/accumulation layer model: Klaassen bulk, Darwish/Lucent surface phonon and roughness, Mujtaba interface Coulomb scattering, and Canali high-field saturation), `Lucent`, `Philips`, `Lombardi`, `HP`, `Constant`, or `default` (Genius's built-in default). |
| `qf=` | `0` | Fixed interface charge on every semiconductor/insulator interface (Si and PolySi with oxide, nitride, or oxynitride), in cm⁻² (range $-10^{14}$ to $10^{14}$). Always written explicitly, even when 0, because Genius's own default is $+10^{10}$ cm⁻². |
| `dit=` | `0` | Uniform interface trap density across the 1.12 eV silicon bandgap, in cm⁻² eV⁻¹ (range $0$ to $10^{14}$), discretized as 12 Genius interface trap levels on every Si/insulator interface (acceptor-like above midgap, donor-like below midgap, neutral at midgap). |
| `nint=` | unset (`2e11`) | Interface charge density that scatters channel carriers in `IALM`, in cm⁻² (Genius `NINT`, range $0$ to $10^{14}$; requires `mobility=IALM`). Lowers channel mobility without shifting $V_T$. Belongs to the process, so use one value for both NMOS and PMOS. Omitted: Genius's default (`2e11`); `0`: disable interface Coulomb scattering. |
| `fermi=` | `off` | `on` enables Fermi-Dirac statistics in silicon; `off` uses Boltzmann statistics. (`PolySi` gates always use `Fermi=true`.) |
| `damping=` | `on` | Newton potential damping in the generated `METHOD` card: `on` writes `MaxIteration=80 Damping=Potential`; `off` writes `MaxIt=30`. |
| `poly_depletion=` | `off` | `on` keeps polysilicon gates as doped `PolySi` semiconductor regions instead of ideal metal electrodes. |
| `poly_active_max=` | `0` | Cap on electrically active polysilicon doping when `poly_depletion=on`, in cm⁻³ (range $0$ to $10^{22}$; `0` = uncapped SUPREM-IV active doping). |
| `vandort=` | `off` | `on` enables van Dort (1994) quantum-confinement bandgap widening in the inversion layer (via `GENIUS_VANDORT=1`), splitting $\Delta E_g$ symmetrically across $E_c$ ($+\Delta E_g/2$) and $E_v$ ($-\Delta E_g/2$). Automatically bypassed when `quantum=` is active. |
| `quantum=` | `off` | Density-gradient quantum correction in silicon (switches `METHOD` to `QDDM` and replaces `vandort`): `on` for electrons (`DG.Elec=true`, NMOS), `holes` for holes (`DG.Hole=true`, PMOS), `both` for both carriers (a capacitor swept through accumulation). For thin fins and films, and in 2D for thin oxides and high channel doping, where `vandort=on` overestimates the threshold shift ([validation](validation.md#13-density-gradient)). Takes 3 to 12 times as long as a classical run, and a 2D device gets a finer first silicon row (0.25 nm). Mobility and workfunction calibrated with `vandort=on` do not carry over. |
| `bbt=` | `off` | Band-to-band tunneling (for gate-induced drain leakage): `local` uses the electric field alone, `hurkx` multiplies by Hurkx's carrier occupation factor (which ensures zero net tunneling at equilibrium and can lower leakage by 100×), and `nonlocal` follows the path between the bands (2D only). See [Leakage models](#leakage-models). For `local` and `hurkx`, Genius evaluates $G = (A_{\text{BTBT}}/\sqrt{E_g})\, F^2 (F/(1\,\text{V/cm}))^{P_{\text{BTBT}}-2} \exp(-B_{\text{BTBT}} E_g^{3/2}/F)$ with defaults $P_{\text{BTBT}}=2.0$; override `A.BTBT`, `B.BTBT`, and `P.BTBT` via a `PMI … Type=Band` card (see `decks/rit_finfet10nm/genius/finfet.inp`). |
| `bbt_constants=` | `genius` | Constants of `bbt=local` and `bbt=hurkx`: `genius` keeps Genius's direct-gap values; `indirect` uses the published silicon values ($4\times10^{14}\,F^{2.5}\exp(-1.9\times10^7/F)$, Hurkx 1992), which are closer to measured diodes ([validation](validation.md#11-tunneling-in-junctions)). |
| `srh=` | `on` | Shockley–Read–Hall recombination and generation at midgap traps. `off` removes it (and with it the ordinary junction leakage). |
| `srh_tau=` | `1e-7` | SRH lifetime of both carriers at low doping, in s (range $10^{-15}$ to $1$); it falls as $\tau/(1 + N/5\times10^{16}\,\text{cm}^{-3})$. |
| `auger=` | `on` | Auger recombination. |
| `tat=` | `off` | Trap-assisted tunneling: `hurkx` (or `on`) shortens the SRH lifetimes with the electric field (Hurkx 1992); `nonlocal` lets the traps exchange carriers with the bands along tunneling paths (2D only, slower). See [Leakage models](#leakage-models). Needs `srh=on`. |
| `impact=` | `off` | Valdinoci impact ionization in every test of the file. `impact=local` on a `bvdss` or `diode` test turns it on for that test alone. |
| `surface_recomb=` | `0` | Surface recombination velocity of silicon under insulators, in cm/s, both carriers (range $0$ to $10^8$; `0` = off). |
| `gate_tunneling=` | `off` | Current through the gate insulator: `direct` = tunneling at every oxide voltage; `fn` = the Fowler–Nordheim formula alone (thick oxide, high field). See [Leakage models](#leakage-models). |
| `hot_carrier=` | `off` | Gate current of channel carriers heated by the drain field (Fiegna's lucky-electron integral). |
| `contact_res=` | `0` | Lumped series resistance on each ohmic region contact, in Ω·µm (range $0$ to $10^6$). |
| `silicide_resistive=` | `off` | `on` exports `TiSi2`, `CoSi`, `CoSi2`, `NiSi`, and `NiSi2` as Genius `Resistance` regions with temperature-dependent bulk resistivity and sets `GLOBAL ResistiveMetal=true` instead of collapsing silicides into ideal `Elec` electrodes. See [Schottky Contacts and Resistive Silicides](#schottky-contacts-and-resistive-silicides). |
| `schottky_tunneling=` | `on` | Unified WKB tunneling and image-force lowering on `SchottkyContact` and `MetalSchottkyInterface` cards. `off` leaves thermionic emission with image-force lowering only. |
| `temp=` | `300` | Ambient temperature of every test, in K (range 77 to 800). A test's own `temps=` replaces it. |
| `self_heating=` | `off` | `lattice`: the device heats itself (Genius `DDML2`). `energy`: also electron and hole temperatures (`EBML3`), slow. See [Temperature and self-heating](#temperature-and-self-heating). |
| `rth=` | `0` | Thermal resistance from the simulated backside to the ambient, in K·µm/W: the value for 1 µm of device width. Needs `self_heating=`. `0` holds the backside at `temp`. |
| `schottky_mn=`, `schottky_mp=` | `0.19`, `0.16` | Electron and hole tunneling masses through Schottky barriers, in units of $m_0$ (range `0.01` to `5`). |

### Traps

`dit=` gives uniform interface traps. For others, add `trap` cards below the `physics` card (**+ Traps…** in the Electrical view), as many as you need:

```text
trap type=interface charge=acceptor density=5e11 energy=0.2 sigma=1e-16
trap type=bulk charge=donor density=1e16 energy=-0.3
trap type=interface shape=tail charge=acceptor density=1e13 width=0.05
```

| Key | Default | Meaning |
|---|---|---|
| `type=` | `interface` | `interface`: every silicon/insulator interface. `bulk`: everywhere in the silicon. |
| `charge=` | `acceptor` | `acceptor`: negative when occupied. `donor`: positive when empty. |
| `density=` | required | In cm⁻² at interfaces, cm⁻³ in the bulk. With `shape=tail`: at the band edge, per eV. |
| `energy=` | `0` | Level in eV from midgap, positive towards the conduction band ($-0.56$ to $0.56$). |
| `sigma=` | `1e-15` | Capture cross section in cm²; `sigman=` and `sigmap=` set electrons and holes apart (not both 0). It decides how fast the traps follow, and belongs to a thermal velocity of 1e7 cm/s at 300 K. |
| `shape=`, `width=` | `level`, `0.05` | `tail`: density falling as $\exp(-\Delta E/\text{width})$ from the conduction band (acceptors) or valence band (donors). One of each with `dit=` makes a U. |

The traps work in DC, AC and transient tests. They do not feed `tat=`, which has midgap traps of its own, and they do not scatter carriers: `nint=` is fitted with them present.

### Leakage models

Every leakage mechanism has its own switch on the `physics` card, and in Wafer Fab under **Physics… → Leakage and generation**: `srh`, `auger`, `tat`, `bbt`, `impact`, `surface_recomb`, `dit`, `gate_tunneling`, `hot_carrier`, and `schottky_tunneling`. A file that names none of them gives the same terminal currents as before.

**Trap-assisted tunneling (`tat=hurkx`, the same as `tat=on`)** divides both SRH lifetimes by $1 + \Gamma(F)$, where $\Gamma$ is Hurkx's integral for a trap in the middle of the gap and a tunneling mass of $0.25\,m_0$:

$$\Gamma = \int_0^{\Delta E/kT} \exp\left(u - K u^{3/2}\right) du, \qquad K = \frac{4}{3}\,\frac{\sqrt{2m(kT)^3}}{q\hbar F}$$

Change the mass with `PMI Region=<silicon> Type=Band Model=Default real<M.TAT>=0.25`. Fit `srh_tau` to a measured junction first: TAT multiplies the SRH rate, so its current is only as good as the lifetime.

Limits:

- **Solvers:** drift-diffusion, density gradient (`quantum=on`), and self-heating.
- **Mesh:** in junctions doped above about $10^{18}\,\text{cm}^{-3}$ the current needs 0.5–1 nm rows through the depletion region (up to 60 % too high at 2 nm, forward bias at $3.5\times10^{18}\,\text{cm}^{-3}$).
- **Temperature and current:** the generation stops where $pn$ reaches $n_{ie}^2$, so the current density saturates at the order of $q v_{sat} n_{ie}$ (0.06–0.09 A/cm² in a $3.5\times10^{18}\,\text{cm}^{-3}$ junction at 300 K). Below about 250 K, strongly tunneling junctions come out far too low. `tat=nonlocal` does not have this limit.
- **Run time:** an off-state and on-state sweep of a small 2D transistor takes 34 s with TAT, 22 s with `bbt`, 31 s with `impact`, and 21 s without any of them. In v0.6.0 and earlier these models used a slower assembly (93–130 s).

**Tunneling along a path (`bbt=nonlocal`, `tat=nonlocal`)** replaces the field at one point by the real shape of the bands. Each carrier starts where it is, follows the field through the mesh, and arrives where its energy meets the other band or the trap. Use it for:

- **Gate-induced drain leakage** at the gate corner, where the field changes within a few nanometers.
- **Strong leakage**, where the local models stop at about 0.1 A/cm².
- **Temperatures below 250 K.**
- **Tunnel transistors:** a silicon double-gate example turns on with 46 mV per decade.

Against published diodes the two together are within a factor of 2 from 295 to 392 K without fitted tunneling constants; at 96 K they are 5 to 20 times too low ([validation](validation.md#11-tunneling-in-junctions)).

- **Run time:** a transfer test of the RIT 100 nm NMOS takes 1.4 times as long with both as with `hurkx`, a voltage pulse 6 times. On a small transistor with a fine mesh at high field it is up to 15 times. Two CPU cores halve the added time.
- **Mesh:** use cells of about 1 nm in the depletion region, and below 1 nm in depth under the gate corner. Coarser meshes leak too much (6 times with 1.4 nm rows and 15 nm columns).
- **Not available** in 3D or with `self_heating=`; use `hurkx` there.
- **Constants:** `A.NLBT`, `B.NLBT`, `R.NLBT` (ratio of the hole to the electron mass), and `M.TAT` on a `PMI Type=Band` card.

**Gate current (`gate_tunneling=`, `hot_carrier=on`)** is solved together with the device, for ideal, polysilicon, line, and resistive silicide gates in 2D and 3D. The currents of all contacts add up to zero, and `test ac` includes the gate conductance.

- **`direct`** covers thin and thick oxide. On published $\text{SiO}_2$ data it is within about a factor of 2 for NMOS inversion at 1.46–2.0 nm and for holes at 1.85–2.16 nm, both from 1 V up. Below 1 V the hole current is up to 25 times too high ([validation](validation.md#12-gate-tunneling)).
- **`fn`** is the Fowler–Nordheim formula alone. Prefer it for oxides above about 5 nm at high field.
- **Smallest current:** a polysilicon gate carries about $10^{-15}$–$6\times10^{-15}$ A/µm of rounding, a resistive silicide gate about $10^{-13}$. Smaller values mean nothing.
- **Range:** the gate must lie within 30 nm of the silicon through a single insulator. An oxide/$\text{HfO}_2$ stack gives no gate current, and Genius warns.
- **Not checked against measurements:** `hot_carrier=on`, and tunneling through $\text{HfO}_2$ and nitride.

### Temperature and self-heating

`physics temp=350` sets the ambient temperature of all tests. To see how a transistor or diode changes with temperature, put `temps=250,300,350,400` (2 to 8 values) on `test transfer` or `test diode` instead: the test runs once per temperature, and an extra result gives the threshold or forward voltage and the leakage against $T$, with the leakage's activation energy.

`physics self_heating=lattice rth=2e4` solves the heat equation together with the device. All heat leaves through the wafer backside, so the backside warms by

$$\Delta T = P \cdot \frac{r_{th}}{W}$$

and the hot spot in the device by a little more. The results then include `Tmax_K` and `DeltaT_K`.

- **`rth` decides the answer.** It stands for the wafer, the package, and the heat spreading below the simulated part, none of which Wafer Fab knows. Take it from a measurement or a thermal model of your device. With `rth=2e4`, the 0.4 µm NMOS of UCB CMOS 161 warms by 32.5 K at its highest bias.
- **The other boundaries are adiabatic:** no heat leaves sideways or through the wiring.
- **It needs a contact at the wafer backside** (`Label=backside`), and does not work with `quantum=` or a contact inside the silicon (`Label=internal`).
- **`self_heating=energy` is slow:** 4 to 6.5 minutes for a small transistor's drain sweep in 0.1 V steps. It can stall near avalanche breakdown, and some PMOS sweeps do not finish. Use it only if you need carrier temperatures.
- **Left out:** Peltier and Thomson heat, and the heat of carriers crossing Schottky and resistive silicide contacts.

No simulated temperature has been compared with a measurement. The [validation page](validation.md#14-self-heating-and-tests-in-time) lists what was checked.

### Schottky Contacts and Resistive Silicides

#### Barrier heights and work functions

In Genius, silicon's electron affinity is $\chi_{\text{Si}} = 4.17\,\text{eV}$, so a `SchottkyContact` (or resistive silicide PMI `AFFINITY`) with work function $\Phi_M$ produces an ideal electron barrier $\phi_{Bn} = \Phi_M - 4.17\,\text{eV}$ on n-type silicon and a hole barrier $\phi_{Bp} = E_g - \phi_{Bn}$ on p-type silicon:

| Silicide | Genius default `AFFINITY` (eV) | $\phi_{Bn}$ on n-Si (eV) | 300 K resistivity (µΩ·cm) | TCR at 300 K (%/K) | Notes |
|---|---:|---:|---:|---:|---|
| `TiSi2` | `4.77` | 0.60 | 16 | 0.38 | C54 phase (after second anneal); Aboelfotoh & Tu 1986, Bell Labs 1987, arXiv:2012.13679. |
| `CoSi` | `4.85` | 0.68 | 142 | 0.00 | Handbook barrier (not checked against diode $I$–$V$); Aprilesi resistivity. |
| `CoSi2` | `4.82` | 0.65 | 15 | 0.37 | Matches Spraggs (1993) diode $I$–$V$ and $C$–$V$; Hensel 1984. |
| `NiSi` | `4.82` | 0.65 | 15 | 0.22 | Matches Stavitski (2008) on p⁺ Si; Hensel 1984. |
| `NiSi2` | `4.83` | 0.66 | 45 | 0.13 | Default is Si(111); set `WorkFunction=4.71` ($\phi_{Bn} = 0.54\,\text{eV}$) on Si(100) (Hauenstein 1986). |

#### Unified thermionic, image-force, and WKB tunneling transport

For every `SchottkyContact` and `MetalSchottkyInterface`, Genius evaluates a single signed barrier shift $D$ (positive when lowering the electron barrier on depleted n-Si, negative when lowering the hole barrier on depleted p-Si) that enters both the surface potential $\psi = V_e - \Phi_M + D$ and both carrier emission terms. Consequently:

- **Exact zero-bias equilibrium:** Zero current flows at $0\,\text{V}$ on both n-type and p-type silicon, with full consistency across Fermi-Dirac statistics and bandgap narrowing.
- **Exact image-rounded WKB tunneling (`schottky_tunneling=on`):** Integrates transmission over all energies through the image-rounded parabolic depletion barrier $V(x) = \phi - Ex + ax^2 - c_{\text{im}}/x$ (Padovani & Stratton 1966), smoothly covering thermionic emission (TE), thermionic-field emission (TFE), and field emission (FE) in one model. Default tunneling masses are silicon's transverse electron mass (`schottky_mn=0.19`) and light-hole mass (`schottky_mp=0.16`). Setting `physics schottky_tunneling=off` disables tunneling while keeping image-force lowering.
- **One card for diodes and S/D contacts:** On lightly doped silicon ($10^{15}\text{–}10^{17}\,\text{cm}^{-3}$), `SchottkyContact` behaves as a rectifying Schottky diode; on heavily doped source/drain silicon ($10^{19}\text{–}3\times 10^{20}\,\text{cm}^{-3}$), WKB tunneling yields realistic specific contact resistivities directly from the barrier height and local surface doping. Do **not** add `contact_res=` to a contact already modeled as a tunneling `SchottkyContact`, or you will double-count contact resistance.
- **Small-signal AC ($C$–$V$):** `METHOD Type=DDMAC` / `SOLVE Type=ACSWEEP` includes the boundary control-volume carrier-storage term on both `SchottkyContact` and `MetalSchottkyInterface`, preserving positive depletion capacitance and AC KCL ($<10^{-7}$) up to $10^{19}\,\text{cm}^{-3}$.

#### Resistive silicides (`silicide_resistive=on`)

By default (`silicide_resistive=off`), silicide regions are merged with adjacent conductors into ideal equipotential `Elec` electrodes. Setting `physics silicide_resistive=on` enables `GLOBAL ResistiveMetal=true` and exports `TiSi2`, `CoSi`, `CoSi2`, `NiSi`, and `NiSi2` as Genius `Resistance` regions with their 300 K bulk resistivities and linear temperature coefficients (using local lattice temperature $T_l$ with analytical derivatives in electro-thermal solvers):

- **Al-capped or directly exposed silicides:** If an aluminum contact pad sits above the silicide, Wafer Fab places a `SolderPad` on the pad's exposed top surface and leaves the silicide beneath it as a separate `Resistance` region. If a deck stops right after silicidation without aluminum (as in `decks/ucbcmos161`, `decks/ucbcmos180`, and `decks/ucbcmos180_sti`), Wafer Fab automatically falls back to contacting the exposed top surface of each silicide region directly with a `SolderPad`.
- **Ohmic vs. Schottky interfaces:** An `OhmicContact` on a resistive silicide (or its overlying metal pad) creates an ohmic metal–semiconductor interface (`IF_Metal_OhmicBC`, including bandgap narrowing in Fermi mode). A `SchottkyContact` creates a `MetalSchottkyInterface` on the silicide/semiconductor interface and sets the silicide's `PMI ... real<AFFINITY>=` to `WorkFunction=`.
- **Poly gates and buried gates:** When `poly_depletion=off`, silicide on a polysilicon gate merges into the gate electrode (since a gate carries no DC conduction current). When `poly_depletion=on`, `PolySi` stays a semiconductor contacted through the resistive silicide above it. If a gate is completely encapsulated under ILD oxide with no exposed outer boundary and touches no other metal/silicide region (as in 2D cuts of `decks/rit_advcmos100`), Wafer Fab keeps it as a buried `"Elec"` `GateContact` region, which Genius supports alongside resistive source/drain silicides.

#### Example device decks

**Schottky diode** (1D or 2D, using `test diode` for forward/reverse $I$–$V$ and optional `test custom` for `ACSWEEP` $C$–$V$):

```text
physics mobility=IALM fermi=on silicide_resistive=on
CONTACT Type=SchottkyContact ID=anode   Label=top WorkFunction=4.77
CONTACT Type=OhmicContact    ID=cathode Label=backside
test diode v.forward=0.6 v.reverse=-2.0 v.step=0.05 reverse.step=0.2
```

**MOSFET with resistive TiSi₂ contacts** (add `silicide_resistive=on` to an existing CMOS device file such as `decks/ucbcmos161/genius/nmos_l04.inp` or `decks/rit_advcmos100/genius/nmos.inp`):

```text
physics mobility=IALM qf=1e10 vandort=on poly_depletion=on fermi=on silicide_resistive=on
CONTACT Type=OhmicContact ID=source
CONTACT Type=OhmicContact ID=drain
CONTACT Type=GateContact  ID=gate WorkFunction=4.17
CONTACT Type=OhmicContact ID=body Label=backside
test transfer vds=0.05 vds.high=3.3 vgs.stop=3.3 criterion=2.5e-7 body=body vbs=0,-1,-2,-3
```

!!! tip "Mesh spacing under heavily doped Schottky contacts"
    Keep vertical rows at **1–2 nm** below heavily doped Schottky contacts ($N \ge 10^{19}\,\text{cm}^{-3}$) and keep lateral columns under a growing silicide at **$\le 20\,\text{nm}$** (wide columns cause SUPREM-IV to coarsen the first silicon row beneath the silicide). Up to 40 nm rows, Genius's depletion-depth-bounded surface field keeps contact resistivity within ~4× of the 1 nm value. If rows below 0.5 nm at $\ge 10^{20}\,\text{cm}^{-3}$ hit `DIVERGED_MAX_IT` with residuals near $10^{-13}$, add `toler.relax=1e6` to a `METHOD` card. See [Meshing Strategy](meshing.md#contact-meshing-for-silicides-and-schottky-barriers) and [Model Validation](validation.md#10-silicides-and-schottky-contacts).

### Calibrating IALM mobility

`IALM` (`Genius-TCAD-Open/src/material/Si/Si_mob_IALM.cc`) combines four published models via Matthiessen's rule: Klaassen/Philips unified bulk mobility, Darwish/Lucent surface acoustic-phonon and surface-roughness scattering (`DN.LUC = 3.58e18`, `DP.LUC = 4.1e15` cm²/(V·s)), Mujtaba interface-charge Coulomb scattering (`D1N.COUL = 2.0e14`, `D1P.COUL = 1.07e14` V⁻¹s⁻¹), and Canali high-field velocity saturation (`VSATN0 = 2.48e7` cm/s giving $v_{\text{sat},n} = 1.07 \times 10^7$ cm/s at 300 K with `BETAN = 1.109`; `VSATP0 = 1.94e7` cm/s giving $v_{\text{sat},p} = 8.37 \times 10^6$ cm/s at 300 K with `BETAP = 1.213`).

Rather than refitting silicon's intrinsic roughness constants per process, `IALM` isolates process-to-process oxide quality in a single parameter: `NINT` (`nint=` on the `physics` card). Calibrated values across shipped processes span `2e10` cm⁻² (clean thermal gate oxides such as UCB CMOS150 and `decks/rit_pmos150`), `3e11` cm⁻² (`decks/ucbcmos161`), and `6e11` cm⁻² (`decks/rit_subcmos2014`). The built-in default, `2e11` cm⁻², is a sensible starting point when no mobility measurements are available.

The damage of `test bti` and `test hci` also scatters the carriers near it: `IALM` adds `AGED.N` or `AGED.P` (both `0.04`) times the local density of new interface traps to `NINT`. Fixed charge counts as the traps that hold as much charge (2.3 traps per charge). The value for electrons is fitted to one published transistor; no measured value for holes was found, so the mobility part of a PMOS result is an estimate. In the other mobility models, damage only adds charge.

For carriers in an accumulation layer (majority carriers in silicon of their own doping type, such as holes in a p-type thin-film body), `Si_mob_IALM.cc` defaults to weighting the scattering of `NINT` by `ACC.COUL = 0.25` (not that of ageing damage) and turning off surface roughness (`ACC.SR = 0.0`). Those defaults originated on the silicon-on-glass PFET when its device mesh was still too coarse for the channel. On the structured 1 nm device mesh, `decks/rit_siog_tft/genius/pfet.inp` overrides both weights back to `1`; do the same for other accumulation-mode transistors:

```
PMI Region=region_0 Type=Mobility Model=IALM real<ACC.COUL>=1 real<ACC.SR>=1
```

!!! warning "Set series resistance and electrical width before fitting `nint=`"
    Extrinsic contact resistance and narrow-width loss reduce linear drain current in the same way as reduced channel mobility. If you leave `contact_res=0` or ignore electrical width loss while fitting a short, narrow transistor, `nint=` will come out artificially high. Set `contact_res=` and width first, fit on long channels (or multiple gate lengths jointly), and share one `nint=` value across the NMOS and PMOS of the same process.

`IALM` requires the thin silicon rows built by `regrid device` (see [The device mesh](#the-device-mesh)); a coarser mesh under-resolves the inversion layer and shifts the extracted current. To override individual `IALM` parameters for a single device, place a `PMI` card before the first `test` card, such as:

```
PMI Region=region_0 Type=Mobility Model=IALM real<DN.LUC>=2e18
```

Check the generated `device.inp` inside a test's run folder to confirm the exported silicon region name (typically `region_0` in 2D exports, `silicon` in 3D exports).

### Comparing with Silvaco Atlas (`cvt`)

When benchmarking against a Silvaco Atlas simulation that uses `models cvt`, select `mobility=Lombardi` on the `physics` card and add these two cards before the first `test` card (`region_0` is the exported silicon region; see `decks/rit_advcmos100/genius/pmos.inp`):

```
MODEL Region=region_0 Fermi=false ESurface=false
PMI Region=region_0 Type=Mobility Model=Lombardi real<MUP2.LSM>=425.6 real<EXP1.LSM>=0.71
```

`ESurface=false` evaluates transverse-field mobility using the local electric field at each mesh point, matching Atlas. Genius's default (`ESurface=true`) uses an averaged field at the gate dielectric, which predicts a lower mobility (a 10 to 14 % difference in drive current on the 100 nm transistors of `rit_advcmos100`). The `PMI` line matches Atlas's hole CVT formula, which subtracts `MU0P.CVT` from `MUMAXP.CVT` (about 1 % of PMOS current). Atlas also projects the parallel driving field along the current vector rather than along mesh edges; Genius exposes that option as `Mob.Force=EJ` on the `MODEL` card (lowering current by another 2 to 4 %), though PMOS sweeps can fail to converge at low gate biases with it enabled.

### Raw Genius cards and width scaling

Any Genius cards placed before the first `test` card (`MODEL`, `PMI`, and so on) are injected into every test run before equilibrium. A `METHOD` or `GLOBAL` card placed there replaces the generated one. Bipolar devices set carrier lifetimes and recombination parameters with standard Genius `PMI` cards.

In 2D simulations, Genius solves a 1 µm wide slice (`Z.Width=1.0`), so all simulated terminal currents and conductances are per µm of width. Reports and the viewer scale 2D currents to a drawn device width (`width=` in `@curve` directives, or **Width (µm)** in the viewer's curve pane).

### Stress

When a 3D process deck includes a `stress` card ([3D Devices](process-3d.md#stress)), Wafer Fab transfers the stress tensor to Genius with the 3D mesh automatically; no switch is required on the `physics` card. In silicon, stress affects both band edges and carrier mobility:

- **Band-edge shifts:** Deformation potentials shift the three conduction-band valley pairs and the two valence bands (Bir-Pikus model in `Si_band_default.cc`), typically lowering the threshold voltage slightly under strain.
- **Low-field mobility:** First-order piezoresistance scales the low-field mobility of both `Lombardi` and `IALM` along the current direction as $\mu = \mu_0 (1 + t)$ with $t = -\boldsymbol{\pi} : \boldsymbol{\sigma}$ (floored at $t \ge -0.9$). Default coefficients are Smith's 1954 values for lightly doped silicon at 300 K (`PI11N = -102.2`, `PI12N = 53.4`, `PI44N = -13.6`, `PI11P = 6.6`, `PI12P = -1.1`, `PI44P = 138.1`, all $\times 10^{-11}\;\text{Pa}^{-1}$).

High-field saturation velocity stays unchanged by default (`PI.SATN = 0`, `PI.SATP = 0`). To couple a fraction of $t$ into $v_{\text{sat}} = v_{\text{sat},0}(1 + \text{PI.SAT}\cdot t)$, add a `PMI` override before the first `test` card:

```
PMI Region=silicon Type=Mobility Model=Lombardi real<PI.SATP>=0.27
```

First-order piezoresistance is accurate up to a few hundred MPa. Beyond roughly 1 GPa, nonlinear band-structure effects dominate and the linear law can over- or underestimate mobility depending on crystal direction and carrier type, so treat currents above 1 GPa as qualitative trends.

## Electrical Tests

Each `test` card launches one self-contained Genius run and writes a `<prefix>.measurement.json` summary when it finishes:

| Test card | Sweep | Main options (required in **bold**) |
|---|---|---|
| `test transfer` | $I_D$–$V_{GS}$ at linear `vds`, optional high `vds.high` (DIBL, $I_{\text{on}}$, $I_{\text{off}}$), and optional body biases (`vbs`) for $\gamma$ | **`vds`**, **`vgs.stop`**, `vgs.start` (`0`), `vgs.step` (`0.05`), `vds.high`, `body`, `vbs`, `criterion`, `phi_b`, `ramp` (`0.1`), `temps` (run at each of these temperatures, in K) |
| `test output` | $I_D$–$V_{DS}$ family over a comma-separated list of gate biases | **`vgs`**, **`vds.stop`**, `vds.step` (`0.1`), `ramp` (`0.1`) |
| `test bvdss` | Off-state drain curve tracer (`SOLVE Type=TRACE`) through the breakdown knee, optionally enabling Valdinoci impact ionization (`GradQf`) | **`vds.stop`**, `vds.step` (`0.1`), `criterion` (`2.5e-4`), `impact` (`existing`, `local`), `region` (`Silicon`) |
| `test cv` | Quasi-static gate $C$–$V$ and surface carrier densities vs. $V_G$ (swept through 0 V, `vg.start < 0 < vg.stop`); with `freq=` also the $C$–$V$ at that frequency | **`vg.start`**, **`vg.stop`**, `vg.step` (`0.1`), `freq` (Hz, e.g. `1e6`; default quasi-static only), `x_center`, `half_width` (`0.2` µm) |
| `test ac` | Small-signal two-port at one bias (gate = port 1, drain = port 2, the other contacts AC ground): Y- and S-parameters vs. frequency, capacitances, $f_T$, $f_{\max}$ | **`vgs`**, **`vds`**, `f.start` (`1e6`), `f.stop` (`1e12`), `f.decade` (`5` points per decade), `z0` (`50` Ω), `width` (`100`: how many simulated devices in parallel for the S-parameters, i.e. µm of width in 2D), `ramp` (`0.1`) |
| `test diode` | Forward and/or reverse P–N diode $I$–$V$ (set either voltage to `0` to skip that leg; optional reverse impact ionization with curve tracer) | `v.forward` (`1.2`), `v.reverse` (`-5`), `v.step` (`0.05`), `reverse.step` (`0.2`), `criterion` (`1e-5`), `rev.criterion` (`2.5e-4`), `impact` (`existing`, `local`), `region` (`Silicon`), `temps` |
| `test gummel` | Bipolar $I_C$ and $I_B$ vs. $V_{BE}$ at fixed $V_{CE}$ | **`vce`**, **`vbe.stop`**, `vbe.start` (`0`), `vbe.step` (`0.02`), `ramp` (`0.1`) |
| `test icvce` | Bipolar $I_C$–$V_{CE}$ family at fixed base currents (current-driven base `IScan`) | **`ib`**, **`vce.stop`**, `vce.step` (`0.1`) |
| `test transient` | Voltage pulse on one contact (`contact`) and the current of another (`sense`), which is held at `bias` | **`v.high`**, `v.low` (`0`), `bias`, `t.rise` and `t.fall` (`2e-11` s), `t.hold` (`2e-10`), `t.delay`, `t.stop`, `dt.max`, `ramp` (`0.1`) |
| `test inverter` | Transistor with a load resistor to the supply: $V_{out}$–$V_{in}$, then a pulse on the gate | **`vdd`**, **`load`** (Ω), `cap` (F at the output), `vin.step` (`0.05`), `t.edge` (`2e-11` s), `t.hold`, `dt.max` |
| `test see` | Particle strike (single event) with the contact held at a bias | **`bias`**, **`let`** (MeV·cm²/mg), `vgs`, `x`, `y`, `z`, `angle` (from the vertical), `radius` (`0.05` µm), `t.char` (`2e-12` s), `t.peak`, `t.stop` (`1e-9`), `dt.max`, `ramp` (`0.1`) |
| `test optical` | Light from above: steady photocurrent, then a light pulse. 2D only | **`bias`**, `wavelength` (`0.633` µm, 0.2–1.2), `intensity` (`1` W/cm²), `t.on` (`1e-9` s), `t.edge`, `t.stop`, `dt.max`, `ramp` (`0.1`) |
| `test hysteresis` | Gate up and down at each rate; window between the two thresholds. 2D only | **`vds`**, **`vgs.stop`**, **`rates`** (V/s, comma-separated), `vgs.start` (`0`), `vgs.step` (`0.02`), `criterion` (`1e-7`), `temps` |
| `test bti` | Transfer curve before and after gate stress, up to 10 years. 2D only | **`vds`**, **`vgs.stop`**, **`vgs.stress`** (negative; positive only with your own `nf` or `nit`), `times` (`1,100,1e4,1e6` s), `limit` (`0.05` V), `criterion`, `temps`; the law: `nf` (`1.35e11`), `nf.time` (`0.14`), `nf.ea` (`0.15` eV), `nit` (`2.2e12`), `nit.time` (`0.25`), `nit.ea` (`0.20` eV), `field.power` (`1.5`; apart: `nf.field`, `nit.field`), `nit.tox` (`1`) |
| `test hci` | Hot-carrier stress at the drain: damage, and life at the supply over life at the stress. 2D only | **`vds`**, **`vds.high`** (supply), **`vgs.stop`**, **`vds.stress`**, **`vgs.stress`**, `vgs.supply` (default `vgs.stress`, not above `vds.high`), `measured` (%), `measured.time` (s), `limit` (`10` %), `times`; the law: `rate` (`1.78e14`), `power` (`0.22`), `lambda` (`4.9e-7` cm, PMOS `3.0e-7`), `reach` (`9e-7` cm), `relax` (`6.5e-6` cm), `energy` (`3.7` eV), `max` (`1e13` cm⁻²) |
| `test tddb` | Life of the gate oxide at a list of gate voltages. 2D only | **`vgs.stress`**, `width` (`1` µm), `area` (cm², default: this transistor), `weibull` (`2`), `ppm` (`100`), `temps`; the laws: `law.e` (`-9.356,1.7901,0.1225`), `law.1e` (`-11.299,247.2,0.0237`), `law.area` (`1e-3` cm²) |
| `test custom` | Runs your own Genius `SOLVE` / `EXPORT` / `HOOK` cards that follow it (no automatic extraction) | **`prefix`** |

Every test accepts `prefix=` (unique per device, defaults `transfer`, `output`, `bvdss`, `cv`, `ac`, `diode`, `gummel`, `icvce`, `transient`, `inverter`, `see`, `optical`, `hysteresis`, `bti`, `hci`, `tddb`) and terminal overrides matching your `CONTACT ID=` names:

- `transfer`: `drain`, `gate`, `source` (defaults match those names) and `body` (empty by default; required when `vbs=` is set)
- `output`, `bvdss`, `ac`, `inverter`, `hysteresis`, `bti`, `hci`: `drain`, `gate`, `source`
- `tddb`: `gate`
- `transient`: `contact` (default `gate`), `sense` (`drain`)
- `see`: `contact` (`drain`), `gate`
- `optical`: `contact` (`cathode`)
- `cv`: `gate`, `body`
- `diode`: `anode`, `cathode`
- `gummel`, `icvce`: `emitter`, `base`, `collector`

Write all biases in the device's own polarity: a PMOS or PNP file uses negative voltages and currents. For convergence robustness, Wafer Fab automatically prepends a Poisson equilibrium pre-solve before coupled `DDML1` equilibrium, and ramps `QDDM` decks through Poisson, classical `DDML1`, and staged density-gradient equilibrium solves. Multi-curve sweeps (`output`, `icvce`, and multi-`vbs` `transfer`) alternate sweep direction across curves so each curve starts from the converged endpoint of the previous one without wasting a fine-step return ramp.

In Wafer Fab, a device's tests run in parallel up to the design's **Workers** limit (under **Runs in parallel** in the DOE panel), bounded globally by **CPU cores, all decks** (and **3D jobs, all decks** for 2.5D/3D runs). Each Genius test uses **Genius cores** MPI processes (set in **Runs in parallel** or the top **Runs** menu, or overridden via `TCAD_GENIUS_CORES`; default `1`).

Quasi-static `test cv` sweeps the gate in DC in two legs starting from 0 V (`0 -> vg.stop` and `0 -> vg.start`), exports a `.vtu` at every bias point, integrates gate charge with Gauss's law ($Q_g = \varepsilon_{\text{ox}} E_y$) across the gate-oxide triangles within `x_center` $\pm$ `half_width`, and differentiates $C = dQ_g/dV_g$. It also extracts surface and sheet carrier densities vs. $V_G$ into `<prefix>_carriers.csv` and `<prefix>_carriers.measurement.json`.

With `freq=`, every bias also gets a small-signal AC solve, and the capacitance at that frequency is taken from the AC field in the same oxide window. Both curves go into `<prefix>_cv.csv` and into one plot. In a capacitor without source and drain, the inversion layer is fed only by thermal generation, so at 1 MHz the curve stays at its minimum while the quasi-static one rises again. In a transistor the channel fills from the source and drain; in a long gate this takes time, which moves the rising edge to higher gate voltage. The window is a local value: for the capacitance of a whole long gate, use `C(gate,gate)` in `<prefix>_ac.dat`.

`test ac` drives the gate, the drain and the source in turn and writes `<prefix>_ac.csv` (gains, capacitances, Y and S) and `<prefix>.s2p` (Touchstone, for circuit simulators). Limits of the small-signal tests:

- $f_{\max}$ contains no gate-finger or wiring resistance, only what is in the simulated cross-section, so it is higher than a measured one. A contact's `contact_res` is included.
- `quantum=on` (density gradient) is refused; use `vandort=on`.
- A capacitor's inversion layer that is fed by generation alone is not accurate below about 1 Hz (rounding), so `freq=` starts at 1 Hz.
- Doping must reach the wafer backside. An undoped mesh row there charges slowly through the substrate and adds a false step to $C_{dg}$ and the output conductance near 1 MHz.

Notes on the tests in time (`transient`, `inverter`, `see`, `optical`):

- **Reverse recovery:** in `test transient`, name the same contact twice (`contact=anode sense=anode`), with `v.high` forward and `v.low` reverse.
- **Inverter:** the load is a resistor, not a PMOS. A circuit with several devices would need Cogenda's SPICE library, which open-source Genius does not include.
- **Strike position:** without `x`, the track goes through the middle of the struck contact. In 2D the charge is spread evenly over 1 µm of width; only a 3D device has a real track. An LET of 1 MeV·cm²/mg creates 10.3 fC per µm of track.
- **Charge collection takes time.** If the current has not decayed at `t.stop`, the result says that `Q_coll_C` is a lower limit. Raise `t.stop`.
- **Light** is traced as rays with each material's refractive index, without thin-film interference. A contact over the whole surface keeps it out, and the result says so.

Notes on `hysteresis`, `bti`, `hci` and `tddb`. Read [how far they can be trusted](validation.md#15-traps-hysteresis-and-ageing) first:

- **Hysteresis** needs traps: `dit=` or `trap` cards. Start well below $V_T$, or some traps are full from the start. At very high rates the charging current of the gate makes a window of its own; the result then says so.
- **Bias stress** has constants for PMOS transistors under negative gate stress, measured on 2.2 to 2.7 nm oxide. Above 5 nm the result suggests `nit=` and `nit.tox=0`. A positive `vgs.stress` needs `nf=` (trapped electrons) or `nit=` of your process. There is no recovery after the stress. For a process of your own, fit `nf` and `nit` to one measured shift.
- **Hot carriers:** the loss of current is good to a factor of about 1.5 on the NMOS technology the law was fitted to. On two others it was up to 2 times too large and 3 to 5 times too small. For a life at the supply, give one measured loss of your transistor at the same stress voltages (`measured=`, `measured.time=`), and `vgs.supply=`, the worst gate voltage at the supply (about half of it). `life_ratio` follows the measured growth between 5.5 and 7.5 V; lower supplies are an extrapolation, and below 3.7 V the life is too long, because the law leaves out the ways in which carriers gain enough energy there. The loss rises too much with the gate voltage (1.4 to 1.6 times from 1 to 3 V). For a PMOS the test shows where the damage goes, but gives no life.
- **Gate stacks:** `bti`, `hci` and `tddb` work through any stack of insulators up to 2 µm, such as SiO2/HfO2. The field is the one in the insulator that touches the silicon, and the laws are those of SiO2. Without a gate in reach the status is `no_oxide_field`.
- **A run that stops early** has the status `stopped_early`, and a note names the stress times, rates or voltages without a complete curve. Values after 10 years are then left out.
- **Oxide life** is given by two laws, E and 1/E, which part at low field: take the lower one. Both are for oxides above about 5 nm. Set `area=` to the gate area of the whole chip and `weibull=` to the slope of your oxide.

### Calibrating hot-carrier ageing

Do these steps in this order; each one fixes what the next one needs.

1. **Fresh transistor:** $V_T$, linear and saturation current, and the overlap of gate and drain extension. Traps under the gate cost far more current than traps in the extension, so the overlap matters more than any constant of the law.
2. **Substrate current** against $V_{GS}$ at three or more drain voltages, with `impact=local`. Near the silicon surface, the published surface coefficients fitted two technologies better than the built-in ones. They go into the device file as cards, in place of `impact=local`:

    ```
    PMI Region=region_0 Type=Impact Model=Default real<N.IONIZA>=2.45e6 real<LAN300>=6.703e-7 real<CutLow>=0.02 real<CutEnd>=0.03
    MODEL Region=region_0 II=Local II.Force=GradQf
    ```

    Adjust the extension (dose, depth, overlap) until both the level and the growth with the drain voltage fit. A growth that is too slow here makes the damage grow too slowly as well.
3. **`power=`** from the slope of the loss against time on a double logarithmic scale.
4. **`lambda=`** from the loss at several drain voltages. Shorter: it grows faster. Leave `energy=` alone, because only energy over path counts, and `relax=` too: it is a published length of silicon.
5. **`reach=`** from the shift of $V_T$ for the same loss of current. Larger: more shift.
6. **`rate=`** last: scale it until the loss at the reference stress fits. Repeat it after every change of `lambda=` or `reach=`.
7. **Check** another gate length or gate voltage that you did not fit.

With one measured loss only, skip steps 3 to 6 and use `measured=` and `measured.time=`.

## Extracted Parameters

Each completed test writes `<prefix>.measurement.json` containing its curve references and extracted scalar results. Wafer Fab displays these values in the **Results** view, in DOE response tables, and in report `@check`, `@value`, and `@trend` directives:

| Test | JSON key | Definition |
|---|---|---|
| `transfer` | `VT_V` | Constant-current threshold voltage at `criterion` (A; per µm of width in 2D, whole simulated mesh in 3D). |
| | `VT_lin_V` | Linear extrapolation from maximum transconductance minus $\lvert V_{DS}\rvert/2$ (UCB Table 8 method). |
| | `VT_high_V`, `DIBL_mV_V` | Constant-current threshold at `vds.high` and drain-induced barrier lowering in mV/V (requires both `vds.high` and `criterion`). |
| | `SS_mV_dec` | Minimum subthreshold swing (mV/dec) over three-step windows in $[10^{-13}, 10^{-7}]$ A. |
| | `gm_max_S`, `beta_A_V2` | Peak transconductance and $\beta = g_{m,\max}/\lvert V_{DS}\rvert$. |
| | `Idlin_A` | Linear-region drive current at the end of the low-`vds` sweep (`vgs.stop`). |
| | `Ion_A`, `Ioff_A` | On current (at `vgs.stop`) and off current (at $V_{GS} = 0$ V, or `vgs.start` if 0 V is outside the sweep). Taken from the `vds.high` curve when `vds.high` is set, otherwise from the linear `vds` curve. |
| | `gamma_V05`, `gamma_vbs<V>_V05` | Body-effect coefficient $\Delta V_{T,\text{lin}} / (\sqrt{\phi_b + \lvert V_{BS}\rvert} - \sqrt{\phi_b + \lvert V_{BS,0}\rvert})$ for each body bias relative to the first `vbs` level (requires `body`, `vbs`, and `phi_b`). `gamma_V05` is a list; scalar `gamma_vbs<|VBS|>_V05` keys (such as `gamma_vbs1_V05`) expose individual values for `@check`. Use the $\phi_b$ convention of your reference data (usually $2\phi_F$; UCB Table 8 uses $\phi_B = (kT/q)\ln(N/n_i)$). |
| `bvdss` | `BVDSS_V` | Terminal drain-to-source voltage $P(\text{drain}) - P(\text{source})$ where $\lvert I_D\rvert$ reaches `criterion` (the curve tracer's load resistor is excluded). |
| | `breakdown_near_V` | Recorded only if the solver dropped off the breakdown branch before reaching `criterion`: gives the voltage just before current collapsed (`BVDSS_V` is omitted). |
| `cv` | `C_max_fF_um2`, `C_min_fF_um2`, `C_at_min_V` | Accumulation (oxide) and minimum quasi-static capacitance per µm², and the gate voltage of the minimum. |
| | `C_min_ac_fF_um2`, `frequency_Hz` | Minimum capacitance per µm² at the frequency of `freq=`. |
| | `V_mg_V`, `V_inv_V` | Midgap gate voltage (where surface $n = p$) and strong-inversion voltage (where surface minority density crosses bulk $\lvert N_{\text{net}}\rvert$). |
| `ac` | `gm_S`, `gds_S`, `Cgg_F`, `Cgs_F`, `Cgd_F` | Transconductance, output conductance and gate capacitances at `f.start` (per µm of width in 2D). |
| | `fT_Hz`, `fmax_Hz` | Highest frequency where the current gain $\lvert h_{21}\rvert$, or Mason's unilateral power gain $U$, falls through 1. Left out, with a note, if the gain is still above 1 at `f.stop`. |
| | `fT_gm_Hz` | $g_m/(2\pi C_{gg})$ at `f.start`, for comparison with `fT_Hz`. |
| | `current_sum_error` | Largest sum of all AC terminal currents over the largest of them; a solver check, normally below 1e-7. |
| `diode` | `n_ideality`, `IS_A` | Ideality factor and saturation current fitted to the exponential forward-bias region. |
| | `Vf_V`, `If_max_A`, `Ron_ohm_um` | Forward turn-on voltage at `criterion`, peak forward current, and differential on-resistance at the end of the forward sweep. |
| | `Ir_A`, `Vbr_V`, `Vbr_near_V` | Reverse current at the end of the reverse sweep, reverse breakdown voltage at `rev.criterion`, and pre-collapse voltage if breakdown current was lost. |
| `transfer`, `diode` with `temps=` | `dVT_dT_mV_K`, `dVT_lin_dT_mV_K`, `dVf_dT_mV_K` | Slope of `VT_V`, `VT_lin_V` or `Vf_V` against temperature. These and the next row belong to the extra result `<prefix>_temps`. |
| | `Ea_eV`, `Ea_at_V` | Activation energy of the off or reverse current, and the voltage it was read at. Currents below $10^{-16}$ A are left out. |
| `transient` | `I_on_A`, `I_off_A`, `I_peak_A` | Current of `sense` at the end of the pulse, before it, and at its highest. |
| | `t_on_s`, `t_off_s`, `t_rise_s`, `t_fall_s` | Delay of the current between the 50 % points, and its 10–90 % times. |
| | `Q_drive_C`, `E_J` | Charge delivered to the pulsed contact while the pulse is on, and the energy taken from all sources. |
| | `I_rr_A`, `Q_rr_C`, `t_rr_s` | Reverse recovery: peak current, charge, and the time from zero current to 10 % of the peak. |
| `inverter` | `VOH_V`, `VOL_V`, `VM_V`, `gain_max` | Output levels, the voltage where output and input are equal, and the largest gain. |
| | `VIL_V`, `VIH_V`, `NML_V`, `NMH_V` | Input voltages where the gain is 1, and the noise margins. |
| | `tpHL_s`, `tpLH_s`, `tpd_s`, `P_static_W`, `E_supply_J` | Delays between the 50 % points and their mean, power with the transistor on, and supply energy of the pulse. |
| `see` | `Q_coll_C`, `Q_created_C`, `collected` | Charge collected by the struck contact, charge created by the track, and their ratio. |
| | `I_peak_A`, `t_peak_s`, `FWHM_s`, `I_dark_A` | Height, time, and width at half height of the current spike, and the current before it. |
| `optical` | `I_photo_A`, `I_dark_A`, `responsivity_A_W` | Photocurrent (light minus dark), dark current, and photocurrent per watt of incident light. |
| | `QE`, `absorbed` | Electrons in the contact per incident photon, and the absorbed part of the light. |
| | `t_rise_s`, `t_fall_s` | 10–90 % times of the photocurrent. |
| `transient`, `see` | `kcl_error` | Largest sum of all terminal currents over the largest current; a solver check, normally below 1e-6. |
| `hysteresis` | `window_mV`, `window_rate_V_s` | Widest window (threshold going back minus threshold going out) and its rate. All rates are in the plot **Window**. |
| `bti` | `dVT_mV`, `dgm_pct`, `dIon_pct` | Shift of the threshold, and changes of the peak transconductance and of the current at `vgs.stop`, after 10 years. |
| | `n_time`, `lifetime_s` | Power of the time, and the time to a shift of `limit`. Without `lifetime_s`, a note says why. |
| `bti`, `hci` | `dNf_cm2`, `dNit_cm2` | Largest fixed charge and largest density of new interface traps after 10 years. |
| `hci` | `life_ratio`, `lifetime_s` | Time to the same loss of saturation current at the supply (`vds.high`, `vgs.supply`) over that under stress; the life at the supply itself, only with `measured=`. NMOS only. |
| | `x_damage_um`, `F_heat_MV_cm` | Place of the largest damage and the field that heats the carriers there. |
| | `dIdlin_pct`, `dIdsat_pct`, `dIdsat_rev_pct` | Change of the linear current, of the saturation current, and of that with source and drain exchanged, after 10 years. |
| `tddb` | `t63_E_s`, `t63_1E_s`, `t_ppm_E_s`, `t_ppm_1E_s` | Time until 63 % and until `ppm` of the oxides fail at the highest stress voltage, by the E and the 1/E law. |
| | `V10y_E_V`, `V10y_1E_V` | Gate voltage at which `ppm` of the oxides fail in 10 years, if it lies within `vgs.stress`. |
| all, with `self_heating=` | `Tmax_K`, `DeltaT_K` | Highest temperature in the device during the test, and its rise above the ambient. |
| `gummel` | `beta_max`, `beta_max_IC_A`, `beta_max_VBE_V` | Peak DC current gain $I_C/I_B$ and the collector current and $V_{BE}$ where it occurs. |
| | `NF`, `NE`, `IS_A`, `ISE_A` | Collector and base ideality factors and saturation currents, fitted in the exponential window above $100\times$ the $V_{BE} = 0$ leakage floor (`IC_leak_A`, `IB_leak_A`). |
| `icvce` | `beta`, `IC_A`, `VA_V` | Current gain and collector current at the highest `ib` level, and median Early voltage across curves ($V_{CE}$-axis intercept of the 40 to 90 % forward-active linear fit, negative for an NPN). |

## Device Genius Files

For a mask deck, each device runs `genius/<device>.inp` beside `process.in`. To share one Genius file across multiple devices (for example several gate lengths of the same MOSFET type), set `"genius": "nmos.inp"` in that device's entry in `layout/devices.json`. Devices without a Genius file stop after the process step. `"default_devices"` in `layout/devices.json` lists the devices selected when the project is first opened. Unmasked decks (with no `layout/devices.json`) look for `genius/device.inp` or `genius/<deck-stem>.inp`.

When you run wafers in Wafer Fab, each device executes its process flow followed by its electrical tests on the final structure ([Electrical tests](wafer-fab.md#electrical-tests)). Editing a Genius file invalidates only the electrical row, so the process nodes stay cached. Use **Set up tests…** (when no device has tests yet), **✎ Edit tests**, or the **Electrical** view to create and edit these files with forms.

A device file uses standard Genius syntax extended with three Bird's Beak TCAD cards (`physics`, `CONTACT`, and `test`). Wafer Fab writes `IMPORT`, the resolved electrode bindings, equilibrium solves, and `END`, plus `GLOBAL` and `METHOD` unless your file defines them before the first `test` card (do not write `IMPORT` or `END` yourself):

```
physics mobility=IALM qf=1e10 vandort=on            # BOUNDARY / PMI / MODEL for every interface and region
CONTACT Type=GateContact  ID=gate WorkFunction=5.29
CONTACT Type=OhmicContact ID=source
CONTACT Type=OhmicContact ID=drain
CONTACT Type=OhmicContact ID=body Label=backside
METHOD  Type=DDML1 NS=Basic LS=MUMPS MaxIteration=80   # optional: replaces the generated METHOD
test transfer vds=-0.05 vds.high=-3.3 vgs.stop=-3.3 criterion=1e-7
test output   vgs=-1.1,-2.2,-3.3 vds.stop=-3.3
test custom   prefix=breakdown                      # a run of your own Genius cards:
SOLVE Type=DCSWEEP VScan=drain VStart=0 VStep=-0.5 VStop=-10 out.prefix=breakdown
```

Summary of device-file rules:

- **`physics`** (at most one per file): accepts `mobility` (`default`, `IALM`, `Lucent`, `Philips`, `Lombardi`, `HP`, `Constant`), `qf` (cm⁻²), `dit` (cm⁻² eV⁻¹), `nint` (cm⁻², `IALM` only), `fermi` (`on`/`off`), `damping` (`on`/`off`), `poly_depletion` (`on`/`off`), `poly_active_max` (cm⁻³), `vandort` (`on`/`off`), `quantum` (`off`/`on`/`holes`/`both`), `bbt` (`off`/`local`/`hurkx`/`nonlocal`), `bbt_constants` (`genius`/`indirect`), `srh` (`on`/`off`), `srh_tau` (s), `auger` (`on`/`off`), `tat` (`off`/`hurkx`/`nonlocal`), `impact` (`on`/`off`), `surface_recomb` (cm/s), `gate_tunneling` (`off`/`direct`/`fn`), `hot_carrier` (`on`/`off`), `contact_res` (Ω·µm), `silicide_resistive` (`on`/`off`), `schottky_tunneling` (`on`/`off`), `schottky_mn`, and `schottky_mp` (electron masses). See [Physical Models](#physical-models).
- **`CONTACT`** (must appear before the first `test` card, with unique `ID=`): accepts `Type=GateContact|OhmicContact|SchottkyContact`, `ID=<name>`, `WorkFunction=<eV>` (required for `GateContact` and `SchottkyContact`, 2.0 to 7.0 eV), `Label=<gds-label>|top|topside|backside|internal|<a+b>`, `Material=poly|aluminum|titanium|tisi2|molybdenum|cobalt|cosi|cosi2|nickel|nisi|nisi2`, and for `Label=internal` (`OhmicContact` only) `Depth=<µm>` or `Y=<µm>` plus `Side=both|left|right`.
- **`test`** (up to 12 tests per device, each with a unique `prefix=`):
    - `transfer`: `vds`, `vgs.stop`, and optionally `vgs.start`, `vgs.step`, `ramp`, `criterion`, `vds.high`, `body`, `vbs`, `phi_b`.
    - `output`: `vgs` (comma-separated), `vds.stop`, and optionally `vds.step`, `ramp`.
    - `bvdss`: `vds.stop`, and optionally `vds.step`, `criterion`, `impact` (`existing`/`local`), `region`.
    - `cv`: `vg.start`, `vg.stop`, and optionally `vg.step`, `x_center`, `half_width`.
    - `diode`: optionally `v.forward`, `v.reverse`, `v.step`, `reverse.step`, `criterion`, `rev.criterion`, `impact` (`existing`/`local`), `region`.
    - `gummel`: `vce`, `vbe.stop`, and optionally `vbe.start`, `vbe.step`, `ramp`.
    - `icvce`: `ib` (comma-separated, A), `vce.stop`, and optionally `vce.step`.
    - `custom`: `prefix=`, followed by your own Genius `SOLVE`, `EXPORT`, or `HOOK` cards.
    - Every non-custom test also takes `prefix=` and its electrode overrides (`drain`, `gate`, `source`, `body`; `gate`, `body` for `cv`; `anode`, `cathode` for `diode`; `emitter`, `base`, `collector` for `gummel` and `icvce`).
- **Card placement and DOE factors:** Genius cards (`MODEL`, `PMI`, `# @env ...`) before the first `test` card apply to every test run before equilibrium; `SOLVE`, `EXPORT`, and `HOOK` cards must follow a `test` card and belong only to that test's run. `{{name=value}}` DOE factors work inside Genius files just as in `process.in`, and appear automatically in Wafer Fab's DOE panel.
- **Polarity:** Write all biases and currents in the device's own polarity (negative for PMOS and PNP devices).
