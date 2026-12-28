#!/usr/bin/env python3
"""The experimental models after Hollauer's thesis: `method five.stream` and `method eta`.

five.stream (diffuse/fivestream.c)
  1. dilute boron without damage diffuses as with two.dim, inert and in dry O2, and keeps its dose;
     an oxidation under a closed nitride film (singular oxidant matrix) finishes and gives the two.dim well;
  2. high-dose P with SPER + transient activation (act.tau) + strong PV pairing (pair.E=1.2) converges
     without a black-hole pileup at the amorphous/crystalline boundary, with and without implant damage
     (damage in the regrown layer once hid a pileup to 1.1e21 cm-3);
eta (oxide/eta_ox.c)
  3. flat wet growth follows the exact Deal-Grove law of SUPREM's own coefficients;
  4. flat growth hardly feels the stress terms (a flat film grows free of stress);
  5. LOCOS: a bird's beak; stress makes it shorter; with iso.strain (one mechanical solve) the false
     pressure stops the oxidation, the reason for the thesis' second solve;
  6. a poly gate oxidizes as with compress, and keeps its phosphorus;
  7. weto2 -> nitrogen continue -> weto2 continue resets eta cleanly across the inert anneal;
both + 1D etch
  8. they run together, and a deck can switch back to the old models;
  9. 1D dry/isotropic etch cuts stacked oxide layers accurately without silent no-ops;
damage and pairing rate of five.stream
 10. amorphized silicon that regrows loses its stored implant interstitials (I311) with five.stream, below it they
     stay; with two.dim and fermi all of them stay (their plus.n is fitted that way);
 11. pair.bar slows the pairing of phosphorus in lightly doped silicon, hardly in n+ silicon, where half of the
     interstitials are negative and attracted by P+;
the parameter file data/models/five_stream.mod
 12. a buried boron marker feels the oxidation-enhanced diffusion of two.dim from 850 to 1100 C, dry and wet (the inert
     surface recombination of the file once hid it below 1000 C);
 13. pairs come apart at an interface: phosphorus taken by the interface traps leaves no hole in the first node, and the
     trapped dose does not depend on the mesh;
 14. the end-of-range loops of an amorphizing implant do not depend on the mesh;
 15. silicon that regrew in a skipped low-temperature step still starts its next anneal with the vacancies of thermal
     equilibrium, also after a film deposition has changed the nodes;
 16. pairs at the solver's floor (1 cm-3, silicon without the dopant) do not keep a wet oxidation in 2D from converging;
 17. cluster growth, which switches on at the interstitial equilibrium, does not make the Newton iteration jump back and
     forth between its two branches in n+ silicon;
 18. 750 C dry OED with five_stream.mod and 850 C dry OED with default modelrc match two.dim (no yield->1 distortion);
 19. a 2D masked non-amorphizing implant is not falsely classified as Type-II EOR dislocation loops at the mask edge;
 20. SPER regrowth in a skipped 650 C step before any diffuse card still marks and equilibrates the regrown layer,
     and pair.rc=0 plus mesh growth between PCL+trap diffuses run cleanly without divide-by-zero or stale bounds.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from suprem_env import suprem_env

VACANCY, BORON, PHOSPHORUS, STORED, DAMAGE, BCL, PCL, P_ACT, B_ACT, TRAPPED = 0, 5, 3, 27, 50, 28, 59, 21, 23, 30     # solution numbers
FIVE_MOD = Path(__file__).resolve().parents[1] / "data/models/five_stream.mod"
AMORPHOUS = 1.15e22                 # amorph.thr (cm-3)
OXIDE, SILICON, POLY = 1, 3, 4      # materials

ONE_D = """option quiet
method {m} vertical grid.oxide=0.01
line x loc=0 spac=0.02 tag=l
line x loc=0.02 spac=0.02 tag=r
line y loc=0 spac=0.004 tag=t
line y loc=0.4 spac=0.02
line y loc=2 spac=0.2
line y loc=20 spac=3 tag=b
region silicon xlo=l xhi=r ylo=t yhi=b
boundary exposed xlo=l xhi=r ylo=t yhi=t
boundary backside xlo=l xhi=r ylo=b yhi=b
initialize orient=100 phosphorus conc=1e14
deposit oxide thick=0.01 divisions=3
implant boron dose=1e13 energy=35 pearson
structure outfile=start.str
diffuse time=20 temp=1000 {gas}
structure outfile=end.str
quit
"""
CLOSED = """option quiet
mode one.dim
method {m} vertical grid.oxide=0.01
line x loc=0 spac=0.004 tag=t
line x loc=0.4 spac=0.004
line x loc=1.6 spac=0.04
line x loc=2 spac=0.1
line x loc=10 spac=1.5 tag=b
region silicon xlo=t xhi=b
boundary exposed xlo=t xhi=t
boundary backside xlo=b xhi=b
initialize orient=100 boron conc=3e14
implant phosphorus dose=1e13 energy=150 pearson
diffuse time=60 temp=1100 nitrogen
diffuse time=20 temp=1000 dryo2
deposit nitride thick=0.18 divisions=4
diffuse time=120 temp=1000 weto2
structure outfile=end.str
quit
"""
BOX = """option quiet
line x loc={x0} spac=0.08 tag=l
line x loc=0 spac=0.02
line x loc={x1} spac=0.08 tag=r
line y loc=0 spac=0.02 tag=t
line y loc=0.3 spac=0.04
line y loc=1.5 spac=0.3 tag=b
region silicon xlo=l xhi=r ylo=t yhi=b
boundary exposed xlo=l xhi=r ylo=t yhi=t
boundary backside xlo=l xhi=r ylo=b yhi=b
initialize orient=100 boron conc=1e15
"""
WIDE = BOX.format(x0=-0.6, x1=0.6)
MASK = "deposit oxide thick=0.02 divisions=2\ndeposit nitride thick=0.15 divisions=3\netch nitride left p1.x=0\n"
END = "structure outfile=end.str\nquit\n"
STRESS = "oxide Vc=300 Vr=12.5 Vd=75 stress.dep=true\n"
FLAT = WIDE + "deposit oxide thick=0.02 divisions=2\n{s}method eta grid.oxide=0.03\ndiffuse time=6 temp=1000 weto2\n" + END
LOCOS = WIDE + MASK + "{s}method eta {o} grid.oxide=0.03\ndiffuse time=6 temp=1000 weto2\n" + END
GATE = BOX.format(x0=-0.3, x1=0.3) + """deposit oxide thick=0.01 divisions=2
deposit poly thick=0.12 divisions=5 phosphorus conc=1e19
etch poly left p1.x=0
structure outfile=start.str
method {m} grid.oxide=0.02
diffuse time=5 temp=950 weto2
""" + END
SWITCH = WIDE + "implant boron dose=1e13 energy=30 pearson\n" + MASK + """structure outfile=start.str
method five.stream eta grid.oxide=0.03
diffuse time=3 temp=1000 weto2
structure outfile=middle.str
method two.dim vertical
diffuse time=3 temp=1000 weto2
""" + END
SPER_ACT = """option quiet
mode one.dim
line x loc=0 spac=0.002 tag=t
line x loc=0.3 spac=0.002
line x loc=1.0 spac=0.05
line x loc=5.0 spac=0.5 tag=b
region silicon xlo=t xhi=b
boundary exposed xlo=t xhi=t
boundary backside xlo=b xhi=b
initialize orient=100 boron conc=1e16
deposit oxide thick=0.008 divisions=2
phosphorus silicon act.thresh=3.5e18 act.tau.0=3e-14 act.tau.E=4.0
vacancy silicon phosphorus pair.E=1.2
implant phosphorus dose=3e15 energy=25 pearson plus.n=0.065
structure outfile=start.str
method five.stream vertical
diffuse time=0.01 temp=900 t.final=1050 nitrogen
diffuse time=0.0833333 temp=1050 nitrogen continue
structure outfile=end.str
quit
"""
COLUMN = """option quiet
mode one.dim
line x loc=0 spac=0.002 tag=t
line x loc=0.4 spac=0.002
line x loc=1.0 spac=0.05
line x loc=5.0 spac=0.5 tag=b
region silicon xlo=t xhi=b
boundary exposed xlo=t xhi=t
boundary backside xlo=b xhi=b
initialize orient=100 {background}
method {m}
"""
REGROWN = COLUMN + """implant phosphorus dose=3e15 energy=40 pearson plus.n=0.1
structure outfile=start.str
diffuse time=30 temp=600 nitrogen
structure outfile=end.str
quit
"""
BARRIER = COLUMN + """interst silicon phosphorus pair.bar={bar}
implant phosphorus dose=1e13 energy=30 pearson plus.n=0
deposit oxide thick=0.02 divisions=2
diffuse time=0.5 temp=1000 nitrogen
structure outfile=end.str
quit
"""
ETA_INERT = BOX.format(x0=-0.4, x1=0.4) + """deposit oxide thick=0.02 divisions=2
method eta grid.oxide=0.03
diffuse time=3 temp=1000 weto2
diffuse time=20 temp=1000 nitrogen continue
diffuse time=3 temp=1000 weto2 continue
""" + END
ETCH_1D = """option quiet
mode one.dim
line x loc=0 spac=0.01 tag=t
line x loc=1.0 spac=0.05 tag=b
region silicon xlo=t xhi=b
boundary exposed xlo=t xhi=t
boundary backside xlo=b xhi=b
initialize orient=100 boron conc=1e15
deposit oxide thick=0.008 divisions=2
deposit oxide thick=0.240 divisions=10
etch oxide dry thick=0.232
structure outfile=mid.str
etch oxide dry thick=0.012
structure outfile=end.str
quit
"""

DECKS = {f"{m} {gas}": ONE_D.format(m=m, gas=gas) for m in ("two.dim", "five.stream") for gas in ("nitrogen", "dryo2")}
DECKS.update({f"closed {m}": CLOSED.format(m=m) for m in ("two.dim", "five.stream")})
DECKS.update({"flat": FLAT.format(s=""), "flat stress": FLAT.format(s=STRESS), "locos": LOCOS.format(s="", o=""),
              "locos stress": LOCOS.format(s=STRESS, o=""), "locos iso": LOCOS.format(s=STRESS, o="iso.strain"),
              "gate eta": GATE.format(m="eta layer.width=0.003"), "gate compress": GATE.format(m="compress"),
              "switch": SWITCH, "sper act": SPER_ACT, "eta inert": ETA_INERT, "etch 1d": ETCH_1D})
DECKS["sper act, no damage"] = SPER_ACT.replace("plus.n=0.065", "plus.n=0")
DECKS.update({f"regrown {m}": REGROWN.format(m=m, background="boron conc=1e16") for m in ("two.dim", "fermi", "five.stream")})
DECKS.update({f"barrier {bar} {name}": BARRIER.format(m="five.stream", background=background, bar=bar) for bar in (0, 0.7)
              for name, background in (("light", "boron conc=1e14"), ("n+", "arsenic conc=1.5e20"))})
FIVE_SD = """option quiet
mode one.dim
method five.stream vertical grid.oxide=0.02
line x loc=0 spac=0.004 tag=t
line x loc=0.35 spac=0.008
line x loc=1.5 spac=0.05
line x loc=10 spac=1.5 tag=b
region silicon xlo=t xhi=b
boundary exposed xlo=t xhi=t
boundary backside xlo=b xhi=b
initialize orient=100 {bg}
source {mod}
deposit oxide thick=0.008 divisions=2
implant {imp}
structure outfile=start.str
diffuse time=0.1666666667 temp=900 nitrogen
diffuse time=0.01 temp=900 t.final=1050 nitrogen continue
diffuse time=0.08333333333 temp=1050 nitrogen continue
structure outfile=end.str
quit
"""
DECKS["five_mod nsd"] = FIVE_SD.format(bg="boron conc=5e16", mod=FIVE_MOD,
                                       imp="phosphorus dose=3e15 energy=40 dualpearson angle=7 rotation=30 plus.n=1")
DECKS["five_mod psd"] = FIVE_SD.format(bg="phosphorus conc=3e16", mod=FIVE_MOD,
                                       imp="boron dose=3e15 energy=20 dualpearson angle=7 rotation=30 plus.n=1")
DECKS["five_mod psd no_tau"] = DECKS["five_mod psd"].replace(
    f"source {FIVE_MOD}", f"source {FIVE_MOD}\nboron silicon cl.tau.0=0")
GRID_1D = """option quiet
mode one.dim
method {m} vertical grid.oxide=0.01
line x loc=0 spac={h} tag=t
line x loc=0.4 spac={h}
line x loc=1.6 spac=0.04
line x loc=10 spac=1.5 tag=b
region silicon xlo=t xhi=b
boundary exposed xlo=t xhi=t
boundary backside xlo=b xhi=b
initialize orient=100 {bg}
{mod}
method {m}
"""
MARKER = GRID_1D + """implant boron dose=1e12 energy=80 pearson
structure outfile=start.str
diffuse time={t} temp={temp} {gas}
structure outfile=end.str
quit
"""
OED = {(750, "dryo2"): 120, (850, "dryo2"): 120, (900, "dryo2"): 60, (900, "weto2"): 60, (1000, "dryo2"): 20, (1100, "dryo2"): 5}     # minutes
for (temp, gas), t in OED.items():
    for m in ("two.dim", "five.stream"):
        for g in ("nitrogen", gas):
            DECKS[f"marker {m} {temp} {t} {g}"] = MARKER.format(m=m, h=0.004, bg="boron conc=1e14", mod=f"source {FIVE_MOD}" if m == "five.stream" else "", t=t, temp=temp, gas=g)
for g in ("nitrogen", "dryo2"):
    DECKS[f"marker modelrc five.stream 850 120 {g}"] = MARKER.format(m="five.stream", h=0.004, bg="boron conc=1e14", mod="", t=120, temp=850, gas=g)
TRAPS = GRID_1D + "diffuse time=40 temp=850 dryo2\nstructure outfile=end.str\nquit\n"
DECKS.update({f"traps {h}": TRAPS.format(m="five.stream", h=h, bg="phosphorus conc=3e17", mod=f"source {FIVE_MOD}") for h in (0.002, 0.008)})
DECKS["pairs at the floor"] = f"""option quiet
method five.stream vertical grid.oxide=0.02
line x loc=0 spac=0.1 tag=l
line x loc=0.2 spac=0.1 tag=r
line y loc=0 spac=0.01 tag=t
line y loc=0.3 spac=0.03
line y loc=1.6 spac=0.08
line y loc=4 spac=0.4
line y loc=10 spac=1.5 tag=b
region silicon xlo=l xhi=r ylo=t yhi=b
boundary exposed xlo=l xhi=r ylo=t yhi=t
boundary backside xlo=l xhi=r ylo=b yhi=b
initialize boron conc=3e14 orient=100
source {FIVE_MOD}
implant phosphorus dose=1e13 energy=150 pearson plus.n=1
diffuse time=30 temp=1000 nitrogen
structure outfile=start.str
diffuse time=2 temp=1000 weto2
structure outfile=end.str
quit
"""
DECKS["n+ strip"] = f"""option quiet
method five.stream vertical grid.oxide=0.02
line x loc=0 spac=0.02 tag=l
line x loc=0.04 spac=0.02 tag=r
line y loc=0 spac=0.004 tag=t
line y loc=0.35 spac=0.008
line y loc=1.5 spac=0.05
line y loc=10 spac=1.5 tag=b
region silicon xlo=l xhi=r ylo=t yhi=b
boundary exposed xlo=l xhi=r ylo=t yhi=t
boundary backside xlo=l xhi=r ylo=b yhi=b
initialize orient=100 boron conc=5e16
source {FIVE_MOD}
deposit oxide thick=0.008 divisions=2
implant phosphorus dose=3e15 energy=40 dualpearson angle=7 rotation=30 plus.n=1
structure outfile=start.str
diffuse time=0.1666666667 temp=900 nitrogen
structure outfile=end.str
quit
"""
DECKS["five_mod nsd coarse"] = DECKS["five_mod nsd"].replace("line x loc=0 spac=0.004", "line x loc=0 spac=0.006").replace("line x loc=0.35 spac=0.008", "line x loc=0.35 spac=0.006")
WARM = "diffuse time=1 temp=900 nitrogen\n"                                                             # the defect fields exist
LATER = "deposit oxide thick=0.02 divisions=3\nimplant boron dose=2e12 energy=10 pearson plus.n=1\n"     # new nodes, free interstitials
for name, low in (("regrown film", ""), ("regrown 650 C, film", "diffuse time=30 temp=650 nitrogen\n")):
    DECKS[name] = (DECKS["five_mod nsd"].replace("implant phos", WARM + "implant phos").replace("structure outfile=start.str\n", low + LATER + "structure outfile=start.str\n")
                   .replace("diffuse time=0.1666666667 temp=900 nitrogen\n", "diffuse time=0.02 temp=900 nitrogen\nstructure outfile=early.str\ndiffuse time=0.1466666667 temp=900 nitrogen continue\n"))
DECKS["regrown 650 C cold"] = DECKS["regrown 650 C, film"].replace(WARM, "")
# 2D masked non-amorphizing implant (peak DAM ~0.45 * amorph_thr < loop.dmin): lateral mask edge must not trigger EOR loops
DECKS["masked nonam 1d"] = f"""option quiet
mode one.dim
method five.stream vertical grid.oxide=0.02
line x loc=0 spac=0.005 tag=t
line x loc=0.35 spac=0.01
line x loc=1.5 spac=0.05
line x loc=5.0 spac=0.5 tag=b
region silicon xlo=t xhi=b
boundary exposed xlo=t xhi=t
boundary backside xlo=b xhi=b
initialize orient=100 boron conc=1e16
source {FIVE_MOD}
deposit oxide thick=0.008 divisions=2
implant phosphorus dose=1.5e14 energy=40 pearson plus.n=1
structure outfile=start.str
diffuse time=1 temp=850 nitrogen
structure outfile=end.str
quit
"""
DECKS["masked nonam 2d"] = f"""option quiet
method five.stream vertical grid.oxide=0.02
line x loc=0 spac=0.05 tag=l
line x loc=0.3 spac=0.02
line x loc=0.6 spac=0.05 tag=r
line y loc=0 spac=0.005 tag=t
line y loc=0.35 spac=0.01
line y loc=1.5 spac=0.05
line y loc=5.0 spac=0.5 tag=b
region silicon xlo=l xhi=r ylo=t yhi=b
boundary exposed xlo=l xhi=r ylo=t yhi=t
boundary backside xlo=l xhi=r ylo=b yhi=b
initialize orient=100 boron conc=1e16
source {FIVE_MOD}
deposit oxide thick=0.008 divisions=2
deposit nitride thick=0.30 divisions=4
etch nitride right p1.x=0.3
implant phosphorus dose=1.5e14 energy=40 pearson plus.n=1
structure outfile=start.str
diffuse time=1 temp=850 nitrogen
structure outfile=end.str
quit
"""
DECKS["pair rc zero"] = f"""option quiet
mode one.dim
method five.stream vertical
line x loc=0 spac=0.005 tag=t
line x loc=0.5 spac=0.02
line x loc=3.0 spac=0.3 tag=b
region silicon xlo=t xhi=b
boundary exposed xlo=t xhi=t
boundary backside xlo=b xhi=b
initialize orient=100 boron conc=1e16
source {FIVE_MOD}
interst silicon phosphorus pair.rc=0
implant phosphorus dose=1e14 energy=40 pearson plus.n=1
diffuse time=1 temp=900 nitrogen
structure outfile=end.str
quit
"""



class Structure:
    """points, triangles and node values of a SUPREM structure file (um, cm-3)"""
    def __init__(self, path):
        self.at, self.regions, self.triangles, self.values, names = {}, {}, [], {}, []
        for line in open(path):
            p = line.split()
            if not p:
                continue
            if p[0] == "c":
                self.at[int(p[1])] = (float(p[2]), float(p[3]))
            elif p[0] == "r":
                self.regions[int(p[1])] = int(p[2])
            elif p[0] == "t":
                self.triangles.append((self.regions[int(p[2])], [int(q) for q in p[3:6]]))
            elif p[0] == "s":
                names = [int(q) for q in p[2:]]
            elif p[0] == "n":
                self.values[int(p[1]) + 1, int(p[2])] = dict(zip(names, map(float, p[3:])))

    def integral(self, material, species=None):
        """area (um2), or dose per length (um2 cm-3) of a species; material None: all"""
        total = 0.0
        for m, t in self.triangles:
            if material not in (None, m):
                continue
            (x0, y0), (x1, y1), (x2, y2) = (self.at[q] for q in t)
            area = abs((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)) / 2
            total += area * (1 if species is None else sum(self.values[q, m][species] for q in t) / 3)
        return total

    def oxide(self, x):
        """oxide thickness (nm) on the vertical line x"""
        total = 0.0
        for m, t in self.triangles:
            p = [self.at[q] for q in t]
            if m != OXIDE or not min(q[0] for q in p) <= x < max(q[0] for q in p):
                continue
            cut = [a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]) for a, b in ((p[0], p[1]), (p[1], p[2]), (p[2], p[0]))
                   if min(a[0], b[0]) <= x < max(a[0], b[0])]
            total += max(cut) - min(cut)
        return 1e3 * total

    def oxide_1d(self):
        """1D structure (mode one.dim): total oxide thickness (nm)"""
        xs = [self.at[q][0] for (q, m) in self.values if m == OXIDE]
        return 1e3 * (max(xs) - min(xs)) if xs else 0.0

    def peak_1d(self, species):
        """1D structure (mode one.dim): peak concentration in silicon (cm-3)"""
        return max(v[species] for (q, m), v in self.values.items() if m == SILICON)

    def at_depth(self, species, x):
        """1D structure (mode one.dim): concentration in silicon x um below the surface"""
        p = sorted((self.at[q][0], v[species]) for (q, m), v in self.values.items() if m == SILICON)
        x += p[0][0]
        return next(c0 + (c1 - c0) * (x - x0) / (x1 - x0) for (x0, c0), (x1, c1) in zip(p, p[1:]) if x0 <= x <= x1)

    def spread(self, species, background):
        """1D structure (mode one.dim): variance of a buried profile above the background (um2)"""
        p = sorted((self.at[q][0], v[species] - background) for (q, m), v in self.values.items() if m == SILICON)
        m = [sum((x1 - x0) * (c0 * x0 ** n + c1 * x1 ** n) / 2 for (x0, c0), (x1, c1) in zip(p, p[1:])) for n in range(3)]
        return m[2] / m[0] - (m[1] / m[0]) ** 2

    def depth_1d(self, species, level):
        """1D structure (mode one.dim): deepest crossing of a concentration below the silicon surface (nm)"""
        p = sorted((self.at[q][0], v[species]) for (q, m), v in self.values.items() if m == SILICON)
        for (x0, c0), (x1, c1) in reversed(list(zip(p, p[1:]))):
            if c0 >= level > c1 > 0:
                return 1e3 * (x0 - p[0][0] + (x1 - x0) * math.log(c0 / level) / math.log(c0 / c1))
        return float("nan")

    def column(self, *species):
        """1D structure (mode one.dim): values of the species at the silicon nodes, from the surface down"""
        return [[v[s] for s in species] for _, v in sorted((self.at[q][0], v) for (q, m), v in self.values.items() if m == SILICON)]

    def depth(self, species, level):
        """deepest crossing of a concentration in silicon (um)"""
        p = sorted((self.at[q][1], v[species]) for (q, m), v in self.values.items() if m == SILICON)
        for (y0, c0), (y1, c1) in reversed(list(zip(p, p[1:]))):
            if c0 >= level > c1 > 0:
                return y0 + (y1 - y0) * math.log(c0 / level) / math.log(c0 / c1)
        return float("nan")

    def depth_at_x(self, x, species, level, tol=0.015):
        """2D structure: deepest crossing in silicon near column x (nm)"""
        p = sorted((self.at[q][1], v[species]) for (q, m), v in self.values.items() if m == SILICON and abs(self.at[q][0] - x) < tol)
        for (y0, c0), (y1, c1) in reversed(list(zip(p, p[1:]))):
            if c0 >= level > c1 > 0:
                return 1e3 * (y0 + (y1 - y0) * math.log(c0 / level) / math.log(c0 / c1))
        return float("nan")


def deal_grove(minutes, start):
    """wet growth on <100> at 1000 C with the coefficients of modelrc (nm)"""
    kt = 8.617e-5 * 1273.15
    b, a = 58.83 * math.exp(-1.057 / kt), 58.83 * math.exp(-1.057 / kt) / (0.595 * 2.95e6 * math.exp(-2.05 / kt))
    x = start * 1e-3
    return 1e3 * (math.sqrt(a * a / 4 + x * x + a * x + b * minutes) - a / 2)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, required=True)
    binary = parser.parse_args().binary.resolve()
    environment = dict(suprem_env(binary), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")      # several runs at once
    failures = []

    def check(ok, text):
        print(("ok    " if ok else "FAIL  ") + text)
        if not ok:
            failures.append(text)

    with tempfile.TemporaryDirectory(prefix="hollauer_") as work:
        def run(name):
            folder = Path(work) / name.replace(" ", "_")
            folder.mkdir()
            try:
                result = subprocess.run([str(binary)], input=DECKS[name], text=True, cwd=folder, env=dict(environment, SUPREM4_SOLVE_DIAG="1"), stdout=subprocess.PIPE,
                                        stderr=subprocess.STDOUT, timeout=60 if name.startswith("closed") else 300, errors="replace")
            except subprocess.TimeoutExpired:
                raise SystemExit(f"FAIL  {name}: does not finish")
            if result.returncode or not (folder / "end.str").exists():
                raise SystemExit(f"FAIL  {name}: exit {result.returncode}\n{result.stdout[-1500:]}")
            out = {p.stem: Structure(p) for p in folder.glob("*.str")}
            out["_log"] = result.stdout
            return out

        with ThreadPoolExecutor(5) as pool:
            order = sorted(DECKS, key=lambda name: (name != "gate eta", "eta" not in DECKS[name]))      # longest first
            r = dict(zip(order, pool.map(run, order)))

    for gas in ("nitrogen", "dryo2"):
        old, new = r[f"two.dim {gas}"]["end"], r[f"five.stream {gas}"]["end"]
        d0, d1 = old.depth(BORON, 1e16), new.depth(BORON, 1e16)
        check(abs(d1 / d0 - 1) < 0.02, f"five.stream, {gas}: boron depth at 1e16 {d1:.4f} um, two.dim {d0:.4f}")
        a, b = r[f"five.stream {gas}"]["start"].integral(None, BORON), new.integral(None, BORON)
        check(abs(b / a - 1) < 0.01, f"five.stream, {gas}: boron dose changes by {100 * (b / a - 1):+.2f} %")

    old, new = (r[f"closed {m}"]["end"] for m in ("two.dim", "five.stream"))
    worst = max(abs(new.at_depth(PHOSPHORUS, x) / old.at_depth(PHOSPHORUS, x) - 1) for x in (0.05, 0.3, 0.8, 1.5))
    check(worst < 0.02, f"five.stream, oxidation under closed nitride: well within {100 * worst:.1f} % of two.dim")

    flat, exact = r["flat"]["end"].oxide(-0.31), deal_grove(6, 20)
    check(abs(flat / exact - 1) < 0.02, f"eta, flat: {flat:.1f} nm, Deal-Grove {exact:.1f}")
    pressed = r["flat stress"]["end"].oxide(-0.31)
    check(abs(pressed / flat - 1) < 0.05, f"eta, flat with stress terms: {pressed:.1f} nm")
    free, stress, iso = (r[n]["end"] for n in ("locos", "locos stress", "locos iso"))
    line = [free.oxide(x) for x in (-0.31, 0.01, 0.06, 0.11, 0.51)]
    check(all(a > b for a, b in zip(line, line[1:])) and abs(line[-1] - 20) < 1, "eta, LOCOS: oxide " + " ".join(f"{v:.1f}" for v in line) + " nm from the open field to under the nitride")
    check(stress.oxide(0.06) - 20 < 0.6 * (free.oxide(0.06) - 20), f"eta, LOCOS: 60 nm under the mask {free.oxide(0.06):.1f} nm, with stress {stress.oxide(0.06):.1f}")
    check(iso.oxide(-0.31) < 0.6 * stress.oxide(-0.31), f"eta, LOCOS: open field {stress.oxide(-0.31):.1f} nm, with isotropic expansion {iso.oxide(-0.31):.1f}")

    lost = {m: r[f"gate {m}"]["start"].integral(POLY) - r[f"gate {m}"]["end"].integral(POLY) for m in ("eta", "compress")}
    check(abs(lost["eta"] / lost["compress"] - 1) < 0.08, f"poly gate: consumes {lost['eta']:.5f} um2, compress {lost['compress']:.5f}")
    a, b = (r["gate eta"][s].integral(None, PHOSPHORUS) for s in ("start", "end"))
    check(abs(b / a - 1) < 0.015, f"poly gate: phosphorus changes by {100 * (b / a - 1):+.2f} %")

    s = r["switch"]
    a, b, c = (s[n].integral(None, BORON) for n in ("start", "middle", "end"))
    check(max(abs(b / a - 1), abs(c / a - 1)) < 0.01, f"five.stream + eta, then two.dim + vertical: boron {100 * (b / a - 1):+.2f} %, {100 * (c / a - 1):+.2f} %")
    check(s["end"].oxide(-0.31) > s["middle"].oxide(-0.31) + 10, f"oxide grows on after the switch: {s['middle'].oxide(-0.31):.1f} -> {s['end'].oxide(-0.31):.1f} nm")

    for name in ("sper act", "sper act, no damage"):
        p0, p1 = (r[name][n].peak_1d(PHOSPHORUS) for n in ("start", "end"))
        check(p1 <= 1.01 * p0, f"five.stream, SPER + act.tau + PV pair.E=1.2 ({name}): converges cleanly, peak P {p1:.2e} <= start {p0:.2e} cm-3")

    ei_ox = r["eta inert"]["end"].oxide(0.0)
    ei_stale = "started again" in r["eta inert"]["_log"]
    check(abs(ei_ox / exact - 1) < 0.04 and not ei_stale,
          f"eta, weto2 -> nitrogen continue -> weto2 continue: {ei_ox:.1f} nm (Deal-Grove {exact:.1f}), stale_reset={ei_stale}")

    e1_mid, e1_end = r["etch 1d"]["mid"].oxide_1d(), r["etch 1d"]["end"].oxide_1d()
    check(abs(e1_mid - 16.0) < 0.2 and abs(e1_end - 4.0) < 0.2,
          f"1D dry etch across stacked oxides: {e1_mid:.2f} nm (expect 16.0), then {e1_end:.2f} nm (expect 4.0)")

    for m in ("two.dim", "fermi", "five.stream"):
        a, b = (r[f"regrown {m}"][n] for n in ("start", "end"))
        rows = [(damage, before, after[0]) for (damage, before), after in zip(a.column(DAMAGE, STORED), b.column(STORED))]
        layer, below = ([q for q in rows if (q[0] >= AMORPHOUS) == inside and q[1] > 1e15] for inside in (True, False))
        kept = lambda part: sum(q[2] for q in part) / sum(q[1] for q in part)
        want = 0 if m == "five.stream" else 1
        check(len(layer) > 10 and len(below) > 10 and abs(kept(layer) - want) < 1e-6 and abs(kept(below) - 1) < 1e-6,
              f"{m}: stored interstitials left after regrowth: amorphized layer {100 * kept(layer):.0f} %, below it {100 * kept(below):.0f} %")

    light, heavy = (r[f"barrier 0.7 {name}"]["end"].at_depth(PHOSPHORUS, 0.16) / r[f"barrier 0 {name}"]["end"].at_depth(PHOSPHORUS, 0.16) - 1
                    for name in ("light", "n+"))
    check(light > 0.2 and abs(heavy) < 0.05,
          f"five.stream, pair.bar=0.7: phosphorus tail at 0.16 um {100 * light:+.1f} % in lightly doped silicon, {100 * heavy:+.1f} % in n+")

    nsd_s, nsd_e = r["five_mod nsd"]["start"], r["five_mod nsd"]["end"]
    psd_s, psd_e = r["five_mod psd"]["start"], r["five_mod psd"]["end"]
    psd_nt = r["five_mod psd no_tau"]["end"]
    check(nsd_e.peak_1d(PCL) > 5e19 and nsd_e.peak_1d(STORED) < 1.05 * nsd_s.peak_1d(STORED)
          and 1.2e20 <= nsd_e.peak_1d(P_ACT) <= 2.6e20,
          f"five_stream.mod N+ S/D (plus.n=1): PCL peak {nsd_e.peak_1d(PCL):.2e}, active P peak {nsd_e.peak_1d(P_ACT):.2e}, max I311 {nsd_e.peak_1d(STORED):.2e}")
    check(psd_e.peak_1d(BCL) > 5e19 and psd_e.peak_1d(STORED) <= 1.01 * psd_s.peak_1d(STORED)
          and 9e19 <= psd_e.peak_1d(B_ACT) <= 2.0e20,
          f"five_stream.mod P+ S/D (plus.n=1): BCL peak {psd_e.peak_1d(BCL):.2e}, active B peak {psd_e.peak_1d(B_ACT):.2e}, max I311 {psd_e.peak_1d(STORED):.2e}")
    check(psd_e.peak_1d(B_ACT) > 1.3 * psd_nt.peak_1d(B_ACT),
          f"five.stream simultaneous BIC dissolution (cl.tau): active B peak {psd_e.peak_1d(B_ACT):.2e} vs cl.tau=0 {psd_nt.peak_1d(B_ACT):.2e}")

    for (temp, gas), t in OED.items():
        gain = {}
        for m in ("two.dim", "five.stream"):
            grown = [r[f"marker {m} {temp} {t} {g}"]["end"].spread(BORON, 1e14) - r[f"marker {m} {temp} {t} {g}"]["start"].spread(BORON, 1e14)
                     for g in (gas, "nitrogen")]
            gain[m] = grown[0] / grown[1]
        check(abs(gain["five.stream"] / gain["two.dim"] - 1) < 0.2,
              f"five_stream.mod, {temp} C {gas}: boron marker diffuses x{gain['five.stream']:.2f} of inert, two.dim x{gain['two.dim']:.2f}")

    g_def = [(r[f"marker modelrc five.stream 850 120 {g}"]["end"].spread(BORON, 1e14)
              - r[f"marker modelrc five.stream 850 120 {g}"]["start"].spread(BORON, 1e14)) for g in ("dryo2", "nitrogen")]
    g_td = [(r[f"marker two.dim 850 120 {g}"]["end"].spread(BORON, 1e14)
             - r[f"marker two.dim 850 120 {g}"]["start"].spread(BORON, 1e14)) for g in ("dryo2", "nitrogen")]
    check(abs((g_def[0] / g_def[1]) / (g_td[0] / g_td[1]) - 1) < 0.05,
          f"five.stream (default modelrc), 850 C dryo2: x{g_def[0]/g_def[1]:.2f} of inert, two.dim x{g_td[0]/g_td[1]:.2f}")

    fine, coarse = (r[f"traps {h}"]["end"].column(PHOSPHORUS, TRAPPED) for h in (0.002, 0.008))
    check(min(q[0][0] / q[1][0] for q in (fine, coarse)) > 0.85 and abs(fine[0][1] / coarse[0][1] - 1) < 0.05,
          f"five_stream.mod, interface traps: first node / next node {fine[0][0] / fine[1][0]:.2f} (2 nm mesh), {coarse[0][0] / coarse[1][0]:.2f} (8 nm); "
          f"trapped {fine[0][1]:.2e}, {coarse[0][1]:.2e} cm-2")

    fine, coarse = (r[name]["end"].depth_1d(PHOSPHORUS, 1e18) for name in ("five_mod nsd", "five_mod nsd coarse"))
    check(abs(fine - coarse) < 5, f"five_stream.mod N+ S/D: 1e18 at {fine:.1f} nm on a 4 nm mesh, {coarse:.1f} nm on 6 nm")

    d1_nm = r["masked nonam 1d"]["end"].depth_1d(PHOSPHORUS, 1e18)
    d2_nm = r["masked nonam 2d"]["end"].depth_at_x(0.55, PHOSPHORUS, 1e18)
    dam_pk = r["masked nonam 2d"]["start"].peak_1d(DAMAGE)
    check(0.25 * AMORPHOUS < dam_pk < 0.7 * AMORPHOUS and abs(d2_nm - d1_nm) < 5,
          f"five.stream, 2D masked non-amorphizing implant (peak DAM {dam_pk:.2e}): 2D 1e18 {d2_nm:.1f} nm vs 1D {d1_nm:.1f} nm")

    direct, low, cold = (r[name]["early"].at_depth(VACANCY, 0.04) for name in ("regrown film", "regrown 650 C, film", "regrown 650 C cold"))
    check(abs(low / direct - 1) < 0.1 and abs(cold / direct - 1) < 0.1,
          f"five.stream, regrown at 650 C, then a film and an implant: vacancies {low:.2e} (warm), {cold:.2e} (cold) vs {direct:.2e} cm-3")

    check(math.isfinite(r["pair rc zero"]["end"].peak_1d(PHOSPHORUS)) and r["pair rc zero"]["end"].peak_1d(PHOSPHORUS) > 1e18,
          f"five.stream, pair.rc=0: finishes cleanly, peak P {r['pair rc zero']['end'].peak_1d(PHOSPHORUS):.2e} cm-3")

    steps = r["pairs at the floor"]["_log"].count("\nSolving")
    check(steps < 150, f"five_stream.mod, wet oxidation above silicon without phosphorus: finished in {steps} steps")

    endless = [int(n) for n in re.findall(r"\[solve-diag\] rejected stage=\w+ iterations=(\d+)", r["n+ strip"]["_log"]) if int(n) > 10]
    check(len(endless) <= 3, f"five_stream.mod, n+ strip: {len(endless)} solves given up after more than 10 iterations")

    print("FAILED: %d" % len(failures) if failures else "all checks pass")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
