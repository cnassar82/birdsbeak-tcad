#!/usr/bin/env python3
"""The binary mesh hand-over between SUPREM and the geometry core (mesh/ig2_meshio.c, read_core_mesh).

  1. a binary file gives the same structure as the text file with the same records, also with flip.y;
  2. a damaged one (a species number that does not exist, a file cut short) is refused with a message and an error
     exit: no crash, no structure written.
"""
import argparse
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from suprem_env import suprem_env

MESH = """option quiet
line x loc=0 spac=0.1 tag=l
line x loc=0.5 spac=0.1 tag=r
line y loc=0 spac=0.02 tag=t
line y loc=0.5 spac=0.1 tag=b
region silicon xlo=l xhi=r ylo=t yhi=b
boundary exposed xlo=l xhi=r ylo=t yhi=t
boundary backside xlo=l xhi=r ylo=b yhi=b
initialize orient=100 boron conc=1e15
deposit oxide thick=0.02 divisions=2
etch oxide left p1.x=0.25
implant phosphorus dose=1e13 energy=30 pearson
structure outfile=mesh.str
quit
"""


def to_binary(text):
    """(the file as binary numbers, offset of its species numbers); the layout is that of ig2_write_core()"""
    rec, trailer = {}, []
    for line in text.splitlines():
        if "I" in rec:                          # what follows the implant flags (process surface) is kept as text
            trailer.append(line)
        else:
            rec.setdefault(line[0], []).append(line.split()[1:])
    ints = lambda rows: [int(v) for r in rows for v in r]
    pack = lambda kind, values: struct.pack(f"={len(values)}{kind}", *values)
    version = text.splitlines()[0][2:].encode()
    tail = "".join(l + "\n" for l in trailer).encode()
    species = ints(rec["s"])[1:]
    header = [*ints(rec["D"]), len(rec["c"]), len(rec["r"]), len(rec["t"]), len(species), len(rec["n"]),
              int(rec["M"][0][0]), len(version), len(tail)]
    out = b"S4MESH1\0" + pack("i", header) + pack("d", [float(rec["M"][0][1])]) + version
    out += pack("d", [float(v) for r in rec["c"] for v in r[1:3]]) + pack("i", ints(r[1:2] for r in rec["r"]))
    out += pack("i", ints(r[1:10] for r in rec["t"]))
    at = len(out)
    out += pack("i", species) + pack("i", ints(r[:2] for r in rec["n"]))
    out += pack("d", [float(v) for r in rec["n"] for v in r[2:]]) + pack("i", ints(rec["I"])[1:]) + tail
    return out, at


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    binary = parser.parse_args().binary.resolve()
    env = suprem_env(binary)
    with tempfile.TemporaryDirectory(prefix="suprem4_mesh_handover_") as folder:
        work = Path(folder)

        def suprem(deck):
            return subprocess.run([str(binary)], input=deck, text=True, cwd=work, env=env, errors="replace",
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)

        def reload(name, flip=""):
            """the structure SUPREM writes after reading this file, None if it writes none; and the run"""
            out = work / "out.str"
            out.unlink(missing_ok=True)
            run = suprem(f"option quiet\nstructure infile={name}{flip}\nstructure outfile=out.str\nquit\n")
            return (out.read_bytes() if out.exists() else None), run

        run = suprem(MESH)
        assert run.returncode == 0 and (work / "mesh.str").exists(), run.stdout
        raw, species = to_binary((work / "mesh.str").read_text())
        (work / "mesh.bin").write_bytes(raw)

        seen = []
        for flip in ("", " flip.y"):
            (text, run_text), (binary_out, run_binary) = reload("mesh.str", flip), reload("mesh.bin", flip)
            assert run_text.returncode == 0 and text, run_text.stdout
            assert run_binary.returncode == 0 and binary_out, run_binary.stdout
            assert binary_out == text, f"binary and text hand-over give different structures{flip}"
            seen.append(text)
        assert seen[0] != seen[1], "flip.y did nothing"

        def patched(number):
            return raw[:species] + struct.pack("=i", number) + raw[species + 4:]

        for what, data in {"species 10000": patched(10000), "species -7": patched(-7), "cut short": raw[:species + 2]}.items():
            (work / "bad.bin").write_bytes(data)
            out, run = reload("bad.bin")
            assert run.returncode > 0, f"{what}: exit {run.returncode}\n{run.stdout}"      # below 0: a signal
            assert "not usable" in run.stdout, f"{what}: no message\n{run.stdout}"
            assert out is None, f"{what}: a structure was written"
    print("PASS: the binary mesh hand-over equals the text, also flipped, and damaged files are refused")


if __name__ == "__main__":
    main()
