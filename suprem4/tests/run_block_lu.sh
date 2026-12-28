#!/bin/sh
# Both sets of kernels: those of this processor, and those for one without AVX2.
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT HUP INT TERM
for kernels in "" "-D__builtin_cpu_supports(x)=0"; do
    "${CC:-gcc}" -std=gnu89 -O2 -g -fsanitize=address,undefined -fno-pie -no-pie ${kernels:+"$kernels"} \
     -I "$root/src/include" "$root/tests/block_lu.c" "$root/src/math/block_lu.c" -lm -o "$work/test"
    "$work/test"
done
