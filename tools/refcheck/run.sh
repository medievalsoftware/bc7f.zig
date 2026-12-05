#!/usr/bin/env bash
# Compares the Zig port with the upstream C++ bc7f encoder, block by block.
# Usage: tools/refcheck/run.sh <path-to-basis_universal-checkout>
set -euo pipefail

BASISU=$(realpath "${1:?usage: run.sh <basis_universal checkout>}")
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
OUT=${OUT:-$(mktemp -d)}
mkdir -p "$OUT"
echo "work dir: $OUT"

cd "$OUT"
printf '#include "encoder/basisu_miniz.h"\n' > miniz_impl.cpp
g++ -O2 -std=c++17 -w -I "$BASISU" -c miniz_impl.cpp -o miniz_impl.o
gcc -O2 -w -c "$BASISU/zstd/zstddeclib.c" -o zstd.o
g++ -O2 -std=c++17 -w -I "$BASISU" -o ref "$HERE/ref.cpp" \
    "$BASISU/transcoder/basisu_transcoder.cpp" "$BASISU/encoder/pvpngreader.cpp" miniz_impl.o zstd.o

# Explicit target: avoids native OS detection, which fails on some WSL kernels.
zig build-exe -target x86_64-linux -OReleaseSafe --dep bc7f -Mroot="$HERE/diff.zig" \
    -Mbc7f="$ROOT/src/root.zig" -femit-bin=zdiff

./ref gen blocks.bin $(ls "$BASISU"/test_files/*.png | grep -v _1x1)
./ref enc blocks.bin ref_out.bin $(./zdiff flags)
./zdiff blocks.bin ref_out.bin
