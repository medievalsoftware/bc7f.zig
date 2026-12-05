#!/usr/bin/env bash
# Benchmarks the Zig port against the upstream C++ bc7f encoder on the Kodak images.
# Usage: tools/bench/run.sh <path-to-basis_universal-checkout> [reps]
# Set NATIVE=1 to compile all encoders for the host CPU instead of baseline x86-64.
set -euo pipefail

BASISU=$(realpath "${1:?usage: run.sh <basis_universal checkout> [reps]}")
REPS=${2:-5}
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
OUT=${OUT:-$(mktemp -d)}
mkdir -p "$OUT"
echo "work dir: $OUT"
cd "$OUT"

# With FMA available, GCC and clang fuse multiply-add by default. That changes the output.
# Zig does not fuse, so turn fusion off to compare the same arithmetic.
if [[ ${NATIVE:-0} == 1 ]]; then
    CPU_CXX="-march=native -ffp-contract=off"; CPU_ZIG=native
else
    CPU_CXX=; CPU_ZIG=baseline
fi

# The C++ flags follow the upstream CMake release build (-O2, SSE4.1 path off).
SRCS=("$HERE/bench.cpp" "$BASISU/transcoder/basisu_transcoder.cpp" "$BASISU/encoder/pvpngreader.cpp")
printf '#include "encoder/basisu_miniz.h"\n' > miniz_impl.cpp
build_cpp() { # <name> <c compiler> <c++ compiler> [extra flags]
    local name=$1 cc=$2 cxx=$3; shift 3
    $cxx -O2 -std=c++17 -w $CPU_CXX "$@" -I "$BASISU" -c miniz_impl.cpp -o "miniz_$name.o"
    $cc -O2 -w $CPU_CXX "$@" -c "$BASISU/zstd/zstddeclib.c" -o "zstd_$name.o"
    $cxx -O2 -std=c++17 -w $CPU_CXX "$@" -I "$BASISU" -o "bench_$name" "${SRCS[@]}" "miniz_$name.o" "zstd_$name.o"
}
build_cpp gcc gcc g++
# Zig's clang uses the same LLVM version as the Zig compiler.
build_cpp clang "zig cc" "zig c++" -target x86_64-linux-gnu

# Explicit target: avoids native OS detection, which fails on some WSL kernels.
zig build-exe -target x86_64-linux -mcpu=$CPU_ZIG -OReleaseFast --dep bc7f -Mroot="$HERE/bench.zig" \
    -Mbc7f="$ROOT/src/root.zig" -femit-bin=zbench

FLAGS=$(./zbench flags)
KODAK=$(ls "$BASISU"/test_files/kodim*.png)
./bench_gcc gen kodak.bin - $KODAK
./bench_gcc gen kodak_alpha.bin "$BASISU/test_files/alpha0.png" $KODAK

for set in kodak kodak_alpha; do
    for c in gcc clang; do ./bench_$c run $set.bin ref_$c.bin "$REPS" $FLAGS > time_$c.txt; done
    cmp -s ref_gcc.bin ref_clang.bin || { echo "g++ and clang outputs differ" >&2; exit 1; }
    echo; echo "## $set"
    ./zbench $set.bin "$REPS" ref_gcc.bin g++=time_gcc.txt clang=time_clang.txt
done
