# zig-bc7fenc

A pure Zig port of **bc7f**, the analytical real-time BC7 encoder from
[Basis Universal](https://github.com/BinomialLLC/basis_universal). For a description of the
algorithm, see the
[bc7f section of the wiki](https://github.com/BinomialLLC/basis_universal/wiki/Transcoder-Internals-Analytical-Real-Time-Encoders-and-Transcoders#bc7f).

bc7f does not search. It uses block statistics (covariance, channel variances, and channel-pair
correlation) to predict the error of each BC7 mode family. Then it encodes the predicted best
configuration. All 8 BC7 modes, all dual-plane channels, both mode 4 index layouts, and all
partition patterns are available.

The output is bit-exact with the upstream C++ encoder (commit `3cfae2e`) for all flag
combinations that were tested. See [Verification](#verification).

> [!NOTE]
> **AI disclosure.** The C++ to Zig translation was done with AI assistance
> ([Claude Code](https://claude.com/claude-code), Anthropic). The table generation, tests, and
> reference comparison tool were also written with AI assistance. Correctness is checked by the
> bit-exact comparison with the upstream encoder, not only by review.

## Installation

Requires Zig `0.18.0-dev.1629` or later.

Add the dependency to your `build.zig.zon`:

```sh
zig fetch --save git+https://github.com/medievalsoftware/zig-bc7fenc#main
```

Then import the module in your `build.zig`:

```zig
const bc7f = b.dependency("bc7f", .{ .target = target, .optimize = optimize });
exe.root_module.addImport("bc7f", bc7f.module("bc7f"));
```

## Usage

```zig
const bc7 = @import("bc7f");

// One 4x4 block, row-major RGBA8.
const pixels: bc7.Pixels = ...;
const block: bc7.Block = bc7.encodeBlock(&pixels, bc7.Flags.default);

// A full RGBA8 image. Edge blocks repeat the last row and column.
bc7.encodeImage(rgba, width, height, out_blocks, bc7.Flags.default);
```

The lower-level functions are `packAuto`, `packRgb`, `packRgbAnalytical`,
`packRgbPartialAnalytical`, `packRgbaAnalytical`, and `packRgbaPartialAnalytical`. The partially
analytical functions return the block SSE. `decode` and `calcSse` are also available.

### Flag presets

| Preset | Description |
| --- | --- |
| `default_fastest` | Mode 6 only. Weak on alpha. |
| `default_faster` | Mode 6 with p-bits for RGB. Modes 4, 5 and 6 for RGBA. |
| `default_fast` | Adds 2-subset modes (1, 3, 7). |
| `default` | All modes and p-bit optimization. Recommended. |
| `default_partially_analytical` | Measures the real SSE of candidates on complex blocks. Slower, higher quality. |
| `default_non_analytical` | Brute force over the mode pairs. Very slow. |

The individual flags in `Flags` have the same values as `bc7f::cPackBC7Flag*` upstream.

## Build and test

```sh
zig build test
```

On WSL kernels with version strings such as `6.18.33.2-microsoft-standard-WSL2`, this Zig dev
build cannot detect the native OS version. The build runner then fails on the warning. To prevent
this, set the target:

```sh
zig build test -Dtarget=x86_64-linux
```

## Verification

`tools/refcheck/run.sh` builds the upstream C++ encoder and makes a corpus of about 2.87M blocks:

- all PNG test images in the upstream repository, opaque and with 3 kinds of synthetic alpha
- 400K synthetic edge-case blocks

Then it encodes the corpus with 12 flag presets in C++ and in Zig and compares each output block
and SSE value.

```sh
tools/refcheck/run.sh /path/to/basis_universal
```

The tool needs `g++`, `gcc`, and an x86-64 host. The C++ side uses the upstream scalar code path
(`BASISU_BC7F_USE_SSE41` is 0 upstream).

## Benchmark

On baseline x86-64, the Zig port runs at 0.83x to 1.04x the speed of the upstream g++ build and
0.76x to 0.91x the speed of the upstream clang build. The output is identical, so the quality is
the same. For the full results, the setup, and the steps to reproduce them, see
[BENCH.md](BENCH.md).

## Why a port and not bindings

Basis Universal is a C++ library, and a Zig project can bind to it through a small C wrapper.
We wrote a port for these reasons:

- **No C++ toolchain or runtime.** The port is plain Zig. It builds for every Zig target,
  including WebAssembly and freestanding targets, and it does not link libc++.
- **Small scope.** bc7f is a part of `basisu_transcoder.cpp`, which also contains all of the
  Basis Universal transcoders. Bindings must compile that file, or configure it to remove parts.
- **Output that does not change with build flags.** The upstream output changes when the C++
  compiler fuses multiply and add (for example, GCC or clang with `-march=native`). The Zig
  output is the same for all CPU targets.

The costs:

- **Speed.** The upstream encoder built with clang is 10% to 25% faster. See [BENCH.md](BENCH.md).
- **Synchronization with upstream.** A change to bc7f upstream must be ported by hand.
  `tools/refcheck` finds differences, but it does not fix them.

If you also need the Basis Universal transcoder, for example to read `.basis` files or KTX2
files with ETC1S or UASTC data, you must link the upstream library. In that case, use the bc7f
encoder in the same library. You do not need this package.

## Differences from upstream

- Only the BC7 encoder is ported. The SSE4.1 paths (disabled upstream) and the BC7-to-ASTC
  functions (`fast_pack_astc`) are not.
- No `init()` call is necessary. The tables are generated at compile time or stored in
  `src/tables.zig`.
- In Debug and ReleaseSafe builds, the encoder checks each reported SSE against a full decode.

## License

Apache-2.0, the same as Basis Universal. See `LICENSE` and `NOTICE`.
