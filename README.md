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

## Installation

Requires Zig `0.18.0-dev.1452` or later.

This repository is private. The Zig package fetcher does not send credentials, so
`zig fetch` cannot download it. Use a git submodule and a path dependency:

```sh
git submodule add git@github.com:medievalsoftware/zig-bc7fenc.git deps/zig-bc7fenc
```

In your `build.zig.zon`:

```zig
.dependencies = .{
    .bc7f = .{ .path = "deps/zig-bc7fenc" },
},
```

If the repository becomes public, `zig fetch` works instead of the submodule:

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

## Differences from upstream

- Only the BC7 encoder is ported. The SSE4.1 paths (disabled upstream) and the BC7-to-ASTC
  functions (`fast_pack_astc`) are not.
- No `init()` call is necessary. The tables are generated at compile time or stored in
  `src/tables.zig`.
- In Debug and ReleaseSafe builds, the encoder checks each reported SSE against a full decode.

## License

Apache-2.0, the same as Basis Universal. See `LICENSE` and `NOTICE`.
