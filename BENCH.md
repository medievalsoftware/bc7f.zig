# Benchmark results

These results compare the Zig port with the upstream C++ bc7f encoder. To reproduce them, see
[How to run](#how-to-run).

## Setup

| item | value |
|---|---|
| CPU | Intel Core i5-12600K |
| OS | Linux 6.18.33.2 (WSL2) |
| Zig | 0.18.0-dev.1635+632311d2b, `-OReleaseFast` |
| g++ | 13.3.0, `-O2` (the upstream CMake release flags) |
| clang | 23.1.6 through `zig c++`, `-O2` |
| upstream | basis_universal commit `3cfae2e`, scalar path (`BASISU_BC7F_USE_SSE41` is 0 upstream) |
| date | 2026-12-05 |

- Input: the 24 Kodak images from `basis_universal/test_files`, 589,824 blocks (9.44 Mpix).
- `kodak` is opaque. `kodak_alpha` has the alpha channel of `alpha0.png` tiled over the images.
- Each encoder runs on one thread. Each time is the best of 5 runs after 1 warm-up run.
- "Zig / g++" is the Zig speed divided by the g++ speed. A value above 1.00x means Zig is faster.
- "match" means that the Zig output is identical to the upstream output. The g++ and clang
  outputs are also identical to each other. Thus the PSNR columns apply to all three builds.
- PSNR is computed over all pixels: RGB over 3 channels, A over the alpha channel.

Run-to-run variation was about 5%. These are results from one machine. Treat differences
smaller than about 5% as noise.

## Baseline x86-64

No `-march` or `-mcpu` option. This is the default build for most users.

### kodak

| preset | RGB PSNR | A PSNR | Zig Mpix/s | g++ Mpix/s | Zig / g++ | clang Mpix/s | Zig / clang | match |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| default_fastest | 41.44 | inf | 120.3 | 125.0 | 0.96x | 140.7 | 0.85x | yes |
| default_faster | 41.44 | inf | 120.8 | 126.0 | 0.96x | 138.4 | 0.87x | yes |
| default_fast | 42.68 | inf | 76.9 | 79.5 | 0.97x | 89.2 | 0.86x | yes |
| default | 43.46 | 52.35 | 43.6 | 41.7 | 1.04x | 47.8 | 0.91x | yes |
| default_partially_analytical | 43.77 | 53.68 | 21.5 | 25.9 | 0.83x | 28.2 | 0.76x | yes |
| default_non_analytical | 44.17 | 56.51 | 5.9 | 6.9 | 0.85x | 7.5 | 0.78x | yes |

### kodak_alpha

| preset | RGB PSNR | A PSNR | Zig Mpix/s | g++ Mpix/s | Zig / g++ | clang Mpix/s | Zig / clang | match |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| default_fastest | 38.37 | 39.89 | 67.6 | 71.4 | 0.95x | 71.0 | 0.95x | yes |
| default_faster | 41.16 | 47.69 | 47.1 | 51.6 | 0.91x | 52.6 | 0.90x | yes |
| default_fast | 41.81 | 47.57 | 38.9 | 41.0 | 0.95x | 43.3 | 0.90x | yes |
| default | 41.98 | 48.32 | 34.8 | 35.6 | 0.98x | 37.9 | 0.92x | yes |
| default_partially_analytical | 42.20 | 48.11 | 16.2 | 18.6 | 0.87x | 20.0 | 0.81x | yes |
| default_non_analytical | 42.26 | 48.02 | 10.9 | 11.9 | 0.92x | 13.2 | 0.83x | yes |

## Host CPU (`NATIVE=1`)

C++: `-march=native -ffp-contract=off`. Zig: `-mcpu=native`.

### kodak

| preset | RGB PSNR | A PSNR | Zig Mpix/s | g++ Mpix/s | Zig / g++ | clang Mpix/s | Zig / clang | match |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| default_fastest | 41.44 | inf | 146.3 | 125.6 | 1.16x | 162.9 | 0.90x | yes |
| default_faster | 41.44 | inf | 146.2 | 129.5 | 1.13x | 169.6 | 0.86x | yes |
| default_fast | 42.68 | inf | 100.7 | 84.1 | 1.20x | 109.0 | 0.92x | yes |
| default | 43.46 | 52.35 | 54.0 | 47.0 | 1.15x | 57.7 | 0.94x | yes |
| default_partially_analytical | 43.77 | 53.68 | 28.4 | 28.2 | 1.00x | 36.0 | 0.79x | yes |
| default_non_analytical | 44.17 | 56.51 | 8.9 | 8.4 | 1.05x | 9.5 | 0.93x | yes |

### kodak_alpha

| preset | RGB PSNR | A PSNR | Zig Mpix/s | g++ Mpix/s | Zig / g++ | clang Mpix/s | Zig / clang | match |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| default_fastest | 38.37 | 39.89 | 86.4 | 68.6 | 1.26x | 102.9 | 0.84x | yes |
| default_faster | 41.16 | 47.69 | 59.3 | 52.2 | 1.14x | 75.9 | 0.78x | yes |
| default_fast | 41.81 | 47.57 | 46.5 | 41.9 | 1.11x | 62.2 | 0.75x | yes |
| default | 41.98 | 48.32 | 43.1 | 37.0 | 1.16x | 53.3 | 0.81x | yes |
| default_partially_analytical | 42.20 | 48.11 | 20.8 | 19.1 | 1.09x | 26.8 | 0.78x | yes |
| default_non_analytical | 42.26 | 48.02 | 14.6 | 12.8 | 1.14x | 17.4 | 0.84x | yes |

## Notes

- With `-march=native`, GCC and clang fuse multiply and add into FMA instructions by default.
  This changed 32 output bytes on `kodak`. `NATIVE=1` adds `-ffp-contract=off`, so all builds
  compute the same result. Zig does not fuse unless the code asks for it, so the Zig output
  does not change with the CPU target.
- With `default` and the slower presets, the A PSNR on opaque `kodak` is not infinite. Mode 6
  p-bit optimization (`pbit_opt_mode6`) can decode opaque alpha as 254. Upstream has the same
  behavior. Turn off `pbit_opt_mode6` if opaque alpha must stay 255.
- The largest gap to clang is with `default_partially_analytical`. The cause is not known yet.

## How to run

```sh
tools/bench/run.sh /path/to/basis_universal [reps]
NATIVE=1 tools/bench/run.sh /path/to/basis_universal
```

The script needs `gcc`, `g++`, `zig`, and an x86-64 host. It prints the tables above. It
exits with an error if an output does not match.
