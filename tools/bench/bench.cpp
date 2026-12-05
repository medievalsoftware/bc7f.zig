// Benchmark harness for the upstream C++ bc7f encoder.
//   bench gen <out.bin> <alpha.png|-> <png...>   Write the 4x4 blocks of each image.
//                                                 With alpha.png, its alpha is tiled over the images.
//   bench run <blocks.bin> <out.bin> <reps> <flags...>
//                                                 Encode all blocks once per rep for each flag set.
//                                                 Print "<flags> <best ns per block>" lines and
//                                                 write the blocks of the last rep to out.bin.
#include "transcoder/basisu_transcoder.h"
#include "transcoder/basisu_transcoder_internal.h"
#include "encoder/pvpngreader.h"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace basist;

static std::vector<uint8_t> read_file(const char* p) {
  std::vector<uint8_t> d; FILE* f = fopen(p, "rb"); if (!f) return d;
  fseek(f, 0, SEEK_END); long n = ftell(f); fseek(f, 0, SEEK_SET); d.resize(n);
  if (fread(d.data(), 1, n, f) != (size_t)n) d.clear(); fclose(f); return d;
}

static uint8_t* load(const char* path, uint32_t& w, uint32_t& h) {
  std::vector<uint8_t> f = read_file(path);
  uint32_t nc; void* img = pv_png::load_png(f.data(), f.size(), 4, w, h, nc);
  if (!img) { fprintf(stderr, "cannot load %s\n", path); exit(1); }
  return (uint8_t*)img;
}

int main(int argc, char** argv) {
  if (argc >= 4 && !strcmp(argv[1], "gen")) {
    uint32_t aw = 0, ah = 0; uint8_t* alpha = nullptr;
    if (strcmp(argv[3], "-")) alpha = load(argv[3], aw, ah);
    std::vector<uint8_t> out;
    for (int i = 4; i < argc; i++) {
      uint32_t w, h; uint8_t* img = load(argv[i], w, h);
      for (uint32_t by = 0; by + 4 <= h; by += 4)
        for (uint32_t bx = 0; bx + 4 <= w; bx += 4)
          for (int y = 0; y < 4; y++) for (int x = 0; x < 4; x++) {
            uint8_t px[4]; memcpy(px, img + ((by + y) * w + bx + x) * 4, 4);
            if (alpha) px[3] = alpha[(((by + y) % ah) * aw + (bx + x) % aw) * 4 + 3];
            out.insert(out.end(), px, px + 4);
          }
      free(img);
    }
    free(alpha);
    FILE* f = fopen(argv[2], "wb"); fwrite(out.data(), 1, out.size(), f); fclose(f);
    return 0;
  }
  if (argc >= 6 && !strcmp(argv[1], "run")) {
    basisu_transcoder_init();
    std::vector<uint8_t> blocks = read_file(argv[2]);
    size_t n = blocks.size() / 64;
    int reps = atoi(argv[4]);
    std::vector<uint8_t> res(n * 16);
    FILE* f = fopen(argv[3], "wb");
    for (int a = 5; a < argc; a++) {
      uint32_t flags = (uint32_t)strtoul(argv[a], nullptr, 0);
      double best = 1e30;
      for (int r = 0; r <= reps; r++) { // rep 0 is a warm-up
        auto t0 = std::chrono::steady_clock::now();
        for (size_t i = 0; i < n; i++)
          bc7f::fast_pack_bc7_auto_rgba(&res[i * 16], (const color_rgba*)&blocks[i * 64], flags);
        double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
        if (r > 0 && ns < best) best = ns;
      }
      printf("%u %.3f\n", flags, best / (double)n);
      fwrite(res.data(), 1, res.size(), f);
    }
    fclose(f);
    return 0;
  }
  fprintf(stderr, "usage: bench gen <out.bin> <alpha.png|-> <png...> | bench run <blocks.bin> <out.bin> <reps> <flags...>\n");
  return 1;
}
