// Reference harness: builds a block corpus and encodes it with upstream bc7f.
#include "transcoder/basisu_transcoder.h"
#include "transcoder/basisu_transcoder_internal.h"
#include "encoder/pvpngreader.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>

using namespace basist;

static uint32_t g_s = 0x12345678;
static uint32_t rnd() { g_s ^= g_s << 13; g_s ^= g_s >> 17; g_s ^= g_s << 5; return g_s; }
static int clampi(int v) { return v < 0 ? 0 : (v > 255 ? 255 : v); }

typedef std::vector<uint8_t> Blk; // 64 bytes RGBA

static std::vector<uint8_t> read_file(const char* p) {
  std::vector<uint8_t> d; FILE* f = fopen(p, "rb"); if (!f) return d;
  fseek(f, 0, SEEK_END); long n = ftell(f); fseek(f, 0, SEEK_SET); d.resize(n);
  if (fread(d.data(), 1, n, f) != (size_t)n) d.clear(); fclose(f); return d;
}

static void add_image_blocks(std::vector<uint8_t>& out, const uint8_t* img, uint32_t w, uint32_t h, const uint8_t* alpha_src, uint32_t aw, uint32_t ah, int alpha_mode) {
  for (uint32_t by = 0; by + 4 <= h; by += 4)
    for (uint32_t bx = 0; bx + 4 <= w; bx += 4) {
      uint8_t b[64];
      for (int y = 0; y < 4; y++) for (int x = 0; x < 4; x++) {
        const uint8_t* p = img + ((by + y) * w + bx + x) * 4;
        uint8_t* d = b + (y * 4 + x) * 4;
        memcpy(d, p, 4);
        if (alpha_mode == 1 && alpha_src) { // alpha from another image's green channel (decorrelated)
          uint32_t sx = (bx + x) % aw, sy = (by + y) % ah; d[3] = alpha_src[(sy * aw + sx) * 4 + 1];
        } else if (alpha_mode == 2) { // alpha = red (correlated)
          d[3] = d[0];
        } else if (alpha_mode == 3) { // mostly opaque with a hard cutout
          d[3] = (((bx + by) / 4) % 3 == 0 && x < 2) ? 0 : 255;
        }
      }
      out.insert(out.end(), b, b + 64);
    }
}

static void add_synthetic(std::vector<uint8_t>& out, int n) {
  for (int k = 0; k < n; k++) {
    uint8_t b[64]; int kind = k % 10; uint8_t a[4], c[4];
    for (int i = 0; i < 4; i++) { a[i] = rnd(); c[i] = rnd(); }
    bool opaque = (k / 10) % 2 == 0;
    for (int i = 0; i < 16; i++) {
      uint8_t* d = b + i * 4; int t = (i % 4) + (i / 4);
      for (int ch = 0; ch < 4; ch++) {
        int v;
        switch (kind) {
          case 0: v = rnd() & 255; break;                                   // noise
          case 1: v = (a[ch] * (6 - t) + c[ch] * t) / 6; break;              // gradient
          case 2: v = (rnd() & 1) ? a[ch] : c[ch]; break;                    // two colors
          case 3: v = (a[ch] * (6 - t) + c[ch] * t) / 6 + (int)(rnd() % 25) - 12; break; // noisy gradient
          case 4: v = a[ch] + (int)(rnd() % 5) - 2; break;                   // near solid
          case 5: v = (ch == (k / 20) % 3) ? (rnd() & 255) : a[ch]; break;   // one varying channel
          case 6: v = ((rnd() % 4) * 85 + a[ch]) & 255; break;               // few levels
          case 7: v = (i < 8) ? a[ch] : c[ch]; break;                        // hard edge
          case 8: v = (rnd() % 3 == 0) ? (rnd() & 255) : a[ch]; break;       // sparse outliers
          default: v = (ch == 3) ? (rnd() & 255) : (a[ch] * (6 - t) + c[ch] * t) / 6; break; // smooth rgb, random alpha
        }
        d[ch] = (uint8_t)clampi(v);
      }
      if (opaque) d[3] = 255;
    }
    out.insert(out.end(), b, b + 64);
  }
}

int main(int argc, char** argv) {
  if (argc < 3) { fprintf(stderr, "usage: ref gen <out.bin> <png...> | ref enc <blocks.bin> <out.bin> <flags...>\n"); return 1; }
  if (!strcmp(argv[1], "gen")) {
    std::vector<uint8_t> out;
    std::vector<uint8_t> first; uint32_t fw = 0, fh = 0;
    for (int i = 3; i < argc; i++) {
      std::vector<uint8_t> f = read_file(argv[i]);
      uint32_t w, h, nc; void* img = pv_png::load_png(f.data(), f.size(), 4, w, h, nc);
      if (!img) { fprintf(stderr, "fail %s\n", argv[i]); continue; }
      add_image_blocks(out, (uint8_t*)img, w, h, nullptr, 0, 0, 0);
      if (!first.empty()) {
        if (i % 3 == 0) add_image_blocks(out, (uint8_t*)img, w, h, first.data(), fw, fh, 1);
        if (i % 3 == 1) add_image_blocks(out, (uint8_t*)img, w, h, nullptr, 0, 0, 2);
        if (i % 3 == 2) add_image_blocks(out, (uint8_t*)img, w, h, nullptr, 0, 0, 3);
      } else { first.assign((uint8_t*)img, (uint8_t*)img + w * h * 4); fw = w; fh = h; }
      free(img);
    }
    add_synthetic(out, 400000);
    FILE* f = fopen(argv[2], "wb"); fwrite(out.data(), 1, out.size(), f); fclose(f);
    printf("blocks: %zu\n", out.size() / 64);
    return 0;
  }
  basisu_transcoder_init();
  std::vector<uint8_t> blocks = read_file(argv[2]);
  size_t n = blocks.size() / 64;
  FILE* f = fopen(argv[3], "wb");
  for (int a = 4; a < argc; a++) {
    uint32_t flags = (uint32_t)strtoul(argv[a], nullptr, 0);
    std::vector<uint8_t> res(n * 20);
    for (size_t i = 0; i < n; i++) {
      uint32_t r = bc7f::fast_pack_bc7_auto_rgba(&res[i * 20], (const color_rgba*)&blocks[i * 64], flags);
      memcpy(&res[i * 20 + 16], &r, 4);
    }
    fwrite(res.data(), 1, res.size(), f);
  }
  fclose(f);
  return 0;
}
