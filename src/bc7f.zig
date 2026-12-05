//! bc7f: analytical real-time BC7 encoder.
//!
//! Port of `basist::bc7f` from basis_universal (transcoder/basisu_transcoder.cpp),
//! Apache-2.0, Copyright Binomial LLC. See
//! https://github.com/BinomialLLC/basis_universal/wiki/Transcoder-Internals-Analytical-Real-Time-Encoders-and-Transcoders#bc7f
//!
//! The port keeps the float operation order of the C++ scalar path, so the output is
//! bit-exact with the reference encoder. Do not reorder float expressions.

const std = @import("std");
const tables = @import("tables.zig");
const decoder = @import("decoder.zig");

pub const Color = [4]u8;
pub const Pixels = [16]Color;
pub const Block = [16]u8;

/// Encoder configuration flags. These have the same values as `bc7f::cPackBC7Flag*`.
pub const Flags = struct {
    /// Use mode 1/3 for RGB blocks.
    pub const use_2subsets_rgb: u32 = 1;
    /// Use mode 7 for RGBA blocks.
    pub const use_2subsets_rgba: u32 = 2;
    /// Also use mode 0/2. `use_2subsets_rgb` must also be set.
    pub const use_3subsets_rgb: u32 = 4;
    /// Use mode 4/5 for RGB blocks.
    pub const use_dual_plane_rgb: u32 = 8;
    /// Use mode 4/5 for RGBA blocks.
    pub const use_dual_plane_rgba: u32 = 16;
    /// Optimize p-bits on modes 0, 1, 3 and 7. Slower.
    pub const pbit_opt: u32 = 32;
    /// Optimize p-bits on mode 6. Opaque blocks can then decode with alpha 254. Slower.
    pub const pbit_opt_mode6: u32 = 64;
    /// Use a trivial mode 6 encoder on blocks with very low variance (recommended).
    pub const use_trivial_mode6: u32 = 128;
    /// Partially analytical RGB: measure the real SSE of candidates on complex blocks.
    pub const partially_analytical_rgb: u32 = 256;
    /// Partially analytical RGBA: measure the real SSE of candidates on complex blocks.
    pub const partially_analytical_rgba: u32 = 512;
    /// Brute force on RGB blocks. Requires `partially_analytical_rgb`. Very slow.
    pub const non_analytical_rgb: u32 = 1024;
    /// Brute force on RGBA blocks. Requires `partially_analytical_rgba`. Very slow.
    pub const non_analytical_rgba: u32 = 2048;
    /// Only use 2/3-subset patterns that ASTC LDR 4x4 can also represent.
    pub const astc_compatible: u32 = 4096;
    /// Do not use RGB channels as the dual-plane channel on RGBA blocks (alpha is still allowed).
    pub const disable_rgb_dual_plane: u32 = 8192;

    /// Mode 6 only. Weak, particularly on alpha.
    pub const default_fastest: u32 = use_trivial_mode6;
    /// Mode 6 with p-bits for RGB. Modes 4, 5 and 6 for RGBA.
    pub const default_faster: u32 = pbit_opt | use_dual_plane_rgba | use_trivial_mode6;
    pub const default_fast: u32 = use_2subsets_rgb | use_2subsets_rgba | use_dual_plane_rgba | pbit_opt | use_trivial_mode6;
    /// Recommended default.
    pub const default: u32 = (use_2subsets_rgb | use_2subsets_rgba | use_3subsets_rgb) |
        (use_dual_plane_rgb | use_dual_plane_rgba) |
        (pbit_opt | pbit_opt_mode6) |
        use_trivial_mode6;
    /// Slower, higher quality.
    pub const default_partially_analytical: u32 = default | (partially_analytical_rgb | partially_analytical_rgba);
    /// Very slow. Still analytical inside each mode pair (0 vs 2, 1 vs 3, 4 vs 5).
    pub const default_non_analytical: u32 = (default_partially_analytical | (non_analytical_rgb | non_analytical_rgba)) & ~use_trivial_mode6;
};

const max_patterns2_to_check = 64;
const max_patterns3_to_check = 64;

const unique_pbit_discount: f32 = 0.85;
const shared_pbit_discount: f32 = 0.95;

const small_float_val: f32 = 0.0000125;

const int_max = std.math.maxInt(i32);
const int_min = std.math.minInt(i32);
const uint32_max = std.math.maxInt(u32);

// Constants that C++ computes as f32 divisions. Compute them in f32 to get the same bits.
const inv255: f32 = @as(f32, 1.0) / @as(f32, 255.0);
const inv12: f32 = @as(f32, 1.0) / @as(f32, 12.0);
const k31_255: f32 = @as(f32, 31.0) / @as(f32, 255.0);
const k63_255: f32 = @as(f32, 63.0) / @as(f32, 255.0);
const k127_255: f32 = @as(f32, 127.0) / @as(f32, 255.0);

//--------------------------------------------------------------------------------------------
// Precomputed tables

const LsTab = [4]f32;

fn makeLsTab(comptime n: usize, comptime w: [n]u32) [n]LsTab {
    var t: [n]LsTab = undefined;
    for (0..n) |i| {
        const x: f32 = @as(f32, @floatFromInt(w[i])) * (@as(f32, 1.0) / @as(f32, 64.0));
        t[i] = .{ x * x, (1.0 - x) * x, (1.0 - x) * (1.0 - x), x };
    }
    return t;
}

const ls_tab2 = makeLsTab(4, tables.weights2);
const ls_tab3 = makeLsTab(8, tables.weights3);
const ls_tab4 = makeLsTab(16, tables.weights4);

const part2_bitmasks: [64]u16 = blk: {
    @setEvalBranchQuota(10000);
    var m: [64]u16 = undefined;
    for (0..64) |i| {
        var y: u16 = 0;
        for (0..16) |x| y |= @as(u16, tables.partition2[i * 16 + x]) << @intCast(x);
        m[i] = y;
    }
    break :blk m;
};

/// Low 16 bits: texels in subset 0. High 16 bits: texels in subset 1.
const part3_bitmasks: [64]u32 = blk: {
    @setEvalBranchQuota(10000);
    var m: [64]u32 = @splat(0);
    for (0..64) |i| {
        for (0..16) |j| {
            const s = tables.partition3[i * 16 + j];
            if (s == 0) {
                m[i] |= @as(u32, 1) << @intCast(j);
            } else if (s == 1) {
                m[i] |= @as(u32, 0x10000) << @intCast(j);
            }
        }
    }
    break :blk m;
};

//--------------------------------------------------------------------------------------------
// Scalar helpers

/// C-style float to int truncation. NaN and out-of-range values give INT_MIN, like x86 cvttss2si.
inline fn truncToI32(x: f32) i32 {
    if (!(x >= -2147483648.0 and x < 2147483648.0)) return int_min;
    return @intFromFloat(x);
}

inline fn fastRoundPos(x: f32) i32 {
    std.debug.assert(x >= 0.0);
    return truncToI32(x + 0.5);
}

inline fn fastRoundInt(x: f32) i32 {
    return if (x >= 0.0) truncToI32(x + 0.5) else truncToI32(x - 0.5);
}

inline fn clampI(v: i32, lo: i32, hi: i32) i32 {
    return if (v < lo) lo else if (v > hi) hi else v;
}

inline fn clampF(v: f32, lo: f32, hi: f32) f32 {
    return if (v < lo) lo else if (v > hi) hi else v;
}

inline fn sq(v: i32) i32 {
    return v * v;
}

inline fn squaref(v: f32) f32 {
    return v * v;
}

inline fn max3i(a: i32, b: i32, c: i32) i32 {
    return @max(@max(a, b), c);
}

inline fn max4i(a: i32, b: i32, c: i32, d: i32) i32 {
    return @max(@max(@max(a, b), c), d);
}

inline fn min3f(a: f32, b: f32, c: f32) f32 {
    return @min(@min(a, b), c);
}

inline fn max3f(a: f32, b: f32, c: f32) f32 {
    return @max(@max(a, b), c);
}

inline fn max4f(a: f32, b: f32, c: f32, d: f32) f32 {
    return @max(@max(@max(a, b), c), d);
}

inline fn px(pixels: *const Pixels, i: usize, c: usize) i32 {
    return pixels[i][c];
}

fn from7(v: u32) i32 {
    std.debug.assert(v < 128);
    return @intCast((v << 1) | (v >> 6));
}

fn from7p(v: u32, p: u32) i32 {
    std.debug.assert(v < 128 and p <= 1);
    return @intCast((v << 1) | p);
}

fn to7p(c8: i32, pbit: u32) u32 {
    std.debug.assert(c8 >= 0 and c8 <= 255 and pbit <= 1);
    const e = (@as(u32, @intCast(c8)) + (pbit ^ 1)) >> 1;
    return @min(127, e);
}

fn to7(c8: i32) u32 {
    std.debug.assert(c8 >= 0 and c8 <= 255);
    return @intCast(@divTrunc(c8 * 127 + 127, 255));
}

fn to7f(c: f32, pbit: u32) u32 {
    std.debug.assert(c >= 0 and c <= 255.0);
    return to7p(fastRoundPos(c), pbit);
}

fn to7Clamp(c: f32, pbit: u32) u32 {
    return to7p(clampI(fastRoundInt(c), 0, 255), pbit);
}

fn to5(c8: i32) u32 {
    std.debug.assert(c8 >= 0 and c8 <= 255);
    return @intCast(@divTrunc(c8 * 31 + 127, 255));
}

/// Scales an 8-bit float value to 5 bits.
fn to5ClampF(c: f32) u32 {
    return @intCast(clampI(fastRoundInt(c * k31_255), 0, 31));
}

fn to6(c8: i32) u32 {
    std.debug.assert(c8 >= 0 and c8 <= 255);
    return @intCast(@divTrunc(c8 * 63 + 127, 255));
}

/// Quantizes to (bits + 1) bits with a forced low bit, then drops the low bit.
fn toWithPbit(c8: i32, pbit: u32, comptime levels: i32) u32 {
    std.debug.assert(c8 >= 0 and c8 <= 255 and pbit <= 1);
    var q = @divTrunc(c8 * levels + 127, 255);
    if ((q & 1) != @as(i32, @intCast(pbit))) {
        const lhs = c8 * levels;
        const rhs = 255 * q;
        if (lhs >= rhs) {
            q = if (q < levels) q + 1 else q - 1;
        } else {
            q = if (q > 0) q - 1 else q + 1;
        }
    }
    return @intCast(q >> 1);
}

fn to6p(c8: i32, pbit: u32) u32 {
    return toWithPbit(c8, pbit, 127);
}

fn to6Clamp(c: f32, pbit: u32) u32 {
    return to6p(clampI(fastRoundInt(c), 0, 255), pbit);
}

fn to5p(c8: i32, pbit: u32) u32 {
    return toWithPbit(c8, pbit, 63);
}

fn to5ClampP(c: f32, pbit: u32) u32 {
    return to5p(clampI(fastRoundInt(c), 0, 255), pbit);
}

fn from6p(v_in: u32, p: u32) i32 {
    std.debug.assert(v_in < 64 and p <= 1);
    var v = (v_in << 1) | p;
    v = (v << 1) | (v >> 6);
    return @intCast(v);
}

fn from4p(v_in: u32, p: u32) i32 {
    std.debug.assert(v_in < 16 and p <= 1);
    var v = (v_in << 1) | p;
    v = (v << 3) | (v >> 2);
    return @intCast(v);
}

fn from5(v: u32) i32 {
    std.debug.assert(v < 32);
    return @intCast((v << 3) | (v >> 2));
}

fn from5p(v_in: u32, p: u32) i32 {
    std.debug.assert(v_in < 32 and p <= 1);
    var v = (v_in << 1) | p;
    v = (v << 2) | (v >> 4);
    return @intCast(v);
}

fn from6(v: u32) i32 {
    std.debug.assert(v < 64);
    return @intCast((v << 2) | (v >> 4));
}

inline fn swap(comptime T: type, a: *T, b: *T) void {
    const t = a.*;
    a.* = b.*;
    b.* = t;
}

inline fn putU64(dst: []u8, v: u64, comptime n: usize) void {
    inline for (0..n) |i| dst[i] = @truncate(v >> (8 * i));
}

//--------------------------------------------------------------------------------------------
// Physical block packers

fn encodeMode0(blk: *Block, part_id: u32, lr_in: [3]u32, lg_in: [3]u32, lb_in: [3]u32, hr_in: [3]u32, hg_in: [3]u32, hb_in: [3]u32, p_in: [6]u32, w: *const [16]u8) void {
    std.debug.assert(part_id < 16);
    var lr = lr_in;
    var lg = lg_in;
    var lb = lb_in;
    var hr = hr_in;
    var hg = hg_in;
    var hb = hb_in;
    var p = p_in;

    const part = tables.partition3[part_id * 16 ..][0..16];
    const a0 = tables.anchor_third_subset_1[part_id];
    const a1 = tables.anchor_third_subset_2[part_id];

    var inv = [3]u32{ 0, 0, 0 };
    const anchors = [3]u32{ 0, a0, a1 };
    inline for (0..3) |s| {
        if ((w[anchors[s]] & 4) != 0) {
            swap(u32, &lr[s], &hr[s]);
            swap(u32, &lg[s], &hg[s]);
            swap(u32, &lb[s], &hb[s]);
            swap(u32, &p[s * 2], &p[s * 2 + 1]);
            inv[s] = 7;
        }
    }

    const low: u64 = 1 | (@as(u64, part_id) << 1) |
        (@as(u64, lr[0]) << 5) | (@as(u64, hr[0]) << 9) |
        (@as(u64, lr[1]) << 13) | (@as(u64, hr[1]) << 17) |
        (@as(u64, lr[2]) << 21) | (@as(u64, hr[2]) << 25) |
        (@as(u64, lg[0]) << 29) | (@as(u64, hg[0]) << 33) |
        (@as(u64, lg[1]) << 37) | (@as(u64, hg[1]) << 41) |
        (@as(u64, lg[2]) << 45) | (@as(u64, hg[2]) << 49) |
        (@as(u64, lb[0]) << 53) | (@as(u64, hb[0]) << 57) |
        (@as(u64, lb[1]) << 61);
    putU64(blk[0..8], low, 8);

    var high: u64 = (@as(u64, lb[1]) >> 3) | (@as(u64, hb[1]) << 1) | (@as(u64, lb[2]) << 5) | (@as(u64, hb[2]) << 9) |
        (@as(u64, p[0]) << 13) | (@as(u64, p[1]) << 14) | (@as(u64, p[2]) << 15) | (@as(u64, p[3]) << 16) | (@as(u64, p[4]) << 17) | (@as(u64, p[5]) << 18);

    var ofs: u7 = 19;
    for (0..16) |i| {
        const wv: u64 = w[i] ^ inv[part[i]];
        high |= wv << @intCast(ofs);
        ofs += if (i == 0 or i == a0 or i == a1) 2 else 3;
    }
    std.debug.assert(ofs == 64);
    putU64(blk[8..16], high, 8);
}

fn encodeMode1(blk: *Block, part_id: u32, lr_in: [2]u32, lg_in: [2]u32, lb_in: [2]u32, hr_in: [2]u32, hg_in: [2]u32, hb_in: [2]u32, p0: u32, p1: u32, w: *const [16]u8) void {
    std.debug.assert(part_id < 64);
    var lr = lr_in;
    var lg = lg_in;
    var lb = lb_in;
    var hr = hr_in;
    var hg = hg_in;
    var hb = hb_in;

    const part = tables.partition2[part_id * 16 ..][0..16];
    const anchor = tables.anchor_second_subset[part_id];

    var inv = [2]u32{ 0, 0 };
    const anchors = [2]u32{ 0, anchor };
    inline for (0..2) |s| {
        if ((w[anchors[s]] & 4) != 0) {
            swap(u32, &lr[s], &hr[s]);
            swap(u32, &lg[s], &hg[s]);
            swap(u32, &lb[s], &hb[s]);
            inv[s] = 7;
        }
    }

    blk[0] = @truncate(0b10 | (part_id << 2));

    var x: u64 = @as(u64, lr[0]) | (@as(u64, hr[0]) << 6);
    x |= (@as(u64, lr[1]) << 12) | (@as(u64, hr[1]) << 18);
    x |= (@as(u64, lg[0]) << 24) | (@as(u64, hg[0]) << 30);
    x |= (@as(u64, lg[1]) << 36) | (@as(u64, hg[1]) << 42);
    x |= (@as(u64, lb[0]) << 48) | (@as(u64, hb[0]) << 54);
    x |= (@as(u64, lb[1]) << 60);
    putU64(blk[1..9], x, 8);

    blk[9] = @truncate((lb[1] >> 4) | (hb[1] << 2));

    var y: u64 = @as(u64, p0) | (@as(u64, p1) << 1);
    var ofs: u6 = 2;
    for (0..16) |i| {
        const wv: u64 = w[i] ^ inv[part[i]];
        y |= wv << ofs;
        ofs += if (i == 0 or i == anchor) 2 else 3;
    }
    std.debug.assert(ofs == 48);
    putU64(blk[10..16], y, 6);
}

fn encodeMode2(blk: *Block, part_id: u32, lr_in: [3]u32, lg_in: [3]u32, lb_in: [3]u32, hr_in: [3]u32, hg_in: [3]u32, hb_in: [3]u32, w: *const [16]u8) void {
    std.debug.assert(part_id < 64);
    var lr = lr_in;
    var lg = lg_in;
    var lb = lb_in;
    var hr = hr_in;
    var hg = hg_in;
    var hb = hb_in;

    const part = tables.partition3[part_id * 16 ..][0..16];
    const a0 = tables.anchor_third_subset_1[part_id];
    const a1 = tables.anchor_third_subset_2[part_id];

    var inv = [3]u32{ 0, 0, 0 };
    const anchors = [3]u32{ 0, a0, a1 };
    inline for (0..3) |s| {
        if ((w[anchors[s]] & 2) != 0) {
            swap(u32, &lr[s], &hr[s]);
            swap(u32, &lg[s], &hg[s]);
            swap(u32, &lb[s], &hb[s]);
            inv[s] = 3;
        }
    }

    var v: u64 = 0b100 | (@as(u64, part_id) << 3);
    v |= (@as(u64, lr[0]) << 9) | (@as(u64, hr[0]) << 14);
    v |= (@as(u64, lr[1]) << 19) | (@as(u64, hr[1]) << 24);
    v |= (@as(u64, lr[2]) << 29) | (@as(u64, hr[2]) << 34);
    v |= (@as(u64, lg[0]) << 39) | (@as(u64, hg[0]) << 44);
    v |= (@as(u64, lg[1]) << 49) | (@as(u64, hg[1]) << 54);
    v |= (@as(u64, lg[2]) << 59);
    putU64(blk[0..8], v, 8);

    var v1: u64 = hg[2];
    v1 |= (@as(u64, lb[0]) << 5) | (@as(u64, hb[0]) << 10);
    v1 |= (@as(u64, lb[1]) << 15) | (@as(u64, hb[1]) << 20);
    v1 |= (@as(u64, lb[2]) << 25) | (@as(u64, hb[2]) << 30);
    putU64(blk[8..12], v1, 4);
    v1 >>= 32;

    var ofs: u6 = 3;
    for (0..16) |i| {
        const wv: u64 = w[i] ^ inv[part[i]];
        v1 |= wv << ofs;
        ofs += if (i == 0 or i == a0 or i == a1) 1 else 2;
    }
    std.debug.assert(ofs == 32);
    putU64(blk[12..16], v1, 4);
}

fn encodeMode3(blk: *Block, part_id: u32, lr_in: [2]u32, lg_in: [2]u32, lb_in: [2]u32, hr_in: [2]u32, hg_in: [2]u32, hb_in: [2]u32, p_in: [4]u32, w: *const [16]u8) void {
    std.debug.assert(part_id < 64);
    var lr = lr_in;
    var lg = lg_in;
    var lb = lb_in;
    var hr = hr_in;
    var hg = hg_in;
    var hb = hb_in;
    var p = p_in;

    const part = tables.partition2[part_id * 16 ..][0..16];
    const anchor = tables.anchor_second_subset[part_id];

    var inv = [2]u32{ 0, 0 };
    const anchors = [2]u32{ 0, anchor };
    inline for (0..2) |s| {
        if ((w[anchors[s]] & 2) != 0) {
            swap(u32, &lr[s], &hr[s]);
            swap(u32, &lg[s], &hg[s]);
            swap(u32, &lb[s], &hb[s]);
            swap(u32, &p[s * 2], &p[s * 2 + 1]);
            inv[s] = 3;
        }
    }

    const x: u64 = 0b1000 | (@as(u64, part_id) << 4) |
        (@as(u64, lr[0]) << 10) | (@as(u64, hr[0]) << 17) |
        (@as(u64, lr[1]) << 24) | (@as(u64, hr[1]) << 31) |
        (@as(u64, lg[0]) << 38) | (@as(u64, hg[0]) << 45) |
        (@as(u64, lg[1]) << 52) | (@as(u64, hg[1]) << 59);
    putU64(blk[0..8], x, 8);

    var y: u64 = (@as(u64, hg[1]) >> 5) | (@as(u64, lb[0]) << 2) | (@as(u64, hb[0]) << 9) |
        (@as(u64, lb[1]) << 16) | (@as(u64, hb[1]) << 23) |
        (@as(u64, p[0]) << 30) | (@as(u64, p[1]) << 31) |
        (@as(u64, p[2]) << 32) | (@as(u64, p[3]) << 33);

    var ofs: u7 = 34;
    for (0..16) |i| {
        const wv: u64 = w[i] ^ inv[part[i]];
        y |= wv << @intCast(ofs);
        ofs += if (i == 0 or i == anchor) 1 else 2;
    }
    std.debug.assert(ofs == 64);
    putU64(blk[8..16], y, 8);
}

/// Mode 4. `index_flag` = 1: RGB uses the 3-bit indices. `rot_index` = 0: no rotation.
fn encodeMode4(blk: *Block, lr_in: u32, lg_in: u32, lb_in: u32, la_in: u32, hr_in: u32, hg_in: u32, hb_in: u32, ha_in: u32, w0: *const [16]u8, w1: *const [16]u8, rot_index: u32, index_flag: u32) void {
    var lr = lr_in;
    var lg = lg_in;
    var lb = lb_in;
    var la = la_in;
    var hr = hr_in;
    var hg = hg_in;
    var hb = hb_in;
    var ha = ha_in;
    std.debug.assert((lr | lg | lb | hr | hg | hb) <= 31 and (la | ha) <= 63);

    var inv = [2]u32{ 0, 0 };
    const w2bit = if (index_flag != 0) w1 else w0;
    const w3bit = if (index_flag != 0) w0 else w1;

    if ((w3bit[0] & 4) != 0) {
        inv[0] = 7;
        if (index_flag != 0) {
            swap(u32, &lr, &hr);
            swap(u32, &lg, &hg);
            swap(u32, &lb, &hb);
        } else {
            swap(u32, &la, &ha);
        }
    }

    if ((w2bit[0] & 2) != 0) {
        inv[1] = 3;
        if (index_flag != 0) {
            swap(u32, &la, &ha);
        } else {
            swap(u32, &lr, &hr);
            swap(u32, &lg, &hg);
            swap(u32, &lb, &hb);
        }
    }

    blk[0] = @truncate(0b10000 | (rot_index << 5) | (index_flag << 7));

    var x: u64 = @as(u64, lr) | (@as(u64, hr) << 5);
    x |= (@as(u64, lg) << 10) | (@as(u64, hg) << 15);
    x |= (@as(u64, lb) << 20) | (@as(u64, hb) << 25);
    x |= (@as(u64, la) << 30) | (@as(u64, ha) << 36);
    putU64(blk[1..6], x, 5);

    x >>= 40;
    var ofs0: u6 = 2;
    for (0..16) |i| {
        const wv: u64 = w2bit[i] ^ inv[1];
        x |= wv << ofs0;
        ofs0 += if (i == 0) 1 else 2;
    }
    putU64(blk[6..10], x, 4);

    x >>= 32;
    var ofs1: u6 = 1;
    for (0..16) |i| {
        const wv: u64 = w3bit[i] ^ inv[0];
        x |= wv << ofs1;
        ofs1 += if (i == 0) 2 else 3;
    }
    std.debug.assert(ofs1 == 48);
    putU64(blk[10..16], x, 6);
}

/// Lossless in RGBA for a solid color block.
fn packMode5Solid(blk: *Block, c: Color) void {
    blk[0] = 0b00100000;

    const e = tables.mode5_optimal_endpoints;
    const lr: u64 = e[c[0]][0];
    const hr: u64 = e[c[0]][1];
    const lg: u64 = e[c[1]][0];
    const hg: u64 = e[c[1]][1];
    const lb: u64 = e[c[2]][0];
    const hb: u64 = e[c[2]][1];
    const a: u64 = c[3];

    var x: u64 = lr | (hr << 7);
    x |= (lg << 14) | (hg << 21);
    x |= (lb << 28) | (hb << 35);
    x |= (a << 42) | (a << 50);
    putU64(blk[1..8], x, 7);

    x >>= 56;
    std.debug.assert(x <= 3);
    blk[8..16].* = .{ 0xac, 0xaa, 0xaa, 0xaa, 0, 0, 0, 0 };
    blk[8] |= @truncate(x);
}

fn encodeMode5(blk: *Block, lr_in: u32, lg_in: u32, lb_in: u32, la_in: u32, hr_in: u32, hg_in: u32, hb_in: u32, ha_in: u32, cw: *const [16]u8, aw: *const [16]u8, rot_index: u32) void {
    var lr = lr_in;
    var lg = lg_in;
    var lb = lb_in;
    var la = la_in;
    var hr = hr_in;
    var hg = hg_in;
    var hb = hb_in;
    var ha = ha_in;
    std.debug.assert((lr | lg | lb | hr | hg | hb) <= 127 and (la | ha) <= 255 and rot_index <= 3);

    var color_inv: u32 = 0;
    var alpha_inv: u32 = 0;
    if ((cw[0] & 2) != 0) {
        swap(u32, &lr, &hr);
        swap(u32, &lg, &hg);
        swap(u32, &lb, &hb);
        color_inv = 3;
    }
    if ((aw[0] & 2) != 0) {
        swap(u32, &la, &ha);
        alpha_inv = 3;
    }

    const low: u64 = (1 << 5) | (@as(u64, rot_index) << 6) |
        (@as(u64, lr) << 8) | (@as(u64, hr) << 15) |
        (@as(u64, lg) << 22) | (@as(u64, hg) << 29) |
        (@as(u64, lb) << 36) | (@as(u64, hb) << 43) |
        (@as(u64, la) << 50) | (@as(u64, ha) << 58);
    putU64(blk[0..8], low, 8);

    var high: u64 = (ha >> 6) & 3;
    var ofs: u7 = 2;
    for (0..16) |i| {
        const wv: u64 = cw[i] ^ color_inv;
        high |= wv << @intCast(ofs);
        ofs += if (i == 0) 1 else 2;
    }
    std.debug.assert(ofs == 33);
    for (0..16) |i| {
        const wv: u64 = aw[i] ^ alpha_inv;
        high |= wv << @intCast(ofs);
        ofs += if (i == 0) 1 else 2;
    }
    std.debug.assert(ofs == 64);
    putU64(blk[8..16], high, 8);
}

fn encodeMode6(blk: *Block, lr_in: u32, lg_in: u32, lb_in: u32, la_in: u32, p0_in: u32, hr_in: u32, hg_in: u32, hb_in: u32, ha_in: u32, p1_in: u32, w: *const [16]u8) void {
    var lr = lr_in;
    var lg = lg_in;
    var lb = lb_in;
    var la = la_in;
    var hr = hr_in;
    var hg = hg_in;
    var hb = hb_in;
    var ha = ha_in;
    var p0 = p0_in;
    var p1 = p1_in;
    std.debug.assert((lr | lg | lb | la | hr | hg | hb | ha) <= 127 and (p0 | p1) <= 1);

    var inv: u32 = 0;
    if ((w[0] & 8) != 0) {
        swap(u32, &lr, &hr);
        swap(u32, &lg, &hg);
        swap(u32, &lb, &hb);
        swap(u32, &la, &ha);
        swap(u32, &p0, &p1);
        inv = 15;
    }

    var x: u64 = 0b1000000 | (@as(u64, lr) << 7) | (@as(u64, hr) << 14);
    x |= (@as(u64, lg) << 21) | (@as(u64, hg) << 28);
    x |= (@as(u64, lb) << 35) | (@as(u64, hb) << 42);
    x |= (@as(u64, la) << 49) | (@as(u64, ha) << 56);
    putU64(blk[0..7], x, 7);
    x >>= 56;
    x |= @as(u64, p0) << 7;
    blk[7] = @truncate(x);

    var y: u64 = p1;
    var ofs: u7 = 1;
    for (0..16) |i| {
        const wv: u64 = w[i] ^ inv;
        y |= wv << @intCast(ofs);
        ofs += if (i > 0) 4 else 3;
    }
    std.debug.assert(ofs == 64);
    putU64(blk[8..16], y, 8);
}

fn encodeMode7(blk: *Block, part_id: u32, lr_in: [2]u32, lg_in: [2]u32, lb_in: [2]u32, la_in: [2]u32, hr_in: [2]u32, hg_in: [2]u32, hb_in: [2]u32, ha_in: [2]u32, p_in: [4]u32, w: *const [16]u8) void {
    std.debug.assert(part_id < 64);
    var lr = lr_in;
    var lg = lg_in;
    var lb = lb_in;
    var la = la_in;
    var hr = hr_in;
    var hg = hg_in;
    var hb = hb_in;
    var ha = ha_in;
    var p = p_in;

    const part = tables.partition2[part_id * 16 ..][0..16];
    const anchor = tables.anchor_second_subset[part_id];

    var inv = [2]u32{ 0, 0 };
    const anchors = [2]u32{ 0, anchor };
    inline for (0..2) |s| {
        if ((w[anchors[s]] & 2) != 0) {
            swap(u32, &lr[s], &hr[s]);
            swap(u32, &lg[s], &hg[s]);
            swap(u32, &lb[s], &hb[s]);
            swap(u32, &la[s], &ha[s]);
            swap(u32, &p[s * 2], &p[s * 2 + 1]);
            inv[s] = 3;
        }
    }

    const x: u64 = 0x80 | (@as(u64, part_id) << 8) |
        (@as(u64, lr[0]) << 14) | (@as(u64, hr[0]) << 19) | (@as(u64, lr[1]) << 24) | (@as(u64, hr[1]) << 29) |
        (@as(u64, lg[0]) << 34) | (@as(u64, hg[0]) << 39) | (@as(u64, lg[1]) << 44) | (@as(u64, hg[1]) << 49) |
        (@as(u64, lb[0]) << 54) | (@as(u64, hb[0]) << 59);
    putU64(blk[0..8], x, 8);

    var y: u64 = @as(u64, lb[1]) | (@as(u64, hb[1]) << 5) |
        (@as(u64, la[0]) << 10) | (@as(u64, ha[0]) << 15) | (@as(u64, la[1]) << 20) | (@as(u64, ha[1]) << 25) |
        (@as(u64, p[0]) << 30) | (@as(u64, p[1]) << 31) | (@as(u64, p[2]) << 32) | (@as(u64, p[3]) << 33);

    var ofs: u7 = 34;
    for (0..16) |i| {
        const wv: u64 = w[i] ^ inv[part[i]];
        y |= wv << @intCast(ofs);
        ofs += if (i == 0 or i == anchor) 1 else 2;
    }
    std.debug.assert(ofs == 64);
    putU64(blk[8..16], y, 8);
}

//--------------------------------------------------------------------------------------------
// Least squares endpoint fitting

const LsAccum = struct {
    z00: f32 = 0,
    z10: f32 = 0,
    z11: f32 = 0,
    q00: [4]f32 = .{ 0, 0, 0, 0 },

    inline fn add(self: *LsAccum, tab: LsTab, pixel: Color, comptime nchan: usize, comptime first_chan: usize) void {
        self.z00 += tab[0];
        self.z10 += tab[1];
        self.z11 += tab[2];
        const w = tab[3];
        inline for (0..nchan) |c| self.q00[c] += w * @as(f32, @floatFromInt(pixel[first_chan + c]));
    }
};

const LsSolution = struct {
    iz00: f32,
    iz01: f32,
    iz10: f32,
    iz11: f32,

    /// High endpoint for one channel.
    inline fn high(self: LsSolution, q00: f32, q10: f32) f32 {
        return self.iz00 * q00 + self.iz01 * q10;
    }

    /// Low endpoint for one channel.
    inline fn low(self: LsSolution, q00: f32, q10: f32) f32 {
        return self.iz10 * q00 + self.iz11 * q10;
    }
};

fn lsSolve(a: *const LsAccum) ?LsSolution {
    const z01 = a.z10;
    var det = a.z00 * a.z11 - z01 * a.z10;
    if (@abs(det) < 1e-8) return null;
    det = 1.0 / det;
    return .{
        .iz00 = a.z11 * det,
        .iz01 = -z01 * det,
        .iz10 = -a.z10 * det,
        .iz11 = a.z00 * det,
    };
}

/// Single-subset least squares over `nchan` channels starting at `first_chan`.
/// Outputs are clamped to [0, 255]. Returns false if the system is singular.
fn computeLsEndpoints(comptime nchan: usize, comptime first_chan: usize, pixels: *const Pixels, w: *const [16]u8, tab: []const LsTab, totals: [nchan]f32, xl: *[nchan]f32, xh: *[nchan]f32) bool {
    var acc = LsAccum{};
    for (0..16) |i| acc.add(tab[w[i]], pixels[i], nchan, first_chan);
    const sol = lsSolve(&acc) orelse return false;
    inline for (0..nchan) |c| {
        const q10 = totals[c] - acc.q00[c];
        xh[c] = clampF(sol.high(acc.q00[c], q10), 0.0, 255.0);
        xl[c] = clampF(sol.low(acc.q00[c], q10), 0.0, 255.0);
    }
    return true;
}

//--------------------------------------------------------------------------------------------
// Weight (selector) evaluation

inline fn bc7Interp(l: i32, d: i32, w: u32) i32 {
    return l + ((d * @as(i32, @intCast(w)) + 32) >> 6);
}

inline fn clampSel(sel: i32, comptime max: i32) u8 {
    if (@as(u32, @bitCast(sel)) > max) {
        return if (sel < 0) 0 else max;
    }
    return @intCast(sel);
}

inline fn invScale(levels: f32, denom: i32) f32 {
    return levels / (@as(f32, @floatFromInt(denom)) + 0.00000125);
}

fn weightTable(comptime levels: i32) []const u32 {
    return switch (levels) {
        3 => &tables.weights2,
        7 => &tables.weights3,
        15 => &tables.weights4,
        else => @compileError("bad weight levels"),
    };
}

/// Dequantized endpoints of one subset: low[c] and delta[c] = high[c] - low[c].
const SubsetEp = struct {
    l: [4]i32,
    d: [4]i32,
};

/// Projects each pixel onto its subset's endpoint line and quantizes to `levels + 1` weights.
/// Uses the first `sel_chans` channels for the projection. Returns the SSE over `sse_chans`
/// channels if `want_sse` is true, else 0.
fn evalWeights(
    comptime nsub: usize,
    comptime sel_chans: usize,
    comptime sse_chans: usize,
    comptime levels: i32,
    comptime want_sse: bool,
    pixels: *const Pixels,
    out: *[16]u8,
    ep: *const [nsub]SubsetEp,
    subset_of: *const [16]u8,
) u32 {
    var f: [nsub]f32 = undefined;
    var sofs: [nsub]i32 = undefined;
    inline for (0..nsub) |s| {
        var len2: i32 = 0;
        var o: i32 = 0;
        inline for (0..sel_chans) |c| {
            len2 += sq(ep[s].d[c]);
            o += ep[s].l[c] * ep[s].d[c];
        }
        f[s] = invScale(@floatFromInt(levels), len2);
        sofs[s] = o;
    }

    const wtab = weightTable(levels);
    var sse: u32 = 0;
    for (0..16) |i| {
        const s = subset_of[i];
        var dot: i32 = 0;
        inline for (0..sel_chans) |c| dot += px(pixels, i, c) * ep[s].d[c];
        const sel = clampSel(truncToI32(@as(f32, @floatFromInt(dot - sofs[s])) * f[s] + 0.5), levels);
        out[i] = sel;
        if (want_sse) {
            inline for (0..sse_chans) |c| {
                const e = px(pixels, i, c) - bc7Interp(ep[s].l[c], ep[s].d[c], wtab[sel]);
                sse += @intCast(e * e);
            }
        }
    }
    return sse;
}

/// Alpha-only weight evaluation (second plane of modes 4/5). `la`/`ha` are dequantized.
fn evalWeightsAlpha(comptime levels: i32, comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, la: i32, ha: i32) u32 {
    const da = ha - la;
    const f = invScale(@floatFromInt(levels), da);
    const wtab = weightTable(levels);
    var sse: u32 = 0;
    for (0..16) |i| {
        const sel = clampSel(truncToI32(@as(f32, @floatFromInt(px(pixels, i, 3) - la)) * f + 0.5), levels);
        out[i] = sel;
        if (want_sse) {
            const e = px(pixels, i, 3) - bc7Interp(la, da, wtab[sel]);
            sse += @intCast(e * e);
        }
    }
    return sse;
}

const zero_subsets: [16]u8 = @splat(0);

fn subsetsFromBits(bits: u32) [16]u8 {
    var m: [16]u8 = undefined;
    for (0..16) |i| m[i] = @intCast((bits >> @intCast(i)) & 1);
    return m;
}

fn singleEp(lr: i32, lg: i32, lb: i32, la: i32, hr: i32, hg: i32, hb: i32, ha: i32) [1]SubsetEp {
    return .{.{ .l = .{ lr, lg, lb, la }, .d = .{ hr - lr, hg - lg, hb - lb, ha - la } }};
}

fn evalMode6Rgb(comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: u32, lg: u32, lb: u32, hr: u32, hg: u32, hb: u32, p0: u32, p1: u32) u32 {
    // The SSE variant assumes the packed alpha endpoints are always 127.
    const ep = singleEp(from7p(lr, p0), from7p(lg, p0), from7p(lb, p0), from7p(127, p0), from7p(hr, p1), from7p(hg, p1), from7p(hb, p1), from7p(127, p1));
    return evalWeights(1, 3, 4, 15, want_sse, pixels, out, &ep, &zero_subsets);
}

fn evalMode6Rgba(comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: u32, lg: u32, lb: u32, la: u32, p0: u32, hr: u32, hg: u32, hb: u32, ha: u32, p1: u32) u32 {
    const ep = singleEp(from7p(lr, p0), from7p(lg, p0), from7p(lb, p0), from7p(la, p0), from7p(hr, p1), from7p(hg, p1), from7p(hb, p1), from7p(ha, p1));
    return evalWeights(1, 4, 4, 15, want_sse, pixels, out, &ep, &zero_subsets);
}

fn evalMode1(comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: [2]u32, lg: [2]u32, lb: [2]u32, hr: [2]u32, hg: [2]u32, hb: [2]u32, pbits: [2]u32, subset_bits: u32) u32 {
    var ep: [2]SubsetEp = undefined;
    for (0..2) |s| {
        const l = [4]i32{ from6p(lr[s], pbits[s]), from6p(lg[s], pbits[s]), from6p(lb[s], pbits[s]), 0 };
        const h = [4]i32{ from6p(hr[s], pbits[s]), from6p(hg[s], pbits[s]), from6p(hb[s], pbits[s]), 0 };
        ep[s] = .{ .l = l, .d = .{ h[0] - l[0], h[1] - l[1], h[2] - l[2], 0 } };
    }
    const subsets = subsetsFromBits(subset_bits);
    return evalWeights(2, 3, 3, 7, want_sse, pixels, out, &ep, &subsets);
}

fn evalMode3(comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: [2]u32, lg: [2]u32, lb: [2]u32, hr: [2]u32, hg: [2]u32, hb: [2]u32, pbits: [4]u32, subset_bits: u32) u32 {
    var ep: [2]SubsetEp = undefined;
    for (0..2) |s| {
        const pl = pbits[s * 2];
        const ph = pbits[s * 2 + 1];
        const l = [4]i32{ from7p(lr[s], pl), from7p(lg[s], pl), from7p(lb[s], pl), 0 };
        const h = [4]i32{ from7p(hr[s], ph), from7p(hg[s], ph), from7p(hb[s], ph), 0 };
        ep[s] = .{ .l = l, .d = .{ h[0] - l[0], h[1] - l[1], h[2] - l[2], 0 } };
    }
    const subsets = subsetsFromBits(subset_bits);
    return evalWeights(2, 3, 3, 3, want_sse, pixels, out, &ep, &subsets);
}

fn evalMode7(comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: [2]u32, lg: [2]u32, lb: [2]u32, la: [2]u32, hr: [2]u32, hg: [2]u32, hb: [2]u32, ha: [2]u32, pbits: [4]u32, subset_bits: u32) u32 {
    var ep: [2]SubsetEp = undefined;
    for (0..2) |s| {
        const pl = pbits[s * 2];
        const ph = pbits[s * 2 + 1];
        const l = [4]i32{ from5p(lr[s], pl), from5p(lg[s], pl), from5p(lb[s], pl), from5p(la[s], pl) };
        const h = [4]i32{ from5p(hr[s], ph), from5p(hg[s], ph), from5p(hb[s], ph), from5p(ha[s], ph) };
        ep[s] = .{ .l = l, .d = .{ h[0] - l[0], h[1] - l[1], h[2] - l[2], h[3] - l[3] } };
    }
    const subsets = subsetsFromBits(subset_bits);
    return evalWeights(2, 4, 4, 3, want_sse, pixels, out, &ep, &subsets);
}

fn evalMode0(comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: [3]u32, lg: [3]u32, lb: [3]u32, hr: [3]u32, hg: [3]u32, hb: [3]u32, pbits: [6]u32, pat_index: u32) u32 {
    std.debug.assert(pat_index <= 15);
    var ep: [3]SubsetEp = undefined;
    for (0..3) |s| {
        const pl = pbits[s * 2];
        const ph = pbits[s * 2 + 1];
        const l = [4]i32{ from4p(lr[s], pl), from4p(lg[s], pl), from4p(lb[s], pl), 0 };
        const h = [4]i32{ from4p(hr[s], ph), from4p(hg[s], ph), from4p(hb[s], ph), 0 };
        ep[s] = .{ .l = l, .d = .{ h[0] - l[0], h[1] - l[1], h[2] - l[2], 0 } };
    }
    return evalWeights(3, 3, 3, 7, want_sse, pixels, out, &ep, tables.partition3[pat_index * 16 ..][0..16]);
}

fn evalMode2(comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: [3]u32, lg: [3]u32, lb: [3]u32, hr: [3]u32, hg: [3]u32, hb: [3]u32, pat_index: u32) u32 {
    var ep: [3]SubsetEp = undefined;
    for (0..3) |s| {
        const l = [4]i32{ from5(lr[s]), from5(lg[s]), from5(lb[s]), 0 };
        const h = [4]i32{ from5(hr[s]), from5(hg[s]), from5(hb[s]), 0 };
        ep[s] = .{ .l = l, .d = .{ h[0] - l[0], h[1] - l[1], h[2] - l[2], 0 } };
    }
    return evalWeights(3, 3, 3, 3, want_sse, pixels, out, &ep, tables.partition3[pat_index * 16 ..][0..16]);
}

/// Mode 4 RGB plane: 5-bit endpoints, 2-bit (`levels` = 3) or 3-bit (`levels` = 7) weights.
fn evalMode4Rgb(comptime levels: i32, comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: u32, lg: u32, lb: u32, hr: u32, hg: u32, hb: u32) u32 {
    const ep = singleEp(from5(lr), from5(lg), from5(lb), 0, from5(hr), from5(hg), from5(hb), 0);
    return evalWeights(1, 3, 3, levels, want_sse, pixels, out, &ep, &zero_subsets);
}

/// Mode 4 alpha plane: 6-bit endpoints.
fn evalMode4A(comptime levels: i32, comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, la: u32, ha: u32) u32 {
    return evalWeightsAlpha(levels, want_sse, pixels, out, from6(la), from6(ha));
}

/// Mode 5 RGB plane: 7-bit endpoints, 2-bit weights.
fn evalMode5Rgb(comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: u32, lg: u32, lb: u32, hr: u32, hg: u32, hb: u32) u32 {
    const ep = singleEp(from7(lr), from7(lg), from7(lb), 0, from7(hr), from7(hg), from7(hb), 0);
    return evalWeights(1, 3, 3, 3, want_sse, pixels, out, &ep, &zero_subsets);
}

/// Mode 5 alpha plane: 8-bit endpoints, 2-bit weights.
fn evalMode5A(comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, la: u32, ha: u32) u32 {
    return evalWeightsAlpha(3, want_sse, pixels, out, @intCast(la), @intCast(ha));
}

//--------------------------------------------------------------------------------------------
// P-bit selection

const PbitResult = struct {
    min: [4]u32,
    max: [4]u32,
    pbits: [2]u32,
};

fn quantPbit(x: f32, scalep: f32, p: i32, iscalep: i32) u32 {
    const v = truncToI32((x * scalep - @as(f32, @floatFromInt(p))) * 0.5 + 0.5) * 2 + p;
    return @intCast(clampI(v, p, iscalep - 1 + p));
}

fn expandPbit(v: u32, comptime total_bits: u5) u32 {
    var s = v << (8 - total_bits);
    s |= s >> total_bits;
    std.debug.assert(s <= 255);
    return s;
}

/// Finds the best unique p-bits to encode xl/xh, which are in [0, 1].
fn determineUniquePbits(comptime total_comps: usize, comptime comp_bits: u5, xl: [4]f32, xh: [4]f32) PbitResult {
    const total_bits = comp_bits + 1;
    const iscalep: i32 = (1 << total_bits) - 1;
    const scalep: f32 = @floatFromInt(iscalep);

    var best_err0: f32 = 1e+9;
    var best_err1: f32 = 1e+9;
    var r: PbitResult = undefined;

    var p: i32 = 0;
    while (p < 2) : (p += 1) {
        var xmin: [4]u32 = undefined;
        var xmax: [4]u32 = undefined;
        for (0..4) |c| {
            xmin[c] = quantPbit(xl[c], scalep, p, iscalep);
            xmax[c] = quantPbit(xh[c], scalep, p, iscalep);
        }

        var err0: f32 = 0;
        var err1: f32 = 0;
        for (0..total_comps) |i| {
            err0 += squaref(@as(f32, @floatFromInt(expandPbit(xmin[i], total_bits))) - xl[i] * 255.0);
            err1 += squaref(@as(f32, @floatFromInt(expandPbit(xmax[i], total_bits))) - xh[i] * 255.0);
        }

        if (err0 < best_err0) {
            best_err0 = err0;
            r.pbits[0] = @intCast(p);
            for (0..4) |c| r.min[c] = xmin[c] >> 1;
        }
        if (err1 < best_err1) {
            best_err1 = err1;
            r.pbits[1] = @intCast(p);
            for (0..4) |c| r.max[c] = xmax[c] >> 1;
        }
    }
    return r;
}

/// Finds the best shared p-bit to encode xl/xh, which are in [0, 1].
fn determineSharedPbits(comptime total_comps: usize, comptime comp_bits: u5, xl: [4]f32, xh: [4]f32) PbitResult {
    const total_bits = comp_bits + 1;
    const iscalep: i32 = (1 << total_bits) - 1;
    const scalep: f32 = @floatFromInt(iscalep);

    var best_err: f32 = 1e+9;
    var r: PbitResult = undefined;

    var p: i32 = 0;
    while (p < 2) : (p += 1) {
        var xmin: [4]u32 = undefined;
        var xmax: [4]u32 = undefined;
        for (0..4) |c| {
            xmin[c] = quantPbit(xl[c], scalep, p, iscalep);
            xmax[c] = quantPbit(xh[c], scalep, p, iscalep);
        }

        var err: f32 = 0;
        for (0..total_comps) |i| {
            const sl: f32 = @floatFromInt(expandPbit(xmin[i], total_bits));
            const sh: f32 = @floatFromInt(expandPbit(xmax[i], total_bits));
            err += squaref((sl * inv255) - xl[i]) + squaref((sh * inv255) - xh[i]);
        }

        if (err < best_err) {
            best_err = err;
            r.pbits = .{ @intCast(p), @intCast(p) };
            for (0..4) |c| {
                r.min[c] = xmin[c] >> 1;
                r.max[c] = xmax[c] >> 1;
            }
        }
    }
    return r;
}

fn colorToUnit(c: Color, comptime with_alpha: bool) [4]f32 {
    return .{
        @as(f32, @floatFromInt(c[0])) * inv255,
        @as(f32, @floatFromInt(c[1])) * inv255,
        @as(f32, @floatFromInt(c[2])) * inv255,
        if (with_alpha) @as(f32, @floatFromInt(c[3])) * inv255 else 0,
    };
}

//--------------------------------------------------------------------------------------------
// Analytical error estimates

/// Multi-channel endpoint and weight quantization SSE estimate (pixel SSE * num_pixels).
fn analyticalQuantEstSse(e_levels: i32, w_levels: i32, comptime num_chans: usize, spans: [4]i32, endpoint_weight_scale: f32, num_pixels: i32) f32 {
    std.debug.assert(e_levels >= 2 and e_levels <= 256 and w_levels >= 2);
    const dep = 1.0 / @as(f32, @floatFromInt(e_levels - 1));
    const dw = 1.0 / @as(f32, @floatFromInt(w_levels - 1));

    const n: f32 = @floatFromInt(w_levels);
    const ab_sum = (2.0 * n - 1.0) / (3.0 * (n - 1.0));

    var pixel_sse: f32 = if (e_levels == 256) 0.0 else ((dep * dep) * ((inv12 * ab_sum) * (255.0 * 255.0)) * @as(f32, @floatFromInt(num_chans)) * endpoint_weight_scale);

    const k = (dw * dw) * inv12;
    inline for (0..num_chans) |i| {
        pixel_sse += k * @as(f32, @floatFromInt(spans[i] * spans[i])) * 1.0;
    }
    return pixel_sse * @as(f32, @floatFromInt(num_pixels));
}

/// Single-channel version of `analyticalQuantEstSse`.
fn analyticalQuantEstSse1(e_levels: i32, w_levels: i32, span: i32, span_weight: f32, endpoint_weight_scale: f32, num_pixels: i32) f32 {
    std.debug.assert(e_levels >= 2 and e_levels <= 256 and w_levels >= 2);
    const dep = 1.0 / @as(f32, @floatFromInt(e_levels - 1));
    const dw = 1.0 / @as(f32, @floatFromInt(w_levels - 1));

    const n: f32 = @floatFromInt(w_levels);
    const ab_sum = (2.0 * n - 1.0) / (3.0 * (n - 1.0));

    var pixel_sse: f32 = if (e_levels == 256) 0.0 else ((dep * dep) * ((inv12 * ab_sum) * (255.0 * 255.0)) * endpoint_weight_scale);
    pixel_sse += (dw * dw) * inv12 * @as(f32, @floatFromInt(span * span)) * span_weight;
    return pixel_sse * @as(f32, @floatFromInt(num_pixels));
}

/// Variance not explained by the principal axis (SSE if cov is not divided by the pixel count).
fn estimateSlamToLineSse3(cov: [6]f32, xr_in: f32, yr_in: f32, zr_in: f32, ortho_ratio: ?*f32) f32 {
    var xr = xr_in;
    var yr = yr_in;
    var zr = zr_in;
    const total_var = cov[0] + cov[3] + cov[5];

    var l = @sqrt(xr * xr + yr * yr + zr * zr);
    if (l < small_float_val) {
        xr = 0.577350269;
        yr = 0.577350269;
        zr = 0.577350269;
    } else {
        l = 1.0 / l;
        xr *= l;
        yr *= l;
        zr *= l;
    }

    const xr2 = cov[0] * xr + cov[1] * yr + cov[2] * zr;
    const xg2 = cov[1] * xr + cov[3] * yr + cov[4] * zr;
    const xb2 = cov[2] * xr + cov[4] * yr + cov[5] * zr;

    const principal_axis_var = xr2 * xr + xg2 * yr + xb2 * zr;
    const ortho_var = @max(0.0, total_var - principal_axis_var);

    if (ortho_ratio) |r| r.* = if (total_var > small_float_val) (ortho_var / total_var) else 0.0;
    return ortho_var;
}

fn estimateSlamToLineSse4(cov: [10]f32, xr_in: f32, yr_in: f32, zr_in: f32, wr_in: f32, ortho_ratio: ?*f32) f32 {
    var xr = xr_in;
    var yr = yr_in;
    var zr = zr_in;
    var wr = wr_in;
    const total_var = cov[0] + cov[4] + cov[7] + cov[9];

    var l = @sqrt(xr * xr + yr * yr + zr * zr + wr * wr);
    if (l < small_float_val) {
        xr = 0.5;
        yr = 0.5;
        zr = 0.5;
        wr = 0.5;
    } else {
        l = 1.0 / l;
        xr *= l;
        yr *= l;
        zr *= l;
        wr *= l;
    }

    const xr2 = cov[0] * xr + cov[1] * yr + cov[2] * zr + cov[3] * wr;
    const xg2 = cov[1] * xr + cov[4] * yr + cov[5] * zr + cov[6] * wr;
    const xb2 = cov[2] * xr + cov[5] * yr + cov[7] * zr + cov[8] * wr;
    const xa2 = cov[3] * xr + cov[6] * yr + cov[8] * zr + cov[9] * wr;

    const principal_axis_var = xr2 * xr + xg2 * yr + xb2 * zr + xa2 * wr;
    const ortho_var = @max(0.0, total_var - principal_axis_var);

    if (ortho_ratio) |r| r.* = if (total_var > small_float_val) (ortho_var / total_var) else 0.0;
    return ortho_var;
}

//--------------------------------------------------------------------------------------------
// Shared block statistics helpers

fn covToFloat(comptime n: usize, icov: [n]i32) [n]f32 {
    var c: [n]f32 = undefined;
    for (0..n) |i| c[i] = @floatFromInt(icov[i]);
    return c;
}

/// One power iteration step from the diagonal: returns an approximate principal axis.
fn altAxis3(cov: [6]f32, sc: f32) [3]f32 {
    const wx = sc * cov[0];
    const wy = sc * cov[3];
    const wz = sc * cov[5];
    return .{
        cov[0] * wx + cov[1] * wy + cov[2] * wz,
        cov[1] * wx + cov[3] * wy + cov[4] * wz,
        cov[2] * wx + cov[4] * wy + cov[5] * wz,
    };
}

/// Integer projection axis scaled by 16, so that the low 4 bits of a dot product can hold a texel index.
fn intAxis3(a: [3]f32) [3]i32 {
    var s = [3]i32{ 306, 601, 117 };
    const k = max3f(@abs(a[0]), @abs(a[1]), @abs(a[2]));
    if (@abs(k) >= small_float_val) {
        const m = 2048.0 / k;
        s = .{ truncToI32(a[0] * m), truncToI32(a[1] * m), truncToI32(a[2] * m) };
    }
    return .{ s[0] *% 16, s[1] *% 16, s[2] *% 16 };
}

fn intAxis4(a: [4]f32) [4]i32 {
    var s = [4]i32{ 256, 256, 256, 256 };
    const k = max4f(@abs(a[0]), @abs(a[1]), @abs(a[2]), @abs(a[3]));
    if (@abs(k) >= small_float_val) {
        const m = 2048.0 / k;
        s = .{ truncToI32(a[0] * m), truncToI32(a[1] * m), truncToI32(a[2] * m), truncToI32(a[3] * m) };
    }
    return .{ s[0] *% 16, s[1] *% 16, s[2] *% 16, s[3] *% 16 };
}

/// Returns the texel indices with the lowest and highest projection on `axis`.
fn projMinMax(comptime nchan: usize, pixels: *const Pixels, axis: [nchan]i32) [2]u32 {
    var low_dot: i32 = int_max;
    var high_dot: i32 = int_min;
    for (0..16) |i| {
        var dot: i32 = 0;
        inline for (0..nchan) |c| dot += px(pixels, i, c) * axis[c];
        std.debug.assert((dot & 0xF) == 0);
        dot += @intCast(i);
        low_dot = @min(low_dot, dot);
        high_dot = @max(high_dot, dot);
    }
    return .{ @intCast(low_dot & 15), @intCast(high_dot & 15) };
}

/// Covariance with rows 0,1,2 / 1,3,4 / 2,4,5, not divided by the pixel count.
fn covariance3(pixels: *const Pixels, mean: [3]i32) [6]i32 {
    var icov = [6]i32{ 0, 0, 0, 0, 0, 0 };
    for (0..16) |i| {
        const r = px(pixels, i, 0) - mean[0];
        const g = px(pixels, i, 1) - mean[1];
        const b = px(pixels, i, 2) - mean[2];
        icov[0] += r * r;
        icov[1] += r * g;
        icov[2] += r * b;
        icov[3] += g * g;
        icov[4] += g * b;
        icov[5] += b * b;
    }
    return icov;
}

/// Covariance with rows 0,1,2,3 / 1,4,5,6 / 2,5,7,8 / 3,6,8,9, not divided by the pixel count.
fn covariance4(pixels: *const Pixels, mean: [4]i32) [10]i32 {
    var icov: [10]i32 = @splat(0);
    for (0..16) |i| {
        const r = px(pixels, i, 0) - mean[0];
        const g = px(pixels, i, 1) - mean[1];
        const b = px(pixels, i, 2) - mean[2];
        const a = px(pixels, i, 3) - mean[3];
        icov[0] += r * r;
        icov[1] += r * g;
        icov[2] += r * b;
        icov[3] += r * a;
        icov[4] += g * g;
        icov[5] += g * b;
        icov[6] += g * a;
        icov[7] += b * b;
        icov[8] += b * a;
        icov[9] += a * a;
    }
    return icov;
}

/// Picks the dual-plane channel from the RGB pair correlations. Returns -1 if none.
fn chooseRgbDpChan(var_r: i32, var_g: i32, var_b: i32, cov_rg: i32, cov_rb: i32, cov_gb: i32, corr_thresh: f32) i32 {
    const has_r = var_r > 16;
    const has_g = var_g > 16;
    const has_b = var_b > 16;
    const total_active_chans = @as(u32, @intFromBool(has_r)) + @intFromBool(has_g) + @intFromBool(has_b);
    if (total_active_chans < 2) return -1;

    const r_var: f32 = @floatFromInt(var_r);
    const g_var: f32 = @floatFromInt(var_g);
    const b_var: f32 = @floatFromInt(var_b);

    const rg_corr: f32 = if (has_r and has_g) @abs(@as(f32, @floatFromInt(cov_rg)) / @sqrt(r_var * g_var)) else 1.0;
    const rb_corr: f32 = if (has_r and has_b) @abs(@as(f32, @floatFromInt(cov_rb)) / @sqrt(r_var * b_var)) else 1.0;
    const gb_corr: f32 = if (has_g and has_b) @abs(@as(f32, @floatFromInt(cov_gb)) / @sqrt(g_var * b_var)) else 1.0;

    const min_p = min3f(rg_corr, rb_corr, gb_corr);
    if (!(min_p < corr_thresh)) return -1;

    if (total_active_chans == 2) {
        return if (!has_r) 1 else 0;
    }
    // See if r is weakly correlated vs. gb, then g vs. rb, else assume b is the weakest.
    if (rg_corr < gb_corr and rb_corr < gb_corr) return 0;
    if (rg_corr < rb_corr and gb_corr < rb_corr) return 1;
    return 2;
}

fn isSolid(pixels: *const Pixels) bool {
    const fc = pixels[0];
    if (!std.mem.eql(u8, &fc, &pixels[15])) return false;
    for (1..15) |k| {
        if (!std.mem.eql(u8, &fc, &pixels[k])) return false;
    }
    return true;
}

//--------------------------------------------------------------------------------------------
// Mode 1/3 (2 subsets, RGB)

fn best2SubsetPattern(desired_pat_bits: u32, flags: u32) u32 {
    var best_diff: u32 = uint32_max;
    if ((flags & Flags.astc_compatible) != 0) {
        for (tables.astc_bc7_common_partitions2) |p| {
            const diff: i32 = @popCount(@as(u32, part2_bitmasks[p]) ^ desired_pat_bits);
            const min_diff = (@as(u32, @intCast(@min(diff, 16 - diff))) << 8) | p;
            if (min_diff < best_diff) best_diff = min_diff;
        }
    } else {
        for (0..max_patterns2_to_check) |p| {
            const diff: i32 = @popCount(@as(u32, part2_bitmasks[p]) ^ desired_pat_bits);
            const min_diff = (@as(u32, @intCast(@min(diff, 16 - diff))) << 8) | @as(u32, @intCast(p));
            if (min_diff < best_diff) best_diff = min_diff;
        }
    }
    return best_diff & 0xFF;
}

fn packMode1or3(blk: *Block, pixels: *const Pixels, block_xr: f32, block_xg: f32, block_xb: f32, block_mean_r: i32, block_mean_g: i32, block_mean_b: i32, sse_est_to_beat: f32, flags: u32, final_sse_est: ?*f32, actual_sse: ?*u32) bool {
    var desired_pat_bits: u32 = 0;
    for (0..16) |i| {
        const r: f32 = @floatFromInt(px(pixels, i, 0) - block_mean_r);
        const g: f32 = @floatFromInt(px(pixels, i, 1) - block_mean_g);
        const b: f32 = @floatFromInt(px(pixels, i, 2) - block_mean_b);
        const subset: u32 = @intFromBool((r * block_xr + g * block_xg + b * block_xb) > 0.0);
        desired_pat_bits |= subset << @intCast(i);
    }

    const best_pat_index = best2SubsetPattern(desired_pat_bits, flags);
    const best_pat_bits: u32 = part2_bitmasks[best_pat_index];

    var total_r = [2]i32{ 0, 0 };
    var total_g = [2]i32{ 0, 0 };
    var total_b = [2]i32{ 0, 0 };
    var total_c = [2]i32{ 0, 0 };
    for (0..16) |i| {
        const s = (best_pat_bits >> @intCast(i)) & 1;
        total_r[s] += px(pixels, i, 0);
        total_g[s] += px(pixels, i, 1);
        total_b[s] += px(pixels, i, 2);
        total_c[s] += 1;
    }

    var mean_r: [2]i32 = undefined;
    var mean_g: [2]i32 = undefined;
    var mean_b: [2]i32 = undefined;
    for (0..2) |s| {
        const t = total_c[s];
        const h = t >> 1;
        mean_r[s] = @divTrunc(total_r[s] + h, t);
        mean_g[s] = @divTrunc(total_g[s] + h, t);
        mean_b[s] = @divTrunc(total_b[s] + h, t);
    }

    var icov = [2][6]i32{ .{ 0, 0, 0, 0, 0, 0 }, .{ 0, 0, 0, 0, 0, 0 } };
    for (0..16) |i| {
        const s = (best_pat_bits >> @intCast(i)) & 1;
        const r = px(pixels, i, 0) - mean_r[s];
        const g = px(pixels, i, 1) - mean_g[s];
        const b = px(pixels, i, 2) - mean_b[s];
        icov[s][0] += r * r;
        icov[s][1] += r * g;
        icov[s][2] += r * b;
        icov[s][3] += g * g;
        icov[s][4] += g * b;
        icov[s][5] += b * b;
    }

    var axes: [2][3]i32 = undefined;
    // The slam to line SSE estimate is the same for both mode 1 and 3.
    var slam_to_line_sse_est: f32 = 0.0;
    for (0..2) |s| {
        const block_max_var = max3i(icov[s][0], icov[s][3], icov[s][5]);
        const cov = covToFloat(6, icov[s]);
        const sc = 1.0 / (@as(f32, @floatFromInt(block_max_var)) + 0.0000125);
        const alt = altAxis3(cov, sc);
        slam_to_line_sse_est += estimateSlamToLineSse3(cov, alt[0], alt[1], alt[2], null);
        axes[s] = intAxis3(alt);
    }

    var low_c: [2]u32 = undefined;
    var high_c: [2]u32 = undefined;
    {
        var low_dot = [2]i32{ int_max, int_max };
        var high_dot = [2]i32{ int_min, int_min };
        for (0..16) |i| {
            const s = (best_pat_bits >> @intCast(i)) & 1;
            const dot = px(pixels, i, 0) * axes[s][0] + px(pixels, i, 1) * axes[s][1] + px(pixels, i, 2) * axes[s][2] + @as(i32, @intCast(i));
            low_dot[s] = @min(low_dot[s], dot);
            high_dot[s] = @max(high_dot[s], dot);
        }
        for (0..2) |s| {
            low_c[s] = @intCast(low_dot[s] & 15);
            high_c[s] = @intCast(high_dot[s] & 15);
        }
    }

    const pbit_opt = (flags & Flags.pbit_opt) != 0;

    // Endpoint/weight quantization error estimates for modes 1 and 3.
    var quant_err_sse_est = [2]f32{ 0, 0 };
    for (0..2) |s| {
        var spans = [4]i32{ 0, 0, 0, 0 };
        for (0..3) |c| spans[c] = px(pixels, high_c[s], c) - px(pixels, low_c[s], c);
        // Mode 1: 6-bit endpoints, shared p-bits, 3-bit weights.
        quant_err_sse_est[0] += analyticalQuantEstSse(64, 8, 3, spans, if (pbit_opt) unique_pbit_discount else 1.0, total_c[s]);
        // Mode 3: 7-bit endpoints, unique p-bits, 2-bit weights.
        quant_err_sse_est[1] += analyticalQuantEstSse(128, 4, 3, spans, if (pbit_opt) shared_pbit_discount else 1.0, total_c[s]);
    }

    const total_mode1_est_sse = slam_to_line_sse_est + quant_err_sse_est[0];
    const total_mode3_est_sse = slam_to_line_sse_est + quant_err_sse_est[1];

    if (total_mode1_est_sse < total_mode3_est_sse) {
        // Mode 1: large span.
        if (final_sse_est) |p| p.* = total_mode1_est_sse;
        if (total_mode1_est_sse >= sse_est_to_beat) return false;

        var lr: [2]u32 = undefined;
        var lg: [2]u32 = undefined;
        var lb: [2]u32 = undefined;
        var hr: [2]u32 = undefined;
        var hg: [2]u32 = undefined;
        var hb: [2]u32 = undefined;
        var pbits = [2]u32{ 0, 0 };

        for (0..2) |s| {
            const lc = low_c[s];
            const hc = high_c[s];
            if (pbit_opt) {
                const r = determineSharedPbits(3, 6, colorToUnit(pixels[lc], false), colorToUnit(pixels[hc], false));
                pbits[s] = r.pbits[0];
                lr[s] = r.min[0];
                lg[s] = r.min[1];
                lb[s] = r.min[2];
                hr[s] = r.max[0];
                hg[s] = r.max[1];
                hb[s] = r.max[2];
            } else {
                const l = px(pixels, lc, 0) + px(pixels, lc, 1) + px(pixels, lc, 2);
                const h = px(pixels, hc, 0) + px(pixels, hc, 1) + px(pixels, hc, 2);
                if (@max(l, h) >= 129 * 3) pbits[s] = 1;
                lr[s] = to6p(px(pixels, lc, 0), pbits[s]);
                lg[s] = to6p(px(pixels, lc, 1), pbits[s]);
                lb[s] = to6p(px(pixels, lc, 2), pbits[s]);
                hr[s] = to6p(px(pixels, hc, 0), pbits[s]);
                hg[s] = to6p(px(pixels, hc, 1), pbits[s]);
                hb[s] = to6p(px(pixels, hc, 2), pbits[s]);
            }
        }

        var cur_weights: [16]u8 = undefined;
        _ = evalMode1(false, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, pbits, best_pat_bits);

        var acc = [2]LsAccum{ .{}, .{} };
        for (0..16) |i| {
            const s = (best_pat_bits >> @intCast(i)) & 1;
            acc[s].add(ls_tab3[cur_weights[i]], pixels[i], 3, 0);
        }

        for (0..2) |s| {
            const sol = lsSolve(&acc[s]) orelse continue;
            const q10_r = @as(f32, @floatFromInt(total_r[s])) - acc[s].q00[0];
            const q10_g = @as(f32, @floatFromInt(total_g[s])) - acc[s].q00[1];
            const q10_b = @as(f32, @floatFromInt(total_b[s])) - acc[s].q00[2];

            const shr = sol.high(acc[s].q00[0], q10_r);
            const slr = sol.low(acc[s].q00[0], q10_r);
            const shg = sol.high(acc[s].q00[1], q10_g);
            const slg = sol.low(acc[s].q00[1], q10_g);
            const shb = sol.high(acc[s].q00[2], q10_b);
            const slb = sol.low(acc[s].q00[2], q10_b);

            if (pbit_opt) {
                const sxl = [4]f32{ clampF(slr * inv255, 0.0, 1.0), clampF(slg * inv255, 0.0, 1.0), clampF(slb * inv255, 0.0, 1.0), 0 };
                const sxh = [4]f32{ clampF(shr * inv255, 0.0, 1.0), clampF(shg * inv255, 0.0, 1.0), clampF(shb * inv255, 0.0, 1.0), 0 };
                const r = determineSharedPbits(3, 6, sxl, sxh);
                pbits[s] = r.pbits[0];
                lr[s] = r.min[0];
                lg[s] = r.min[1];
                lb[s] = r.min[2];
                hr[s] = r.max[0];
                hg[s] = r.max[1];
                hb[s] = r.max[2];
            } else {
                const l = slr + slg + slb;
                const h = shr + shg + shb;
                pbits[s] = @intFromBool(@max(l, h) >= 129.0 * 3.0);
                lr[s] = to6Clamp(slr, pbits[s]);
                hr[s] = to6Clamp(shr, pbits[s]);
                lg[s] = to6Clamp(slg, pbits[s]);
                hg[s] = to6Clamp(shg, pbits[s]);
                lb[s] = to6Clamp(slb, pbits[s]);
                hb[s] = to6Clamp(shb, pbits[s]);
            }
        }

        if (actual_sse) |p| {
            p.* = evalMode1(true, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, pbits, best_pat_bits);
        } else {
            _ = evalMode1(false, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, pbits, best_pat_bits);
        }
        encodeMode1(blk, best_pat_index, lr, lg, lb, hr, hg, hb, pbits[0], pbits[1], &cur_weights);
    } else {
        // Mode 3: small span.
        if (final_sse_est) |p| p.* = total_mode3_est_sse;
        if (total_mode3_est_sse >= sse_est_to_beat) return false;

        var lr: [2]u32 = undefined;
        var lg: [2]u32 = undefined;
        var lb: [2]u32 = undefined;
        var hr: [2]u32 = undefined;
        var hg: [2]u32 = undefined;
        var hb: [2]u32 = undefined;
        var pbits: [4]u32 = undefined;

        for (0..2) |s| {
            const lc = low_c[s];
            const hc = high_c[s];
            if (pbit_opt) {
                const r = determineUniquePbits(3, 7, colorToUnit(pixels[lc], false), colorToUnit(pixels[hc], false));
                pbits[s * 2 + 0] = r.pbits[0];
                pbits[s * 2 + 1] = r.pbits[1];
                lr[s] = r.min[0];
                lg[s] = r.min[1];
                lb[s] = r.min[2];
                hr[s] = r.max[0];
                hg[s] = r.max[1];
                hb[s] = r.max[2];
            } else {
                // Note: upstream compares the 3-channel sum against 129 here.
                const l = px(pixels, lc, 0) + px(pixels, lc, 1) + px(pixels, lc, 2);
                const l_pbit: u32 = @intFromBool(l >= 129);
                pbits[s * 2 + 0] = l_pbit;
                lr[s] = to7p(px(pixels, lc, 0), l_pbit);
                lg[s] = to7p(px(pixels, lc, 1), l_pbit);
                lb[s] = to7p(px(pixels, lc, 2), l_pbit);

                const h = px(pixels, hc, 0) + px(pixels, hc, 1) + px(pixels, hc, 2);
                const h_pbit: u32 = @intFromBool(h >= 129);
                pbits[s * 2 + 1] = h_pbit;
                hr[s] = to7p(px(pixels, hc, 0), h_pbit);
                hg[s] = to7p(px(pixels, hc, 1), h_pbit);
                hb[s] = to7p(px(pixels, hc, 2), h_pbit);
            }
        }

        var cur_weights: [16]u8 = undefined;
        _ = evalMode3(false, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, pbits, best_pat_bits);

        var acc = [2]LsAccum{ .{}, .{} };
        for (0..16) |i| {
            const s = (best_pat_bits >> @intCast(i)) & 1;
            acc[s].add(ls_tab2[cur_weights[i]], pixels[i], 3, 0);
        }

        for (0..2) |s| {
            const sol = lsSolve(&acc[s]) orelse continue;
            const q10_r = @as(f32, @floatFromInt(total_r[s])) - acc[s].q00[0];
            const q10_g = @as(f32, @floatFromInt(total_g[s])) - acc[s].q00[1];
            const q10_b = @as(f32, @floatFromInt(total_b[s])) - acc[s].q00[2];

            const shr = sol.high(acc[s].q00[0], q10_r);
            const slr = sol.low(acc[s].q00[0], q10_r);
            const shg = sol.high(acc[s].q00[1], q10_g);
            const slg = sol.low(acc[s].q00[1], q10_g);
            const shb = sol.high(acc[s].q00[2], q10_b);
            const slb = sol.low(acc[s].q00[2], q10_b);

            if (pbit_opt) {
                const sxl = [4]f32{ clampF(slr * inv255, 0.0, 1.0), clampF(slg * inv255, 0.0, 1.0), clampF(slb * inv255, 0.0, 1.0), 0 };
                const sxh = [4]f32{ clampF(shr * inv255, 0.0, 1.0), clampF(shg * inv255, 0.0, 1.0), clampF(shb * inv255, 0.0, 1.0), 0 };
                const r = determineUniquePbits(3, 7, sxl, sxh);
                pbits[s * 2 + 0] = r.pbits[0];
                pbits[s * 2 + 1] = r.pbits[1];
                lr[s] = r.min[0];
                lg[s] = r.min[1];
                lb[s] = r.min[2];
                hr[s] = r.max[0];
                hg[s] = r.max[1];
                hb[s] = r.max[2];
            } else {
                const l = slr + slg + slb;
                const l_pbit: u32 = @intFromBool(l >= 129.0 * 3.0);
                pbits[s * 2 + 0] = l_pbit;
                lr[s] = to7Clamp(slr, l_pbit);
                lg[s] = to7Clamp(slg, l_pbit);
                lb[s] = to7Clamp(slb, l_pbit);

                const h = shr + shg + shb;
                const h_pbit: u32 = @intFromBool(h >= 129.0 * 3.0);
                pbits[s * 2 + 1] = h_pbit;
                hr[s] = to7Clamp(shr, h_pbit);
                hg[s] = to7Clamp(shg, h_pbit);
                hb[s] = to7Clamp(shb, h_pbit);
            }
        }

        if (actual_sse) |p| {
            p.* = evalMode3(true, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, pbits, best_pat_bits);
        } else {
            _ = evalMode3(false, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, pbits, best_pat_bits);
        }
        encodeMode3(blk, best_pat_index, lr, lg, lb, hr, hg, hb, pbits, &cur_weights);
    }

    if (std.debug.runtime_safety) {
        if (actual_sse) |p| std.debug.assert(calcSse(blk, pixels) == p.*);
    }
    return true;
}

//--------------------------------------------------------------------------------------------
// Mode 0/2 (3 subsets, RGB)

inline fn dist3(lr: i32, lg: i32, lb: i32, hr: i32, hg: i32, hb: i32) i32 {
    return sq(hr - lr) + sq(hg - lg) + sq(hb - lb);
}

/// Splits the block in two along the principal axis, then splits the subset with the larger
/// error in two again. Returns null if there are not enough distinct colors.
fn determine3Subsets(pixels: *const Pixels, block_xr: f32, block_xg: f32, block_xb: f32, block_mean_r: i32, block_mean_g: i32, block_mean_b: i32) ?[16]u8 {
    var subset_indices: [16]u32 = undefined;
    var subset_means = [2][3]i32{ .{ 0, 0, 0 }, .{ 0, 0, 0 } };
    var subset_total = [2]i32{ 0, 0 };

    for (0..16) |i| {
        const rd = px(pixels, i, 0) - block_mean_r;
        const gd = px(pixels, i, 1) - block_mean_g;
        const bd = px(pixels, i, 2) - block_mean_b;
        const s: u32 = @intFromBool((@as(f32, @floatFromInt(rd)) * block_xr + @as(f32, @floatFromInt(gd)) * block_xg + @as(f32, @floatFromInt(bd)) * block_xb) > 0.0);
        subset_indices[i] = s;
        subset_means[s][0] += px(pixels, i, 0);
        subset_means[s][1] += px(pixels, i, 1);
        subset_means[s][2] += px(pixels, i, 2);
        subset_total[s] += 1;
    }

    for (0..2) |i| {
        const t = subset_total[i];
        if (t == 0) return null;
        for (0..3) |c| subset_means[i][c] = @divTrunc(subset_means[i][c] + (t >> 1), t);
    }

    var subset_sses = [2]i32{ 0, 0 };
    for (0..16) |i| {
        const s = subset_indices[i];
        subset_sses[s] += dist3(px(pixels, i, 0), px(pixels, i, 1), px(pixels, i, 2), subset_means[s][0], subset_means[s][1], subset_means[s][2]);
    }

    const subset_to_split: u32 = @intFromBool(subset_sses[1] > subset_sses[0]);
    if (subset_total[subset_to_split] < 2) return null;

    var lo_y: i32 = int_max;
    var hi_y: i32 = 0;
    for (0..16) |i| {
        if (subset_indices[i] != subset_to_split) continue;
        const y = ((px(pixels, i, 0) + px(pixels, i, 1) + px(pixels, i, 2)) << 4) + @as(i32, @intCast(i));
        lo_y = @min(lo_y, y);
        hi_y = @max(hi_y, y);
    }

    const lo_i: usize = @intCast(lo_y & 15);
    const hi_i: usize = @intCast(hi_y & 15);
    if (lo_i == hi_i) return null;

    const lr = px(pixels, lo_i, 0);
    const lg = px(pixels, lo_i, 1);
    const lb = px(pixels, lo_i, 2);
    const hr = px(pixels, hi_i, 0);
    const hg = px(pixels, hi_i, 1);
    const hb = px(pixels, hi_i, 2);

    var result: [16]u8 = @splat(2);
    for (0..16) |i| {
        if (subset_indices[i] == subset_to_split) {
            const dist0 = dist3(lr, lg, lb, px(pixels, i, 0), px(pixels, i, 1), px(pixels, i, 2));
            const dist1 = dist3(hr, hg, hb, px(pixels, i, 0), px(pixels, i, 1), px(pixels, i, 2));
            result[i] = @intFromBool(dist1 > dist0);
        }
    }
    return result;
}

inline fn pop16(x: u32) i32 {
    return @popCount(x & 0xFFFF);
}

/// Score of the best subset permutation that maps `m` onto 3-subset pattern `p`.
inline fn pattern3Score(m: [3]u32, n0: i32, n1: i32, n2: i32, p: usize) i32 {
    const s0m: u32 = part3_bitmasks[p] & 0xFFFF;
    const s1m: u32 = part3_bitmasks[p] >> 16;

    // Row sums for subsets 0 and 1 with 6 popcounts. Subset 2 follows by subtraction.
    const c00 = pop16(m[0] & s0m);
    const c01 = pop16(m[0] & s1m);
    const c02 = n0 - c00 - c01;
    const c10 = pop16(m[1] & s0m);
    const c11 = pop16(m[1] & s1m);
    const c12 = n1 - c10 - c11;
    const c20 = pop16(m[2] & s0m);
    const c21 = pop16(m[2] & s1m);
    const c22 = n2 - c20 - c21;

    var s = c00 + c11 + c22; // (0,1,2)
    s = @max(s, c00 + c12 + c21); // (0,2,1)
    s = @max(s, c01 + c10 + c22); // (1,0,2)
    s = @max(s, c01 + c12 + c20); // (1,2,0)
    s = @max(s, c02 + c10 + c21); // (2,0,1)
    s = @max(s, c02 + c11 + c20); // (2,1,0)
    return s;
}

const Pattern3Pick = struct {
    /// Best of all checked patterns (mode 2).
    best: u32,
    /// Best of the first 16 patterns (mode 0).
    best_first16: u32,
};

fn pick3SubsetPattern(desired: *const [16]u8, flags: u32) Pattern3Pick {
    var r = Pattern3Pick{ .best = 0, .best_first16 = 0 };

    var m = [3]u32{ 0, 0, 0 };
    for (0..16) |i| m[desired[i]] |= @as(u32, 1) << @intCast(i);

    const n0 = pop16(m[0]);
    const n1 = pop16(m[1]);
    const n2 = 16 - n0 - n1;

    var best_score: i32 = -1;

    if ((flags & Flags.astc_compatible) != 0) {
        for (tables.astc_bc7_common_partitions3, 0..) |p, t| {
            const s = pattern3Score(m, n0, n1, n2, p);
            if (s > best_score) {
                best_score = s;
                r.best = p;
                if (s == 16) {
                    // Perfect match: exit early.
                    if (p <= 15) r.best_first16 = r.best;
                    break;
                }
            }
            if (t == 6) {
                std.debug.assert(r.best < 16);
                r.best_first16 = r.best;
            }
        }
    } else {
        for (0..max_patterns3_to_check) |p| {
            const s = pattern3Score(m, n0, n1, n2, p);
            if (s > best_score) {
                best_score = s;
                r.best = @intCast(p);
                if (s == 16) {
                    if (p <= 15) r.best_first16 = r.best;
                    break;
                }
            }
            if (p == 15) r.best_first16 = r.best;
        }
    }
    return r;
}

fn packMode0or2(blk: *Block, pixels: *const Pixels, block_xr: f32, block_xg: f32, block_xb: f32, block_mean_r: i32, block_mean_g: i32, block_mean_b: i32, sse_est_to_beat: f32, flags: u32, final_sse_est: ?*f32, actual_sse: ?*u32) bool {
    const desired = determine3Subsets(pixels, block_xr, block_xg, block_xb, block_mean_r, block_mean_g, block_mean_b) orelse {
        if (final_sse_est) |p| p.* = 1e+9;
        return false;
    };

    const pick = pick3SubsetPattern(&desired, flags);
    const best_pat_indices = [2]u32{ pick.best_first16, pick.best }; // mode 0, mode 2
    std.debug.assert(best_pat_indices[0] <= 15 and best_pat_indices[1] <= 63);

    var total_quant_sse_mode = [2]f32{ 0, 0 };
    var total_slam_to_line_sse_mode = [2]f32{ 0, 0 };

    var mode_total_c = std.mem.zeroes([2][3]i32);
    var mode_low_c = std.mem.zeroes([2][3]u32);
    var mode_high_c = std.mem.zeroes([2][3]u32);
    var mode_total_r = std.mem.zeroes([2][3]i32);
    var mode_total_g = std.mem.zeroes([2][3]i32);
    var mode_total_b = std.mem.zeroes([2][3]i32);

    for (0..2) |mode_iter| {
        if (mode_iter == 1 and best_pat_indices[0] == best_pat_indices[1]) {
            mode_total_c[1] = mode_total_c[0];
            mode_low_c[1] = mode_low_c[0];
            mode_high_c[1] = mode_high_c[0];
            mode_total_r[1] = mode_total_r[0];
            mode_total_g[1] = mode_total_g[0];
            mode_total_b[1] = mode_total_b[0];
            total_slam_to_line_sse_mode[1] = total_slam_to_line_sse_mode[0];
        } else {
            const pat = tables.partition3[best_pat_indices[mode_iter] * 16 ..][0..16];

            for (0..16) |i| {
                const s = pat[i];
                mode_total_r[mode_iter][s] += px(pixels, i, 0);
                mode_total_g[mode_iter][s] += px(pixels, i, 1);
                mode_total_b[mode_iter][s] += px(pixels, i, 2);
                mode_total_c[mode_iter][s] += 1;
            }

            var mean: [3][3]i32 = undefined;
            for (0..3) |s| {
                const t = mode_total_c[mode_iter][s];
                const h = t >> 1;
                mean[s] = .{
                    @divTrunc(mode_total_r[mode_iter][s] + h, t),
                    @divTrunc(mode_total_g[mode_iter][s] + h, t),
                    @divTrunc(mode_total_b[mode_iter][s] + h, t),
                };
            }

            var icov = std.mem.zeroes([3][6]i32);
            for (0..16) |i| {
                const s = pat[i];
                const r = px(pixels, i, 0) - mean[s][0];
                const g = px(pixels, i, 1) - mean[s][1];
                const b = px(pixels, i, 2) - mean[s][2];
                icov[s][0] += r * r;
                icov[s][1] += r * g;
                icov[s][2] += r * b;
                icov[s][3] += g * g;
                icov[s][4] += g * b;
                icov[s][5] += b * b;
            }

            var axes: [3][3]i32 = undefined;
            var total_slam_to_line_sse: f32 = 0.0;
            for (0..3) |s| {
                const block_max_var = max3i(icov[s][0], icov[s][3], icov[s][5]);
                const cov = covToFloat(6, icov[s]);
                const sc = 1.0 / (@as(f32, @floatFromInt(block_max_var)) + 0.0000125);
                const alt = altAxis3(cov, sc);
                total_slam_to_line_sse += estimateSlamToLineSse3(cov, alt[0], alt[1], alt[2], null);
                axes[s] = intAxis3(alt);
            }
            total_slam_to_line_sse_mode[mode_iter] = total_slam_to_line_sse;

            var low_dot = [3]i32{ int_max, int_max, int_max };
            var high_dot = [3]i32{ int_min, int_min, int_min };
            for (0..16) |i| {
                const s = pat[i];
                const dot = px(pixels, i, 0) * axes[s][0] + px(pixels, i, 1) * axes[s][1] + px(pixels, i, 2) * axes[s][2] + @as(i32, @intCast(i));
                low_dot[s] = @min(low_dot[s], dot);
                high_dot[s] = @max(high_dot[s], dot);
            }
            for (0..3) |s| {
                mode_low_c[mode_iter][s] = @intCast(low_dot[s] & 15);
                mode_high_c[mode_iter][s] = @intCast(high_dot[s] & 15);
            }
        }

        for (0..3) |s| {
            const lo = mode_low_c[mode_iter][s];
            const hi = mode_high_c[mode_iter][s];
            var spans = [4]i32{ 0, 0, 0, 0 };
            for (0..3) |c| spans[c] = px(pixels, hi, c) - px(pixels, lo, c);

            const subset_sse = if (mode_iter == 0)
                // Mode 0: 4-bit endpoints, unique p-bits, 3-bit weights, small p-bit endpoint scale factor.
                analyticalQuantEstSse(16, 8, 3, spans, unique_pbit_discount, mode_total_c[mode_iter][s])
            else
                // Mode 2: 5-bit endpoints, no p-bits, 2-bit weights.
                analyticalQuantEstSse(32, 4, 3, spans, 1.0, mode_total_c[mode_iter][s]);
            total_quant_sse_mode[mode_iter] += subset_sse;
        }
    }

    const total_sse_est_mode0 = total_quant_sse_mode[0] + total_slam_to_line_sse_mode[0];
    const total_sse_est_mode2 = total_quant_sse_mode[1] + total_slam_to_line_sse_mode[1];

    if (total_sse_est_mode0 < total_sse_est_mode2) {
        // Mode 0 (high span).
        if (final_sse_est) |p| p.* = total_sse_est_mode0;
        if (total_sse_est_mode0 >= sse_est_to_beat) return false;

        const best_pat_index = best_pat_indices[0];
        const pat = tables.partition3[best_pat_index * 16 ..][0..16];

        var xl: [3][4]f32 = undefined;
        var xh: [3][4]f32 = undefined;
        for (0..3) |s| {
            xl[s] = colorToUnit(pixels[mode_low_c[0][s]], false);
            xh[s] = colorToUnit(pixels[mode_high_c[0][s]], false);
        }

        var lr: [3]u32 = undefined;
        var lg: [3]u32 = undefined;
        var lb: [3]u32 = undefined;
        var hr: [3]u32 = undefined;
        var hg: [3]u32 = undefined;
        var hb: [3]u32 = undefined;
        var pbits: [6]u32 = undefined;

        for (0..3) |s| {
            const r = determineUniquePbits(3, 4, xl[s], xh[s]);
            pbits[s * 2] = r.pbits[0];
            pbits[s * 2 + 1] = r.pbits[1];
            lr[s] = r.min[0];
            lg[s] = r.min[1];
            lb[s] = r.min[2];
            hr[s] = r.max[0];
            hg[s] = r.max[1];
            hb[s] = r.max[2];
        }

        var cur_weights: [16]u8 = undefined;
        _ = evalMode0(false, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, pbits, best_pat_index);

        var acc = [3]LsAccum{ .{}, .{}, .{} };
        for (0..16) |i| acc[pat[i]].add(ls_tab3[cur_weights[i]], pixels[i], 3, 0);

        for (0..3) |s| {
            const sol = lsSolve(&acc[s]) orelse continue;
            const totals = [3]i32{ mode_total_r[0][s], mode_total_g[0][s], mode_total_b[0][s] };
            for (0..3) |c| {
                const q10 = @as(f32, @floatFromInt(totals[c])) - acc[s].q00[c];
                xl[s][c] = clampF(inv255 * sol.low(acc[s].q00[c], q10), 0.0, 1.0);
                xh[s][c] = clampF(inv255 * sol.high(acc[s].q00[c], q10), 0.0, 1.0);
            }
        }

        for (0..3) |s| {
            const r = determineUniquePbits(3, 4, xl[s], xh[s]);
            pbits[s * 2] = r.pbits[0];
            pbits[s * 2 + 1] = r.pbits[1];
            lr[s] = r.min[0];
            lg[s] = r.min[1];
            lb[s] = r.min[2];
            hr[s] = r.max[0];
            hg[s] = r.max[1];
            hb[s] = r.max[2];
        }

        if (actual_sse) |p| {
            p.* = evalMode0(true, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, pbits, best_pat_index);
        } else {
            _ = evalMode0(false, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, pbits, best_pat_index);
        }
        encodeMode0(blk, best_pat_index, lr, lg, lb, hr, hg, hb, pbits, &cur_weights);
    } else {
        // Mode 2 (low span).
        if (final_sse_est) |p| p.* = total_sse_est_mode2;
        if (total_sse_est_mode2 >= sse_est_to_beat) return false;

        const best_pat_index = best_pat_indices[1];
        const pat = tables.partition3[best_pat_index * 16 ..][0..16];

        var lr: [3]u32 = undefined;
        var lg: [3]u32 = undefined;
        var lb: [3]u32 = undefined;
        var hr: [3]u32 = undefined;
        var hg: [3]u32 = undefined;
        var hb: [3]u32 = undefined;

        for (0..3) |s| {
            const lc = mode_low_c[1][s];
            const hc = mode_high_c[1][s];
            lr[s] = to5(px(pixels, lc, 0));
            lg[s] = to5(px(pixels, lc, 1));
            lb[s] = to5(px(pixels, lc, 2));
            hr[s] = to5(px(pixels, hc, 0));
            hg[s] = to5(px(pixels, hc, 1));
            hb[s] = to5(px(pixels, hc, 2));
        }

        var cur_weights: [16]u8 = undefined;
        _ = evalMode2(false, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, best_pat_index);

        var acc = [3]LsAccum{ .{}, .{}, .{} };
        for (0..16) |i| acc[pat[i]].add(ls_tab2[cur_weights[i]], pixels[i], 3, 0);

        for (0..3) |s| {
            const sol = lsSolve(&acc[s]) orelse continue;
            const q10_r = @as(f32, @floatFromInt(mode_total_r[1][s])) - acc[s].q00[0];
            const q10_g = @as(f32, @floatFromInt(mode_total_g[1][s])) - acc[s].q00[1];
            const q10_b = @as(f32, @floatFromInt(mode_total_b[1][s])) - acc[s].q00[2];

            hr[s] = to5ClampF(sol.high(acc[s].q00[0], q10_r));
            lr[s] = to5ClampF(sol.low(acc[s].q00[0], q10_r));
            hg[s] = to5ClampF(sol.high(acc[s].q00[1], q10_g));
            lg[s] = to5ClampF(sol.low(acc[s].q00[1], q10_g));
            hb[s] = to5ClampF(sol.high(acc[s].q00[2], q10_b));
            lb[s] = to5ClampF(sol.low(acc[s].q00[2], q10_b));
        }

        if (actual_sse) |p| {
            p.* = evalMode2(true, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, best_pat_index);
        } else {
            _ = evalMode2(false, pixels, &cur_weights, lr, lg, lb, hr, hg, hb, best_pat_index);
        }
        encodeMode2(blk, best_pat_index, lr, lg, lb, hr, hg, hb, &cur_weights);
    }

    if (std.debug.runtime_safety) {
        if (actual_sse) |p| std.debug.assert(calcSse(blk, pixels) == p.*);
    }
    return true;
}

//--------------------------------------------------------------------------------------------
// Mode 4/5 (dual plane)

fn packMode4or5(blk: *Block, orig_pixels: *const Pixels, dp_chan_index: u32, sse_est_to_beat: f32, final_sse_est: ?*f32, actual_sse: ?*u32) bool {
    // Rotate the dual-plane channel into alpha.
    var rotated: Pixels = orig_pixels.*;
    if (dp_chan_index != 3) {
        for (&rotated) |*p| swap(u8, &p[dp_chan_index], &p[3]);
    }
    const pixels = &rotated;

    var total = [4]i32{ 0, 0, 0, 0 };
    var min_a: i32 = 255;
    var max_a: i32 = 0;
    for (0..16) |i| {
        inline for (0..4) |c| total[c] += px(pixels, i, c);
        min_a = @min(min_a, px(pixels, i, 3));
        max_a = @max(max_a, px(pixels, i, 3));
    }

    const mean = [3]i32{ (total[0] + 8) >> 4, (total[1] + 8) >> 4, (total[2] + 8) >> 4 };
    const icov = covariance3(pixels, mean);
    const cov3 = covToFloat(6, icov);

    const block_max_var3 = max3i(icov[0], icov[3], icov[5]);
    const sc3: f32 = if (block_max_var3 != 0) (1.0 / @as(f32, @floatFromInt(block_max_var3))) else 0;
    const alt = altAxis3(cov3, sc3);

    // Same for mode 4/5.
    const rgb_slam_to_line_sse_est = estimateSlamToLineSse3(cov3, alt[0], alt[1], alt[2], null);

    const lh = projMinMax(3, pixels, intAxis3(alt));
    const low_c = lh[0];
    const high_c = lh[1];

    const rgb_spans = [4]i32{
        px(pixels, high_c, 0) - px(pixels, low_c, 0),
        px(pixels, high_c, 1) - px(pixels, low_c, 1),
        px(pixels, high_c, 2) - px(pixels, low_c, 2),
        0,
    };
    const a_span = max_a - min_a;

    const second_plane_span_weight: f32 = 1.0;

    // Mode 4: 5-bit RGB endpoints, 6-bit A endpoints, 2/3-bit weights.
    const mode_4_rgb_3bit_quant_sse_est = analyticalQuantEstSse(32, 8, 3, rgb_spans, 1.0, 16);
    const mode_4_a_2bit_quant_sse_est = analyticalQuantEstSse1(64, 4, a_span, second_plane_span_weight, 1.0, 16);
    const mode_4_rgb_2bit_quant_sse_est = analyticalQuantEstSse(32, 4, 3, rgb_spans, 1.0, 16);
    const mode_4_a_3bit_quant_sse_est = analyticalQuantEstSse1(64, 8, a_span, second_plane_span_weight, 1.0, 16);

    const total_mode_4_rgb3_a2_sse_est = rgb_slam_to_line_sse_est + mode_4_rgb_3bit_quant_sse_est + mode_4_a_2bit_quant_sse_est;
    const total_mode_4_rgb2_a3_sse_est = rgb_slam_to_line_sse_est + mode_4_rgb_2bit_quant_sse_est + mode_4_a_3bit_quant_sse_est;

    // Mode 5: 7-bit RGB endpoints, 8-bit A endpoints, 2-bit weights.
    const mode_5_rgb_quant_sse_est = analyticalQuantEstSse(128, 4, 3, rgb_spans, 1.0, 16);
    const mode_5_a_quant_sse_est = analyticalQuantEstSse1(256, 4, a_span, second_plane_span_weight, 1.0, 16);
    const total_mode_5_rgba_sse_est = rgb_slam_to_line_sse_est + mode_5_rgb_quant_sse_est + mode_5_a_quant_sse_est;

    const rot_index = (dp_chan_index + 1) & 3;
    const want_sse = actual_sse != null;
    const totals_rgb = [3]f32{ @floatFromInt(total[0]), @floatFromInt(total[1]), @floatFromInt(total[2]) };
    const total_a = [1]f32{@floatFromInt(total[3])};

    if (total_mode_5_rgba_sse_est < @min(total_mode_4_rgb3_a2_sse_est, total_mode_4_rgb2_a3_sse_est)) {
        // Mode 5: low RGB/A span.
        if (final_sse_est) |p| p.* = total_mode_5_rgba_sse_est;
        if (total_mode_5_rgba_sse_est >= sse_est_to_beat) return false;

        var lr = to7(px(pixels, low_c, 0));
        var lg = to7(px(pixels, low_c, 1));
        var lb = to7(px(pixels, low_c, 2));
        var la: u32 = @intCast(min_a);
        var hr = to7(px(pixels, high_c, 0));
        var hg = to7(px(pixels, high_c, 1));
        var hb = to7(px(pixels, high_c, 2));
        var ha: u32 = @intCast(max_a);

        var w0: [16]u8 = undefined;
        var rgb_sse = evalMode5RgbDyn(want_sse, pixels, &w0, lr, lg, lb, hr, hg, hb);

        var xl: [3]f32 = undefined;
        var xh: [3]f32 = undefined;
        if (computeLsEndpoints(3, 0, pixels, &w0, &ls_tab2, totals_rgb, &xl, &xh)) {
            lr = @intCast(fastRoundInt(xl[0] * k127_255));
            lg = @intCast(fastRoundInt(xl[1] * k127_255));
            lb = @intCast(fastRoundInt(xl[2] * k127_255));
            hr = @intCast(fastRoundInt(xh[0] * k127_255));
            hg = @intCast(fastRoundInt(xh[1] * k127_255));
            hb = @intCast(fastRoundInt(xh[2] * k127_255));
            rgb_sse = evalMode5RgbDyn(want_sse, pixels, &w0, lr, lg, lb, hr, hg, hb);
        }

        var w1: [16]u8 = undefined;
        var a_sse = evalMode5ADyn(want_sse, pixels, &w1, la, ha);

        var nal: [1]f32 = undefined;
        var nah: [1]f32 = undefined;
        if (computeLsEndpoints(1, 3, pixels, &w1, &ls_tab2, total_a, &nal, &nah)) {
            la = @intCast(fastRoundInt(nal[0]));
            ha = @intCast(fastRoundInt(nah[0]));
            a_sse = evalMode5ADyn(want_sse, pixels, &w1, la, ha);
        }

        if (actual_sse) |p| p.* = rgb_sse + a_sse;
        encodeMode5(blk, lr, lg, lb, la, hr, hg, hb, ha, &w0, &w1, rot_index);
    } else {
        // Mode 4. index_flag = 1: RGB 3-bit, A 2-bit (high RGB span). index_flag = 0: RGB 2-bit, A 3-bit.
        const rgb3 = total_mode_4_rgb3_a2_sse_est < total_mode_4_rgb2_a3_sse_est;
        const est = if (rgb3) total_mode_4_rgb3_a2_sse_est else total_mode_4_rgb2_a3_sse_est;
        if (final_sse_est) |p| p.* = est;
        if (est >= sse_est_to_beat) return false;

        var lr = to5(px(pixels, low_c, 0));
        var lg = to5(px(pixels, low_c, 1));
        var lb = to5(px(pixels, low_c, 2));
        var la = to6(min_a);
        var hr = to5(px(pixels, high_c, 0));
        var hg = to5(px(pixels, high_c, 1));
        var hb = to5(px(pixels, high_c, 2));
        var ha = to6(max_a);

        const rgb_tab: []const LsTab = if (rgb3) &ls_tab3 else &ls_tab2;
        const a_tab: []const LsTab = if (rgb3) &ls_tab2 else &ls_tab3;

        var w0: [16]u8 = undefined;
        var rgb_sse = evalMode4RgbDyn(rgb3, want_sse, pixels, &w0, lr, lg, lb, hr, hg, hb);

        var xl: [3]f32 = undefined;
        var xh: [3]f32 = undefined;
        if (computeLsEndpoints(3, 0, pixels, &w0, rgb_tab, totals_rgb, &xl, &xh)) {
            lr = @intCast(fastRoundInt(xl[0] * k31_255));
            lg = @intCast(fastRoundInt(xl[1] * k31_255));
            lb = @intCast(fastRoundInt(xl[2] * k31_255));
            hr = @intCast(fastRoundInt(xh[0] * k31_255));
            hg = @intCast(fastRoundInt(xh[1] * k31_255));
            hb = @intCast(fastRoundInt(xh[2] * k31_255));
            rgb_sse = evalMode4RgbDyn(rgb3, want_sse, pixels, &w0, lr, lg, lb, hr, hg, hb);
        }

        var w1: [16]u8 = undefined;
        var a_sse = evalMode4ADyn(!rgb3, want_sse, pixels, &w1, la, ha);

        var nal: [1]f32 = undefined;
        var nah: [1]f32 = undefined;
        if (computeLsEndpoints(1, 3, pixels, &w1, a_tab, total_a, &nal, &nah)) {
            la = @intCast(fastRoundInt(nal[0] * k63_255));
            ha = @intCast(fastRoundInt(nah[0] * k63_255));
            a_sse = evalMode4ADyn(!rgb3, want_sse, pixels, &w1, la, ha);
        }

        if (actual_sse) |p| p.* = rgb_sse + a_sse;
        encodeMode4(blk, lr, lg, lb, la, hr, hg, hb, ha, &w0, &w1, rot_index, @intFromBool(rgb3));
    }

    if (std.debug.runtime_safety) {
        if (actual_sse) |p| std.debug.assert(calcSse(blk, orig_pixels) == p.*);
    }
    return true;
}

// Runtime dispatch wrappers for the comptime evaluators used by mode 4/5.

fn evalMode5RgbDyn(want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: u32, lg: u32, lb: u32, hr: u32, hg: u32, hb: u32) u32 {
    return if (want_sse) evalMode5Rgb(true, pixels, out, lr, lg, lb, hr, hg, hb) else evalMode5Rgb(false, pixels, out, lr, lg, lb, hr, hg, hb);
}

fn evalMode5ADyn(want_sse: bool, pixels: *const Pixels, out: *[16]u8, la: u32, ha: u32) u32 {
    return if (want_sse) evalMode5A(true, pixels, out, la, ha) else evalMode5A(false, pixels, out, la, ha);
}

fn evalMode4RgbDyn(three_bit: bool, want_sse: bool, pixels: *const Pixels, out: *[16]u8, lr: u32, lg: u32, lb: u32, hr: u32, hg: u32, hb: u32) u32 {
    if (three_bit) {
        return if (want_sse) evalMode4Rgb(7, true, pixels, out, lr, lg, lb, hr, hg, hb) else evalMode4Rgb(7, false, pixels, out, lr, lg, lb, hr, hg, hb);
    }
    return if (want_sse) evalMode4Rgb(3, true, pixels, out, lr, lg, lb, hr, hg, hb) else evalMode4Rgb(3, false, pixels, out, lr, lg, lb, hr, hg, hb);
}

fn evalMode4ADyn(three_bit: bool, want_sse: bool, pixels: *const Pixels, out: *[16]u8, la: u32, ha: u32) u32 {
    if (three_bit) {
        return if (want_sse) evalMode4A(7, true, pixels, out, la, ha) else evalMode4A(7, false, pixels, out, la, ha);
    }
    return if (want_sse) evalMode4A(3, true, pixels, out, la, ha) else evalMode4A(3, false, pixels, out, la, ha);
}

//--------------------------------------------------------------------------------------------
// Mode 7 (2 subsets, RGBA)

fn packMode7(blk: *Block, pixels: *const Pixels, block_xr: f32, block_xg: f32, block_xb: f32, block_xa: f32, block_mean_r: i32, block_mean_g: i32, block_mean_b: i32, block_mean_a: i32, sse_est_to_beat: f32, flags: u32, final_sse_est: ?*f32, actual_sse: ?*u32) bool {
    var desired_pat_bits: u32 = 0;
    for (0..16) |i| {
        const r: f32 = @floatFromInt(px(pixels, i, 0) - block_mean_r);
        const g: f32 = @floatFromInt(px(pixels, i, 1) - block_mean_g);
        const b: f32 = @floatFromInt(px(pixels, i, 2) - block_mean_b);
        const a: f32 = @floatFromInt(px(pixels, i, 3) - block_mean_a);
        const subset: u32 = @intFromBool((r * block_xr + g * block_xg + b * block_xb + a * block_xa) > 0.0);
        desired_pat_bits |= subset << @intCast(i);
    }

    const best_pat_index = best2SubsetPattern(desired_pat_bits, flags);
    const best_pat_bits: u32 = part2_bitmasks[best_pat_index];

    var total = std.mem.zeroes([2][4]i32);
    var total_c = [2]i32{ 0, 0 };
    for (0..16) |i| {
        const s = (best_pat_bits >> @intCast(i)) & 1;
        inline for (0..4) |c| total[s][c] += px(pixels, i, c);
        total_c[s] += 1;
    }

    var mean: [2][4]i32 = undefined;
    for (0..2) |s| {
        const t = total_c[s];
        const h = t >> 1;
        for (0..4) |c| mean[s][c] = @divTrunc(total[s][c] + h, t);
    }

    var icov4 = std.mem.zeroes([2][10]i32);
    for (0..16) |i| {
        const s = (best_pat_bits >> @intCast(i)) & 1;
        const r = px(pixels, i, 0) - mean[s][0];
        const g = px(pixels, i, 1) - mean[s][1];
        const b = px(pixels, i, 2) - mean[s][2];
        const a = px(pixels, i, 3) - mean[s][3];
        icov4[s][0] += r * r;
        icov4[s][1] += r * g;
        icov4[s][2] += r * b;
        icov4[s][3] += r * a;
        icov4[s][4] += g * g;
        icov4[s][5] += g * b;
        icov4[s][6] += g * a;
        icov4[s][7] += b * b;
        icov4[s][8] += b * a;
        icov4[s][9] += a * a;
    }

    var axes: [2][4]i32 = undefined;
    var slam_to_line_sse_est: f32 = 0.0;
    for (0..2) |s| {
        const block_max_var4 = max4i(icov4[s][0], icov4[s][4], icov4[s][7], icov4[s][9]);
        const cov4 = covToFloat(10, icov4[s]);
        const sc4: f32 = if (block_max_var4 != 0) (1.0 / @as(f32, @floatFromInt(block_max_var4))) else 0;
        const wx = sc4 * cov4[0];
        const wy = sc4 * cov4[4];
        const wz = sc4 * cov4[7];
        const wa = sc4 * cov4[9];

        const x0 = cov4[0] * wx + cov4[1] * wy + cov4[2] * wz + cov4[3] * wa;
        const y0 = cov4[1] * wx + cov4[4] * wy + cov4[5] * wz + cov4[6] * wa;
        const z0 = cov4[2] * wx + cov4[5] * wy + cov4[7] * wz + cov4[8] * wa;
        const w0 = cov4[3] * wx + cov4[6] * wy + cov4[8] * wz + cov4[9] * wa;

        const x1 = cov4[0] * x0 + cov4[1] * y0 + cov4[2] * z0 + cov4[3] * w0;
        const y1 = cov4[1] * x0 + cov4[4] * y0 + cov4[5] * z0 + cov4[6] * w0;
        const z1 = cov4[2] * x0 + cov4[5] * y0 + cov4[7] * z0 + cov4[8] * w0;
        const w1 = cov4[3] * x0 + cov4[6] * y0 + cov4[8] * z0 + cov4[9] * w0;

        slam_to_line_sse_est += estimateSlamToLineSse4(cov4, x1, y1, z1, w1, null);
        axes[s] = intAxis4(.{ x1, y1, z1, w1 });
    }

    var low_c: [2]u32 = undefined;
    var high_c: [2]u32 = undefined;
    {
        var low_dot = [2]i32{ int_max, int_max };
        var high_dot = [2]i32{ int_min, int_min };
        for (0..16) |i| {
            const s = (best_pat_bits >> @intCast(i)) & 1;
            var dot: i32 = 0;
            inline for (0..4) |c| dot += px(pixels, i, c) * axes[s][c];
            std.debug.assert((dot & 0xF) == 0);
            dot += @intCast(i);
            low_dot[s] = @min(low_dot[s], dot);
            high_dot[s] = @max(high_dot[s], dot);
        }
        for (0..2) |s| {
            low_c[s] = @intCast(low_dot[s] & 15);
            high_c[s] = @intCast(high_dot[s] & 15);
        }
    }

    const pbit_opt = (flags & Flags.pbit_opt) != 0;

    var quant_err_sse_est: f32 = 0;
    for (0..2) |s| {
        var spans: [4]i32 = undefined;
        for (0..4) |c| spans[c] = px(pixels, high_c[s], c) - px(pixels, low_c[s], c);
        // Mode 7: 5-bit endpoints, unique p-bits, 2-bit weights, 4 channels.
        quant_err_sse_est += analyticalQuantEstSse(32, 4, 4, spans, if (pbit_opt) unique_pbit_discount else 1.0, total_c[s]);
    }

    const total_mode7_est_sse = slam_to_line_sse_est + quant_err_sse_est;
    if (final_sse_est) |p| p.* = total_mode7_est_sse;
    if (total_mode7_est_sse >= sse_est_to_beat) return false;

    var lr: [2]u32 = undefined;
    var lg: [2]u32 = undefined;
    var lb: [2]u32 = undefined;
    var la: [2]u32 = undefined;
    var hr: [2]u32 = undefined;
    var hg: [2]u32 = undefined;
    var hb: [2]u32 = undefined;
    var ha: [2]u32 = undefined;
    var pbits: [4]u32 = undefined;

    for (0..2) |s| {
        const lc = low_c[s];
        const hc = high_c[s];
        if (pbit_opt) {
            const r = determineUniquePbits(4, 5, colorToUnit(pixels[lc], true), colorToUnit(pixels[hc], true));
            pbits[s * 2] = r.pbits[0];
            pbits[s * 2 + 1] = r.pbits[1];
            lr[s] = r.min[0];
            lg[s] = r.min[1];
            lb[s] = r.min[2];
            la[s] = r.min[3];
            hr[s] = r.max[0];
            hg[s] = r.max[1];
            hb[s] = r.max[2];
            ha[s] = r.max[3];
        } else {
            const l_pbit: u32 = @intFromBool(px(pixels, lc, 3) >= 129);
            const h_pbit: u32 = @intFromBool(px(pixels, hc, 3) >= 129);
            pbits[s * 2] = l_pbit;
            pbits[s * 2 + 1] = h_pbit;
            lr[s] = to5p(px(pixels, lc, 0), l_pbit);
            lg[s] = to5p(px(pixels, lc, 1), l_pbit);
            lb[s] = to5p(px(pixels, lc, 2), l_pbit);
            la[s] = to5p(px(pixels, lc, 3), l_pbit);
            hr[s] = to5p(px(pixels, hc, 0), h_pbit);
            hg[s] = to5p(px(pixels, hc, 1), h_pbit);
            hb[s] = to5p(px(pixels, hc, 2), h_pbit);
            ha[s] = to5p(px(pixels, hc, 3), h_pbit);
        }
    }

    var cur_weights: [16]u8 = undefined;
    _ = evalMode7(false, pixels, &cur_weights, lr, lg, lb, la, hr, hg, hb, ha, pbits, best_pat_bits);

    var acc = [2]LsAccum{ .{}, .{} };
    for (0..16) |i| {
        const s = (best_pat_bits >> @intCast(i)) & 1;
        acc[s].add(ls_tab2[cur_weights[i]], pixels[i], 4, 0);
    }

    for (0..2) |s| {
        const sol = lsSolve(&acc[s]) orelse continue;
        var sl: [4]f32 = undefined;
        var sh: [4]f32 = undefined;
        for (0..4) |c| {
            const q10 = @as(f32, @floatFromInt(total[s][c])) - acc[s].q00[c];
            sl[c] = sol.low(acc[s].q00[c], q10);
            sh[c] = sol.high(acc[s].q00[c], q10);
        }

        if (pbit_opt) {
            var sxl: [4]f32 = undefined;
            var sxh: [4]f32 = undefined;
            for (0..4) |c| {
                sxl[c] = clampF(sl[c] * inv255, 0.0, 1.0);
                sxh[c] = clampF(sh[c] * inv255, 0.0, 1.0);
            }
            const r = determineUniquePbits(4, 5, sxl, sxh);
            pbits[s * 2] = r.pbits[0];
            pbits[s * 2 + 1] = r.pbits[1];
            lr[s] = r.min[0];
            lg[s] = r.min[1];
            lb[s] = r.min[2];
            la[s] = r.min[3];
            hr[s] = r.max[0];
            hg[s] = r.max[1];
            hb[s] = r.max[2];
            ha[s] = r.max[3];
        } else {
            const l_pbit: u32 = @intFromBool(sl[3] >= 129.0);
            const h_pbit: u32 = @intFromBool(sh[3] >= 129.0);
            pbits[s * 2] = l_pbit;
            pbits[s * 2 + 1] = h_pbit;
            lr[s] = to5ClampP(sl[0], l_pbit);
            lg[s] = to5ClampP(sl[1], l_pbit);
            lb[s] = to5ClampP(sl[2], l_pbit);
            la[s] = to5ClampP(sl[3], l_pbit);
            hr[s] = to5ClampP(sh[0], h_pbit);
            hg[s] = to5ClampP(sh[1], h_pbit);
            hb[s] = to5ClampP(sh[2], h_pbit);
            ha[s] = to5ClampP(sh[3], h_pbit);
        }
    }

    if (actual_sse) |p| {
        p.* = evalMode7(true, pixels, &cur_weights, lr, lg, lb, la, hr, hg, hb, ha, pbits, best_pat_bits);
    } else {
        _ = evalMode7(false, pixels, &cur_weights, lr, lg, lb, la, hr, hg, hb, ha, pbits, best_pat_bits);
    }
    encodeMode7(blk, best_pat_index, lr, lg, lb, la, hr, hg, hb, ha, pbits, &cur_weights);

    if (std.debug.runtime_safety) {
        if (actual_sse) |p| std.debug.assert(calcSse(blk, pixels) == p.*);
    }
    return true;
}

//--------------------------------------------------------------------------------------------
// Thresholds

/// Below this, skip PCA and least squares and use the trivial mode 6 encoder.
const trivial_block_thresh_rgb: i32 = 20 * 16;
const trivial_block_thresh_rgba: i32 = 2 * 16;

const dp_block_var_thresh: i32 = 2 * 16;
const strong_corr_thresh: f32 = 0.85;

const min_block_max_var_23subsets: i32 = 100 * 16;
const high_ortho_energy_thresh: f32 = 1.0 * 16.0;
const ortho_ratio_23subset_ratio_thresh: f32 = 0.004;

const dp_block_var_thresh_rgba: i32 = 1 * 16;
const alpha_decorr_threshold: f32 = 0.995;
const strong_decorr_thresh_rgba: f32 = 0.85;

const min_block_max_var_3subsets: i32 = 500 * 16;

const min_block_max_var_23subsets_rgba: i32 = 100 * 16;
const high_ortho_energy_thresh_rgba: f32 = 1.0 * 16.0;
const ortho_ratio_23subset_ratio_thresh_rgba: f32 = 0.004;

//--------------------------------------------------------------------------------------------
// Mode 6 helpers

const Mode6Ep = struct {
    p0: u32,
    p1: u32,
    l: [4]u32,
    h: [4]u32,
};

/// Lowest and highest texel by a fixed luma-like key. Used by the trivial mode 6 encoder.
fn trivialMinMax(pixels: *const Pixels, comptime with_alpha: bool) [2]u32 {
    var low_c: i32 = int_max;
    var high_c: i32 = 0;
    for (0..16) |i| {
        var y = (16 * 2) * px(pixels, i, 0) + (16 * 4) * px(pixels, i, 1) + 16 * px(pixels, i, 2);
        if (with_alpha) y += (16 * 4) * px(pixels, i, 3);
        y += @intCast(i);
        low_c = @min(low_c, y);
        high_c = @max(high_c, y);
    }
    return .{ @intCast(low_c & 0xF), @intCast(high_c & 0xF) };
}

/// Mode 6 endpoints from two texels.
fn mode6EpFromPixels(pixels: *const Pixels, low_c: u32, high_c: u32, flags: u32, comptime with_alpha: bool) Mode6Ep {
    const lo = pixels[low_c];
    const hi = pixels[high_c];
    if ((flags & Flags.pbit_opt_mode6) != 0) {
        const r = determineUniquePbits(if (with_alpha) 4 else 3, 7, colorToUnit(lo, with_alpha), colorToUnit(hi, with_alpha));
        return .{ .p0 = r.pbits[0], .p1 = r.pbits[1], .l = r.min, .h = r.max };
    }
    // Without alpha, force the p-bits to 1 so that alpha always decodes to 255.
    const p0: u32 = if (with_alpha) @intFromBool(lo[3] > 128) else 1;
    const p1: u32 = if (with_alpha) @intFromBool(hi[3] > 128) else 1;
    var e = Mode6Ep{ .p0 = p0, .p1 = p1, .l = .{ 0, 0, 0, 127 }, .h = .{ 0, 0, 0, 127 } };
    const nc = if (with_alpha) 4 else 3;
    for (0..nc) |c| {
        e.l[c] = to7p(lo[c], p0);
        e.h[c] = to7p(hi[c], p1);
    }
    return e;
}

/// Mode 6 endpoints from least squares output (0-255 floats).
fn mode6EpFromLs(xl: [4]f32, xh: [4]f32, flags: u32, comptime with_alpha: bool) Mode6Ep {
    if ((flags & Flags.pbit_opt_mode6) != 0) {
        var sxl: [4]f32 = undefined;
        var sxh: [4]f32 = undefined;
        for (0..4) |c| {
            sxl[c] = if (with_alpha or c < 3) xl[c] * inv255 else 0.0;
            sxh[c] = if (with_alpha or c < 3) xh[c] * inv255 else 0.0;
        }
        const r = determineUniquePbits(if (with_alpha) 4 else 3, 7, sxl, sxh);
        return .{ .p0 = r.pbits[0], .p1 = r.pbits[1], .l = r.min, .h = r.max };
    }
    const p0: u32 = if (with_alpha) @intFromBool(xl[3] >= 129.0) else 1;
    const p1: u32 = if (with_alpha) @intFromBool(xh[3] >= 129.0) else 1;
    var e = Mode6Ep{ .p0 = p0, .p1 = p1, .l = .{ 0, 0, 0, 127 }, .h = .{ 0, 0, 0, 127 } };
    const nc = if (with_alpha) 4 else 3;
    for (0..nc) |c| {
        e.l[c] = to7f(xl[c], p0);
        e.h[c] = to7f(xh[c], p1);
    }
    return e;
}

fn evalMode6(comptime with_alpha: bool, comptime want_sse: bool, pixels: *const Pixels, out: *[16]u8, e: Mode6Ep) u32 {
    if (with_alpha) {
        return evalMode6Rgba(want_sse, pixels, out, e.l[0], e.l[1], e.l[2], e.l[3], e.p0, e.h[0], e.h[1], e.h[2], e.h[3], e.p1);
    }
    return evalMode6Rgb(want_sse, pixels, out, e.l[0], e.l[1], e.l[2], e.h[0], e.h[1], e.h[2], e.p0, e.p1);
}

/// Encodes mode 6. For RGB blocks, the alpha endpoints are 127 (with p-bit 1, alpha decodes to 255).
fn encodeMode6Ep(blk: *Block, e: Mode6Ep, comptime with_alpha: bool, w: *const [16]u8) void {
    const la: u32 = if (with_alpha) e.l[3] else 127;
    const ha: u32 = if (with_alpha) e.h[3] else 127;
    encodeMode6(blk, e.l[0], e.l[1], e.l[2], la, e.p0, e.h[0], e.h[1], e.h[2], ha, e.p1, w);
}

//--------------------------------------------------------------------------------------------
// RGB block encoders

const RgbStats = struct {
    total: [3]i32,
    spans: [4]i32,
    mean: [3]i32,
    icov: [6]i32,
    block_max_var: i32,
};

fn rgbStats(pixels: *const Pixels) RgbStats {
    var total = [3]i32{ 0, 0, 0 };
    var mn = [3]i32{ 255, 255, 255 };
    var mx = [3]i32{ 0, 0, 0 };
    for (0..16) |i| {
        inline for (0..3) |c| {
            const v = px(pixels, i, c);
            total[c] += v;
            mn[c] = @min(mn[c], v);
            mx[c] = @max(mx[c], v);
        }
    }
    const mean = [3]i32{ (total[0] + 8) >> 4, (total[1] + 8) >> 4, (total[2] + 8) >> 4 };
    const icov = covariance3(pixels, mean);
    return .{
        .total = total,
        .spans = .{ mx[0] - mn[0], mx[1] - mn[1], mx[2] - mn[2], 0 },
        .mean = mean,
        .icov = icov,
        // Not divided by 16, so scaled by 16.
        .block_max_var = max3i(icov[0], icov[3], icov[5]),
    };
}

/// Fully analytical RGB encoder. Assumes that all alpha values are 255.
pub fn packRgbAnalytical(blk: *Block, pixels: *const Pixels, flags: u32) void {
    if (isSolid(pixels)) {
        packMode5Solid(blk, pixels[0]);
        return;
    }

    const st = rgbStats(pixels);
    const icov = st.icov;
    const block_max_var = st.block_max_var;

    // Not redundant: the solid check above compares alpha too.
    if (block_max_var == 0) {
        packMode5Solid(blk, pixels[0]);
        return;
    }

    // Use modes 4/5 if a single channel is very strongly decorrelated.
    var desired_dp_chan: i32 = -1;
    if ((flags & Flags.use_dual_plane_rgb) != 0 and block_max_var >= dp_block_var_thresh) {
        desired_dp_chan = chooseRgbDpChan(icov[0], icov[3], icov[5], icov[1], icov[2], icov[4], strong_corr_thresh);
    }

    if ((flags & Flags.use_trivial_mode6) != 0 and desired_dp_chan == -1 and block_max_var < trivial_block_thresh_rgb) {
        const lh = trivialMinMax(pixels, false);
        const e = mode6EpFromPixels(pixels, lh[0], lh[1], flags, false);
        var w: [16]u8 = undefined;
        _ = evalMode6(false, false, pixels, &w, e);
        encodeMode6Ep(blk, e, false, &w);
        return;
    }

    const cov = covToFloat(6, icov);
    const sc: f32 = 1.0 / @as(f32, @floatFromInt(block_max_var));
    const alt = altAxis3(cov, sc);

    // need_sse_estimates must be correct, or subtle mode selection issues occur.
    const need_sse_estimates = (flags & Flags.use_2subsets_rgb) != 0 or desired_dp_chan >= 0;

    // A rough, high mode 6 SSE estimate. Other modes must beat it.
    var mode6_ortho_ratio: f32 = 0;
    const mode6_slam_to_line_sse_est: f32 = if (need_sse_estimates) estimateSlamToLineSse3(cov, alt[0], alt[1], alt[2], &mode6_ortho_ratio) else 0;
    const mode6_sse_est: f32 = if (need_sse_estimates) (mode6_slam_to_line_sse_est + analyticalQuantEstSse(128, 16, 3, st.spans, 1.0, 16)) else 0;

    // Prefer 2/3 subsets over dual plane.
    if ((flags & Flags.use_2subsets_rgb) != 0 and block_max_var >= min_block_max_var_23subsets and mode6_ortho_ratio > ortho_ratio_23subset_ratio_thresh) {
        if (mode6_slam_to_line_sse_est >= high_ortho_energy_thresh) {
            if ((flags & Flags.use_3subsets_rgb) != 0 and block_max_var >= min_block_max_var_3subsets) {
                var mode0_or_2_sse_est: f32 = 1e+9;
                if (packMode0or2(blk, pixels, alt[0], alt[1], alt[2], st.mean[0], st.mean[1], st.mean[2], mode6_sse_est, flags, &mode0_or_2_sse_est, null)) {
                    var mode1_or_3_sse_est: f32 = 1e+9;
                    var temp: Block = undefined;
                    if (packMode1or3(&temp, pixels, alt[0], alt[1], alt[2], st.mean[0], st.mean[1], st.mean[2], mode0_or_2_sse_est, flags, &mode1_or_3_sse_est, null)) {
                        blk.* = temp;
                    }
                    return;
                }
            }
            if (packMode1or3(blk, pixels, alt[0], alt[1], alt[2], st.mean[0], st.mean[1], st.mean[2], mode6_sse_est, flags, null, null))
                return;
        }
    }

    // Use dual plane over mode 6.
    if (desired_dp_chan >= 0) {
        if (packMode4or5(blk, pixels, @intCast(desired_dp_chan), mode6_sse_est, null, null))
            return;
    }

    const lh = projMinMax(3, pixels, intAxis3(alt));
    var e = mode6EpFromPixels(pixels, lh[0], lh[1], flags, false);

    var w: [16]u8 = undefined;
    _ = evalMode6(false, false, pixels, &w, e);

    var xl: [3]f32 = undefined;
    var xh: [3]f32 = undefined;
    const totals = [3]f32{ @floatFromInt(st.total[0]), @floatFromInt(st.total[1]), @floatFromInt(st.total[2]) };
    if (computeLsEndpoints(3, 0, pixels, &w, &ls_tab4, totals, &xl, &xh)) {
        e = mode6EpFromLs(.{ xl[0], xl[1], xl[2], 0 }, .{ xh[0], xh[1], xh[2], 0 }, flags, false);
        _ = evalMode6(false, false, pixels, &w, e);
    }

    encodeMode6Ep(blk, e, false, &w);
}

/// Partially analytical RGB encoder. Measures the real SSE of candidates. Returns the block SSE.
pub fn packRgbPartialAnalytical(blk: *Block, pixels: *const Pixels, flags: u32) u32 {
    if (isSolid(pixels)) {
        packMode5Solid(blk, pixels[0]);
        return 0;
    }

    const st = rgbStats(pixels);
    const icov = st.icov;
    const block_max_var = st.block_max_var;

    if (block_max_var == 0) {
        packMode5Solid(blk, pixels[0]);
        return 0;
    }

    const non_analytical = (flags & Flags.non_analytical_rgb) != 0;
    if (non_analytical) std.debug.assert((flags & Flags.partially_analytical_rgb) != 0);

    var desired_dp_chan: i32 = -1;
    if ((flags & Flags.use_dual_plane_rgb) != 0 and
        ((!non_analytical and block_max_var >= dp_block_var_thresh) or (non_analytical and block_max_var >= @divTrunc(dp_block_var_thresh, 2))))
    {
        const corr_thresh: f32 = if (non_analytical) 0.999 else strong_corr_thresh;
        desired_dp_chan = chooseRgbDpChan(icov[0], icov[3], icov[5], icov[1], icov[2], icov[4], corr_thresh);
    }

    if ((flags & Flags.use_trivial_mode6) != 0 and desired_dp_chan == -1 and block_max_var < trivial_block_thresh_rgb) {
        const lh = trivialMinMax(pixels, false);
        const e = mode6EpFromPixels(pixels, lh[0], lh[1], flags, false);
        var w: [16]u8 = undefined;
        const sse = evalMode6(false, true, pixels, &w, e);
        encodeMode6Ep(blk, e, false, &w);
        if (std.debug.runtime_safety) std.debug.assert(calcSse(blk, pixels) == sse);
        return sse;
    }

    const cov = covToFloat(6, icov);
    const sc: f32 = 1.0 / @as(f32, @floatFromInt(block_max_var));
    const alt = altAxis3(cov, sc);

    const lh = projMinMax(3, pixels, intAxis3(alt));
    var e = mode6EpFromPixels(pixels, lh[0], lh[1], flags, false);

    var cur_weights: [16]u8 = undefined;
    var mode6_actual_sse = evalMode6(false, true, pixels, &cur_weights, e);

    if (mode6_actual_sse != 0) {
        var xl: [3]f32 = undefined;
        var xh: [3]f32 = undefined;
        const totals = [3]f32{ @floatFromInt(st.total[0]), @floatFromInt(st.total[1]), @floatFromInt(st.total[2]) };
        if (computeLsEndpoints(3, 0, pixels, &cur_weights, &ls_tab4, totals, &xl, &xh)) {
            const trial = mode6EpFromLs(.{ xl[0], xl[1], xl[2], 0 }, .{ xh[0], xh[1], xh[2], 0 }, flags, false);
            var trial_weights: [16]u8 = undefined;
            const trial_sse = evalMode6(false, true, pixels, &trial_weights, trial);
            if (trial_sse < mode6_actual_sse) {
                mode6_actual_sse = trial_sse;
                cur_weights = trial_weights;
                e = trial;
            }
        }
    }

    var mode02_sse: u32 = uint32_max;
    var mode02_block: Block = undefined;
    var mode13_sse: u32 = uint32_max;
    var mode13_block: Block = undefined;
    var mode45_sse: u32 = uint32_max;
    var mode45_block: Block = undefined;

    const mean = st.mean;
    if (mode6_actual_sse != 0) {
        if (non_analytical) {
            // No gates: very expensive.
            if ((flags & Flags.use_2subsets_rgb) != 0) {
                if ((flags & Flags.use_3subsets_rgb) != 0) {
                    _ = packMode0or2(&mode02_block, pixels, alt[0], alt[1], alt[2], mean[0], mean[1], mean[2], 1e+9, flags, null, &mode02_sse);
                }
                _ = packMode1or3(&mode13_block, pixels, alt[0], alt[1], alt[2], mean[0], mean[1], mean[2], 1e+9, flags, null, &mode13_sse);
            }
            if ((flags & Flags.use_dual_plane_rgb) != 0) {
                const chan: u32 = if (desired_dp_chan >= 0) @intCast(desired_dp_chan) else 1;
                _ = packMode4or5(&mode45_block, pixels, chan, 1e+9, null, &mode45_sse);
            }
        } else {
            var mode6_ortho_ratio: f32 = undefined;
            const mode6_slam_to_line_sse_est = estimateSlamToLineSse3(cov, alt[0], alt[1], alt[2], &mode6_ortho_ratio);

            if ((flags & Flags.use_2subsets_rgb) != 0 and block_max_var >= min_block_max_var_23subsets and mode6_ortho_ratio > ortho_ratio_23subset_ratio_thresh) {
                if (mode6_slam_to_line_sse_est >= high_ortho_energy_thresh) {
                    if ((flags & Flags.use_3subsets_rgb) != 0 and block_max_var >= min_block_max_var_3subsets) {
                        _ = packMode0or2(&mode02_block, pixels, alt[0], alt[1], alt[2], mean[0], mean[1], mean[2], 1e+9, flags, null, &mode02_sse);
                    }
                    _ = packMode1or3(&mode13_block, pixels, alt[0], alt[1], alt[2], mean[0], mean[1], mean[2], 1e+9, flags, null, &mode13_sse);
                }
            }

            if (desired_dp_chan >= 0) {
                std.debug.assert((flags & Flags.use_dual_plane_rgb) != 0);
                _ = packMode4or5(&mode45_block, pixels, @intCast(desired_dp_chan), 1e+9, null, &mode45_sse);
            }
        }
    }

    const best = @min(@min(mode6_actual_sse, mode02_sse), @min(mode13_sse, mode45_sse));

    if (mode6_actual_sse == best) {
        encodeMode6Ep(blk, e, false, &cur_weights);
    } else if (mode45_sse != uint32_max and best == mode45_sse) {
        blk.* = mode45_block;
    } else if (mode02_sse != uint32_max and best == mode02_sse) {
        blk.* = mode02_block;
    } else if (mode13_sse != uint32_max and best == mode13_sse) {
        blk.* = mode13_block;
    } else {
        unreachable;
    }

    if (std.debug.runtime_safety) std.debug.assert(calcSse(blk, pixels) == best);
    return best;
}

//--------------------------------------------------------------------------------------------
// RGBA block encoders

const RgbaStats = struct {
    total: [4]i32,
    spans: [4]i32,
    mean: [4]i32,
    icov: [10]i32,
    block_max_var: i32,
};

fn rgbaStats(pixels: *const Pixels) RgbaStats {
    var total = [4]i32{ 0, 0, 0, 0 };
    var mn = [4]i32{ 255, 255, 255, 255 };
    var mx = [4]i32{ 0, 0, 0, 0 };
    for (0..16) |i| {
        inline for (0..4) |c| {
            const v = px(pixels, i, c);
            total[c] += v;
            mn[c] = @min(mn[c], v);
            mx[c] = @max(mx[c], v);
        }
    }
    const mean = [4]i32{ (total[0] + 8) >> 4, (total[1] + 8) >> 4, (total[2] + 8) >> 4, (total[3] + 8) >> 4 };
    const icov = covariance4(pixels, mean);
    return .{
        .total = total,
        .spans = .{ mx[0] - mn[0], mx[1] - mn[1], mx[2] - mn[2], mx[3] - mn[3] },
        .mean = mean,
        .icov = icov,
        .block_max_var = max4i(icov[0], icov[4], icov[7], icov[9]),
    };
}

/// Dual-plane channel for RGBA blocks. Prefers alpha, then checks RGB. Returns -1 if none.
fn chooseRgbaDpChan(icov4: [10]i32, allow_rgb: bool, rgb_corr_thresh: f32) i32 {
    const r_var: f32 = @floatFromInt(icov4[0]);
    const g_var: f32 = @floatFromInt(icov4[4]);
    const b_var: f32 = @floatFromInt(icov4[7]);
    const a_var: f32 = @floatFromInt(icov4[9]);

    if (icov4[9] > 0) {
        const p_03: f32 = if (icov4[0] != 0) @abs(@as(f32, @floatFromInt(icov4[3])) / @sqrt(r_var * a_var)) else 1.0;
        const p_13: f32 = if (icov4[4] != 0) @abs(@as(f32, @floatFromInt(icov4[6])) / @sqrt(g_var * a_var)) else 1.0;
        const p_23: f32 = if (icov4[7] != 0) @abs(@as(f32, @floatFromInt(icov4[8])) / @sqrt(b_var * a_var)) else 1.0;
        if (min3f(p_03, p_13, p_23) < alpha_decorr_threshold) return 3;
    }

    if (!allow_rgb) return -1;
    return chooseRgbDpChan(icov4[0], icov4[4], icov4[7], icov4[1], icov4[2], icov4[5], rgb_corr_thresh);
}

/// Four normalized power iterations from the diagonal.
fn principalAxis4(cov4: [10]f32, block_max_var4: i32) [4]f32 {
    const sc4: f32 = if (block_max_var4 != 0) (1.0 / @as(f32, @floatFromInt(block_max_var4))) else 0;
    var wx = sc4 * cov4[0];
    var wy = sc4 * cov4[4];
    var wz = sc4 * cov4[7];
    var wa = sc4 * cov4[9];

    var x1: f32 = undefined;
    var y1: f32 = undefined;
    var z1: f32 = undefined;
    var w1: f32 = undefined;
    for (0..4) |_| {
        x1 = cov4[0] * wx + cov4[1] * wy + cov4[2] * wz + cov4[3] * wa;
        y1 = cov4[1] * wx + cov4[4] * wy + cov4[5] * wz + cov4[6] * wa;
        z1 = cov4[2] * wx + cov4[5] * wy + cov4[7] * wz + cov4[8] * wa;
        w1 = cov4[3] * wx + cov4[6] * wy + cov4[8] * wz + cov4[9] * wa;

        var t = @sqrt(x1 * x1 + y1 * y1 + z1 * z1 + w1 * w1);
        if (t > small_float_val) {
            t = 1.0 / t;
            x1 *= t;
            y1 *= t;
            z1 *= t;
            w1 *= t;
        } else {
            x1 = 0.25;
            y1 = 0.25;
            z1 = 0.25;
            w1 = 0.25;
        }
        wx = x1;
        wy = y1;
        wz = z1;
        wa = w1;
    }
    return .{ x1, y1, z1, w1 };
}

/// Fully analytical RGBA encoder. Use it only for blocks that have alpha.
pub fn packRgbaAnalytical(blk: *Block, pixels: *const Pixels, flags: u32) void {
    if (isSolid(pixels)) {
        packMode5Solid(blk, pixels[0]);
        return;
    }

    const st = rgbaStats(pixels);
    const icov4 = st.icov;
    const block_max_var4 = st.block_max_var;
    std.debug.assert(block_max_var4 != 0);

    var desired_dp_chan: i32 = -1;
    if ((flags & Flags.use_dual_plane_rgba) != 0 and block_max_var4 >= dp_block_var_thresh_rgba) {
        desired_dp_chan = chooseRgbaDpChan(icov4, (flags & Flags.disable_rgb_dual_plane) == 0, strong_decorr_thresh_rgba);
    }

    if ((flags & Flags.use_trivial_mode6) != 0 and desired_dp_chan == -1 and block_max_var4 < trivial_block_thresh_rgba) {
        const lh = trivialMinMax(pixels, true);
        const e = mode6EpFromPixels(pixels, lh[0], lh[1], flags, true);
        var w: [16]u8 = undefined;
        _ = evalMode6(true, false, pixels, &w, e);
        encodeMode6Ep(blk, e, true, &w);
        return;
    }

    const cov4 = covToFloat(10, icov4);
    const axis = principalAxis4(cov4, block_max_var4);

    var mode6_ortho_ratio: f32 = undefined;
    const mode6_slam_to_line_sse_est = estimateSlamToLineSse4(cov4, axis[0], axis[1], axis[2], axis[3], &mode6_ortho_ratio);
    const mode6_sse_est = mode6_slam_to_line_sse_est + analyticalQuantEstSse(128, 16, 4, st.spans, 1.0, 16);

    var mode45_sse_est: f32 = 1e+9;
    var mode7_sse_est: f32 = 1e+9;

    var mode45_block: Block = undefined;
    const mode45_valid = if (desired_dp_chan >= 0) packMode4or5(&mode45_block, pixels, @intCast(desired_dp_chan), mode6_sse_est, &mode45_sse_est, null) else false;

    var mode7_block: Block = undefined;
    var mode7_valid = false;

    if ((flags & Flags.use_2subsets_rgba) != 0 and block_max_var4 >= min_block_max_var_23subsets_rgba and mode6_ortho_ratio > ortho_ratio_23subset_ratio_thresh_rgba) {
        if (mode6_slam_to_line_sse_est >= high_ortho_energy_thresh_rgba) {
            mode7_valid = packMode7(&mode7_block, pixels, axis[0], axis[1], axis[2], axis[3], st.mean[0], st.mean[1], st.mean[2], st.mean[3], mode6_sse_est, flags, &mode7_sse_est, null);
        }
    }

    if (mode45_sse_est < mode7_sse_est and mode45_sse_est < mode6_sse_est) {
        std.debug.assert(mode45_valid);
        blk.* = mode45_block;
        return;
    } else if (mode7_sse_est < mode45_sse_est and mode7_sse_est < mode6_sse_est) {
        std.debug.assert(mode7_valid);
        blk.* = mode7_block;
        return;
    }

    // Fall back to mode 6.
    const lh = projMinMax(4, pixels, intAxis4(axis));
    var e = mode6EpFromPixels(pixels, lh[0], lh[1], flags, true);

    var w: [16]u8 = undefined;
    _ = evalMode6(true, false, pixels, &w, e);

    var xl: [4]f32 = undefined;
    var xh: [4]f32 = undefined;
    const totals = [4]f32{ @floatFromInt(st.total[0]), @floatFromInt(st.total[1]), @floatFromInt(st.total[2]), @floatFromInt(st.total[3]) };
    if (computeLsEndpoints(4, 0, pixels, &w, &ls_tab4, totals, &xl, &xh)) {
        e = mode6EpFromLs(xl, xh, flags, true);
        _ = evalMode6(true, false, pixels, &w, e);
    }

    encodeMode6Ep(blk, e, true, &w);
}

/// Partially analytical RGBA encoder. Measures the real SSE of candidates. Returns the block SSE.
pub fn packRgbaPartialAnalytical(blk: *Block, pixels: *const Pixels, flags: u32) u32 {
    if (isSolid(pixels)) {
        packMode5Solid(blk, pixels[0]);
        return 0;
    }

    const st = rgbaStats(pixels);
    const icov4 = st.icov;
    const block_max_var4 = st.block_max_var;
    std.debug.assert(block_max_var4 != 0);

    const non_analytical = (flags & Flags.non_analytical_rgba) != 0;
    if (non_analytical) std.debug.assert((flags & Flags.partially_analytical_rgba) != 0);

    var desired_dp_chan: i32 = -1;
    if ((flags & Flags.use_dual_plane_rgba) != 0 and
        ((!non_analytical and block_max_var4 >= dp_block_var_thresh_rgba) or (non_analytical and block_max_var4 > 16)))
    {
        // Upstream ignores disable_rgb_dual_plane on this path.
        const thresh: f32 = if (non_analytical) 0.999 else strong_decorr_thresh_rgba;
        desired_dp_chan = chooseRgbaDpChan(icov4, true, thresh);
    }

    if ((flags & Flags.use_trivial_mode6) != 0 and desired_dp_chan == -1 and block_max_var4 < trivial_block_thresh_rgba) {
        const lh = trivialMinMax(pixels, true);
        const e = mode6EpFromPixels(pixels, lh[0], lh[1], flags, true);
        var w: [16]u8 = undefined;
        const sse = evalMode6(true, true, pixels, &w, e);
        encodeMode6Ep(blk, e, true, &w);
        if (std.debug.runtime_safety) std.debug.assert(calcSse(blk, pixels) == sse);
        return sse;
    }

    const cov4 = covToFloat(10, icov4);
    const axis = principalAxis4(cov4, block_max_var4);

    const lh = projMinMax(4, pixels, intAxis4(axis));
    var e = mode6EpFromPixels(pixels, lh[0], lh[1], flags, true);

    var cur_weights: [16]u8 = undefined;
    var mode6_actual_sse = evalMode6(true, true, pixels, &cur_weights, e);

    if (mode6_actual_sse != 0) {
        var xl: [4]f32 = undefined;
        var xh: [4]f32 = undefined;
        const totals = [4]f32{ @floatFromInt(st.total[0]), @floatFromInt(st.total[1]), @floatFromInt(st.total[2]), @floatFromInt(st.total[3]) };
        if (computeLsEndpoints(4, 0, pixels, &cur_weights, &ls_tab4, totals, &xl, &xh)) {
            const trial = mode6EpFromLs(xl, xh, flags, true);
            var trial_weights: [16]u8 = undefined;
            const trial_sse = evalMode6(true, true, pixels, &trial_weights, trial);
            if (trial_sse < mode6_actual_sse) {
                mode6_actual_sse = trial_sse;
                cur_weights = trial_weights;
                e = trial;
            }
        }
    }

    var mode7_sse: u32 = uint32_max;
    var mode7_block: Block = undefined;
    var mode45_sse: u32 = uint32_max;
    var mode45_block: Block = undefined;

    const mean = st.mean;
    if (mode6_actual_sse != 0) {
        if (non_analytical) {
            // No gates: very expensive.
            if ((flags & Flags.use_2subsets_rgba) != 0) {
                _ = packMode7(&mode7_block, pixels, axis[0], axis[1], axis[2], axis[3], mean[0], mean[1], mean[2], mean[3], 1e+9, flags, null, &mode7_sse);
            }
            if ((flags & Flags.use_dual_plane_rgba) != 0) {
                const chan: u32 = if (desired_dp_chan >= 0) @intCast(desired_dp_chan) else 3;
                _ = packMode4or5(&mode45_block, pixels, chan, 1e+9, null, &mode45_sse);
            }
        } else {
            var mode6_ortho_ratio: f32 = undefined;
            const mode6_slam_to_line_sse_est = estimateSlamToLineSse4(cov4, axis[0], axis[1], axis[2], axis[3], &mode6_ortho_ratio);

            if ((flags & Flags.use_2subsets_rgba) != 0 and block_max_var4 >= min_block_max_var_23subsets_rgba and mode6_ortho_ratio > ortho_ratio_23subset_ratio_thresh_rgba) {
                if (mode6_slam_to_line_sse_est >= high_ortho_energy_thresh_rgba) {
                    _ = packMode7(&mode7_block, pixels, axis[0], axis[1], axis[2], axis[3], mean[0], mean[1], mean[2], mean[3], 1e+9, flags, null, &mode7_sse);
                }
            }

            if (desired_dp_chan >= 0)
                _ = packMode4or5(&mode45_block, pixels, @intCast(desired_dp_chan), 1e+9, null, &mode45_sse);
        }
    }

    const best = @min(mode6_actual_sse, @min(mode45_sse, mode7_sse));

    if (mode45_sse != uint32_max and best == mode45_sse) {
        blk.* = mode45_block;
    } else if (mode7_sse != uint32_max and best == mode7_sse) {
        blk.* = mode7_block;
    } else {
        std.debug.assert(mode6_actual_sse == best);
        encodeMode6Ep(blk, e, true, &cur_weights);
    }

    if (std.debug.runtime_safety) std.debug.assert(calcSse(blk, pixels) == best);
    return best;
}

//--------------------------------------------------------------------------------------------
// Public entry points

/// Encodes one 4x4 block. Selects the RGB or RGBA path from the alpha values.
/// Returns the block SSE for the partially analytical paths, else 0.
pub fn packAuto(blk: *Block, pixels: *const Pixels, flags: u32) u32 {
    for (pixels) |p| {
        if (p[3] < 255) {
            if ((flags & Flags.partially_analytical_rgba) != 0) return packRgbaPartialAnalytical(blk, pixels, flags);
            packRgbaAnalytical(blk, pixels, flags);
            return 0;
        }
    }
    return packRgb(blk, pixels, flags);
}

/// Encodes one 4x4 block that has no alpha. Alpha values are ignored.
/// Returns the block SSE for the partially analytical path, else 0.
pub fn packRgb(blk: *Block, pixels: *const Pixels, flags: u32) u32 {
    if ((flags & Flags.partially_analytical_rgb) != 0) return packRgbPartialAnalytical(blk, pixels, flags);
    packRgbAnalytical(blk, pixels, flags);
    return 0;
}

/// Sum of squared RGBA errors between a BC7 block and the source pixels.
/// Returns maxInt(u32) if the block is not valid BC7.
pub fn calcSse(blk: *const Block, pixels: *const Pixels) u32 {
    const unpacked = decoder.decode(blk) orelse return uint32_max;
    var sse: u32 = 0;
    for (0..16) |i| {
        inline for (0..4) |c| {
            const d = @as(i32, pixels[i][c]) - @as(i32, unpacked[i][c]);
            sse += @intCast(d * d);
        }
    }
    return sse;
}
