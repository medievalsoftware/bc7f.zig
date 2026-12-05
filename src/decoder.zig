//! Reference BC7 block decoder (all 8 modes). Used to measure encoder error and in tests.

const std = @import("std");
const tables = @import("tables.zig");

const ModeInfo = struct {
    subsets: u32,
    partition_bits: u32,
    rotation_bits: u32,
    index_sel_bits: u32,
    color_bits: u32,
    alpha_bits: u32,
    endpoint_pbits: u32,
    shared_pbits: u32,
    index_bits: u32,
    index_bits2: u32,
};

const modes = [8]ModeInfo{
    .{ .subsets = 3, .partition_bits = 4, .rotation_bits = 0, .index_sel_bits = 0, .color_bits = 4, .alpha_bits = 0, .endpoint_pbits = 1, .shared_pbits = 0, .index_bits = 3, .index_bits2 = 0 },
    .{ .subsets = 2, .partition_bits = 6, .rotation_bits = 0, .index_sel_bits = 0, .color_bits = 6, .alpha_bits = 0, .endpoint_pbits = 0, .shared_pbits = 1, .index_bits = 3, .index_bits2 = 0 },
    .{ .subsets = 3, .partition_bits = 6, .rotation_bits = 0, .index_sel_bits = 0, .color_bits = 5, .alpha_bits = 0, .endpoint_pbits = 0, .shared_pbits = 0, .index_bits = 2, .index_bits2 = 0 },
    .{ .subsets = 2, .partition_bits = 6, .rotation_bits = 0, .index_sel_bits = 0, .color_bits = 7, .alpha_bits = 0, .endpoint_pbits = 1, .shared_pbits = 0, .index_bits = 2, .index_bits2 = 0 },
    .{ .subsets = 1, .partition_bits = 0, .rotation_bits = 2, .index_sel_bits = 1, .color_bits = 5, .alpha_bits = 6, .endpoint_pbits = 0, .shared_pbits = 0, .index_bits = 2, .index_bits2 = 3 },
    .{ .subsets = 1, .partition_bits = 0, .rotation_bits = 2, .index_sel_bits = 0, .color_bits = 7, .alpha_bits = 8, .endpoint_pbits = 0, .shared_pbits = 0, .index_bits = 2, .index_bits2 = 2 },
    .{ .subsets = 1, .partition_bits = 0, .rotation_bits = 0, .index_sel_bits = 0, .color_bits = 7, .alpha_bits = 7, .endpoint_pbits = 1, .shared_pbits = 0, .index_bits = 4, .index_bits2 = 0 },
    .{ .subsets = 2, .partition_bits = 6, .rotation_bits = 0, .index_sel_bits = 0, .color_bits = 5, .alpha_bits = 5, .endpoint_pbits = 1, .shared_pbits = 0, .index_bits = 2, .index_bits2 = 0 },
};

const BitReader = struct {
    bits: u128,
    ofs: u8 = 0,

    fn read(self: *BitReader, n: u32) u32 {
        if (n == 0) return 0;
        const v: u32 = @truncate((self.bits >> @intCast(self.ofs)) & ((@as(u128, 1) << @intCast(n)) - 1));
        self.ofs += @intCast(n);
        return v;
    }
};

fn weightsFor(bits: u32) []const u32 {
    return switch (bits) {
        2 => &tables.weights2,
        3 => &tables.weights3,
        4 => &tables.weights4,
        else => unreachable,
    };
}

fn interp(l: u32, h: u32, w: u32) u8 {
    return @intCast((l * (64 - w) + h * w + 32) >> 6);
}

/// Expands an n-bit value to 8 bits by bit replication.
fn expand(v: u32, n: u32) u32 {
    if (n >= 8) return v;
    return (v << @intCast(8 - n)) | (v >> @intCast(2 * n - 8));
}

fn isAnchor(i: usize, subsets: u32, part: u32) bool {
    if (i == 0) return true;
    return switch (subsets) {
        2 => i == tables.anchor_second_subset[part],
        3 => i == tables.anchor_third_subset_1[part] or i == tables.anchor_third_subset_2[part],
        else => false,
    };
}

/// Decodes one BC7 block to 16 RGBA texels. Returns null for the reserved mode (first byte 0).
pub fn decode(blk: *const [16]u8) ?[16][4]u8 {
    var br = BitReader{ .bits = std.mem.readInt(u128, blk, .little) };

    const mode: u32 = @ctz(blk[0]);
    if (mode >= 8) return null;
    _ = br.read(mode + 1);
    const mi = modes[mode];

    const part = br.read(mi.partition_bits);
    const rotation = br.read(mi.rotation_bits);
    const index_sel = br.read(mi.index_sel_bits);

    // ep[subset * 2 + {0: low, 1: high}][channel]
    var ep: [6][4]u32 = undefined;
    for (0..3) |c| {
        for (0..mi.subsets * 2) |e| ep[e][c] = br.read(mi.color_bits);
    }
    for (0..mi.subsets * 2) |e| ep[e][3] = if (mi.alpha_bits != 0) br.read(mi.alpha_bits) else 255;

    var pbits: [6]u32 = .{ 0, 0, 0, 0, 0, 0 };
    if (mi.endpoint_pbits != 0) {
        for (0..mi.subsets * 2) |e| pbits[e] = br.read(1);
    } else if (mi.shared_pbits != 0) {
        for (0..mi.subsets) |s| {
            const p = br.read(1);
            pbits[s * 2] = p;
            pbits[s * 2 + 1] = p;
        }
    }

    const has_pbits = mi.endpoint_pbits != 0 or mi.shared_pbits != 0;
    for (0..mi.subsets * 2) |e| {
        for (0..4) |c| {
            const bits = if (c == 3) mi.alpha_bits else mi.color_bits;
            if (bits == 0) continue;
            if (has_pbits) {
                ep[e][c] = expand((ep[e][c] << 1) | pbits[e], bits + 1);
            } else {
                ep[e][c] = expand(ep[e][c], bits);
            }
        }
    }

    var idx: [16]u32 = undefined;
    for (0..16) |i| idx[i] = br.read(mi.index_bits - @intFromBool(isAnchor(i, mi.subsets, part)));
    var idx2: [16]u32 = undefined;
    if (mi.index_bits2 != 0) {
        for (0..16) |i| idx2[i] = br.read(mi.index_bits2 - @intFromBool(i == 0));
    }
    std.debug.assert(br.ofs == 128);

    const part_map: ?*const [16]u8 = switch (mi.subsets) {
        2 => tables.partition2[part * 16 ..][0..16],
        3 => tables.partition3[part * 16 ..][0..16],
        else => null,
    };

    var out: [16][4]u8 = undefined;
    for (0..16) |i| {
        const s: usize = if (part_map) |m| m[i] else 0;
        const lo = ep[s * 2];
        const hi = ep[s * 2 + 1];

        var color_idx = idx[i];
        var color_bits = mi.index_bits;
        var alpha_idx = idx[i];
        var alpha_bits = mi.index_bits;
        if (mi.index_bits2 != 0) {
            if (index_sel == 0) {
                alpha_idx = idx2[i];
                alpha_bits = mi.index_bits2;
            } else {
                color_idx = idx2[i];
                color_bits = mi.index_bits2;
            }
        }

        const cw = weightsFor(color_bits)[color_idx];
        const aw = weightsFor(alpha_bits)[alpha_idx];
        var p: [4]u8 = .{
            interp(lo[0], hi[0], cw),
            interp(lo[1], hi[1], cw),
            interp(lo[2], hi[2], cw),
            if (mi.alpha_bits != 0) interp(lo[3], hi[3], aw) else 255,
        };
        if (rotation != 0) {
            const t = p[3];
            p[3] = p[rotation - 1];
            p[rotation - 1] = t;
        }
        out[i] = p;
    }
    return out;
}

test "decode mode 6 solid gray" {
    // Mode 6, all endpoints 64 with p-bits 0 -> 128, weights 0.
    var blk: [16]u8 = @splat(0);
    var x: u128 = 0b1000000;
    var ofs: u7 = 7;
    for (0..8) |_| {
        x |= @as(u128, 64) << ofs;
        ofs += 7;
    }
    std.mem.writeInt(u128, &blk, x, .little);
    const px = decode(&blk).?;
    for (px) |p| try std.testing.expectEqual([4]u8{ 128, 128, 128, 128 }, p);
}

test "decode reserved mode" {
    const blk: [16]u8 = @splat(0);
    try std.testing.expect(decode(&blk) == null);
}
