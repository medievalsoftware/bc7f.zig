//! Pure Zig port of the bc7f analytical real-time BC7 encoder from basis_universal.

const std = @import("std");

pub const bc7f = @import("bc7f.zig");
pub const decoder = @import("decoder.zig");

pub const Color = bc7f.Color;
pub const Pixels = bc7f.Pixels;
pub const Block = bc7f.Block;
pub const Flags = bc7f.Flags;

pub const packAuto = bc7f.packAuto;
pub const packRgb = bc7f.packRgb;
pub const packRgbAnalytical = bc7f.packRgbAnalytical;
pub const packRgbPartialAnalytical = bc7f.packRgbPartialAnalytical;
pub const packRgbaAnalytical = bc7f.packRgbaAnalytical;
pub const packRgbaPartialAnalytical = bc7f.packRgbaPartialAnalytical;
pub const calcSse = bc7f.calcSse;
pub const decode = decoder.decode;

/// Encodes one 4x4 block of RGBA8 texels (row-major) and returns the BC7 block.
pub fn encodeBlock(pixels: *const Pixels, flags: u32) Block {
    var blk: Block = undefined;
    _ = bc7f.packAuto(&blk, pixels, flags);
    return blk;
}

/// Encodes a tightly packed RGBA8 image. `out` must hold ceil(w/4) * ceil(h/4) blocks in
/// row-major block order. Edge blocks repeat the last row and column.
pub fn encodeImage(rgba: []const u8, width: usize, height: usize, out: []Block, flags: u32) void {
    std.debug.assert(rgba.len >= width * height * 4);
    const bw = (width + 3) / 4;
    const bh = (height + 3) / 4;
    std.debug.assert(out.len >= bw * bh);

    for (0..bh) |by| {
        for (0..bw) |bx| {
            var px: Pixels = undefined;
            for (0..4) |y| {
                const sy = @min(by * 4 + y, height - 1);
                for (0..4) |x| {
                    const sx = @min(bx * 4 + x, width - 1);
                    const o = (sy * width + sx) * 4;
                    px[y * 4 + x] = rgba[o..][0..4].*;
                }
            }
            _ = bc7f.packAuto(&out[by * bw + bx], &px, flags);
        }
    }
}

test {
    _ = decoder;
    _ = @import("tests.zig");
}
