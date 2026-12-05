//! Compares the Zig bc7f port with output from tools/refcheck/ref.cpp.

const std = @import("std");
const bc7 = @import("bc7f");
const F = bc7.Flags;

pub const presets = [_]u32{
    F.default_fastest,
    F.default_faster,
    F.default_fast,
    F.default,
    F.default_partially_analytical,
    F.default_non_analytical,
    F.default | F.astc_compatible,
    F.default & ~(F.pbit_opt | F.pbit_opt_mode6),
    F.default_partially_analytical & ~(F.pbit_opt | F.pbit_opt_mode6),
    F.default | F.disable_rgb_dual_plane,
    F.default_non_analytical & ~(F.pbit_opt | F.pbit_opt_mode6),
    F.default_partially_analytical | F.astc_compatible,
};

pub fn main(init: std.process.Init) !void {
    const gpa = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len >= 2 and std.mem.eql(u8, args[1], "flags")) {
        var buf: [4096]u8 = undefined;
        var w = std.Io.File.stdout().writer(io, &buf);
        for (presets) |p| try w.interface.print("{d} ", .{p});
        try w.interface.print("\n", .{});
        try w.interface.flush();
        return;
    }
    const cwd = std.Io.Dir.cwd();
    const blocks = try cwd.readFileAlloc(io, args[1], gpa, .unlimited);
    defer gpa.free(blocks);
    const ref = try cwd.readFileAlloc(io, args[2], gpa, .unlimited);
    defer gpa.free(ref);
    const n = blocks.len / 64;
    std.debug.assert(ref.len == n * 20 * presets.len);

    var total_bad: usize = 0;
    for (presets, 0..) |flags, pi| {
        var bad: usize = 0;
        var bad_ret: usize = 0;
        for (0..n) |i| {
            const px: *const bc7.Pixels = @ptrCast(blocks[i * 64 ..][0..64]);
            var blk: bc7.Block = undefined;
            const r = bc7.packAuto(&blk, px, flags);
            const o = (pi * n + i) * 20;
            const ref_blk = ref[o..][0..16];
            const ref_r = std.mem.readInt(u32, ref[o + 16 ..][0..4], .little);
            if (!std.mem.eql(u8, &blk, ref_blk)) {
                if (bad < 3) std.debug.print("  preset {d} flags=0x{x} block {d}: zig={x} ref={x} px={any}\n", .{ pi, flags, i, blk, ref_blk.*, px.* });
                bad += 1;
            } else if (r != ref_r) {
                bad_ret += 1;
            }
        }
        std.debug.print("preset {d:2} flags=0x{x:0>4}: {d} blocks, {d} block mismatches, {d} return mismatches\n", .{ pi, flags, n, bad, bad_ret });
        total_bad += bad + bad_ret;
    }
    std.debug.print("TOTAL MISMATCHES: {d}\n", .{total_bad});
    if (total_bad != 0) std.process.exit(1);
}
