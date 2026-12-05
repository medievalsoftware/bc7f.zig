//! Benchmarks the Zig bc7f port and compares it with the upstream C++ encoder.
//!   zbench flags                 Print the preset flag values for bench.cpp.
//!   zbench <blocks.bin> <reps> <ref_out.bin> [<label>=<timings.txt>...]
//! ref_out.bin and the timings files come from `bench run`. The output must be bit-exact
//! with ref_out.bin, so the quality columns apply to both encoders.

const std = @import("std");
const bc7 = @import("bc7f");
const F = bc7.Flags;

const Preset = struct { name: []const u8, flags: u32 };

const presets = [_]Preset{
    .{ .name = "default_fastest", .flags = F.default_fastest },
    .{ .name = "default_faster", .flags = F.default_faster },
    .{ .name = "default_fast", .flags = F.default_fast },
    .{ .name = "default", .flags = F.default },
    .{ .name = "default_partially_analytical", .flags = F.default_partially_analytical },
    .{ .name = "default_non_analytical", .flags = F.default_non_analytical },
};

const Ref = struct { label: []const u8, ns: [presets.len]f64 };

fn psnr(sse: u64, samples: u64) f64 {
    if (sse == 0) return std.math.inf(f64);
    const mse = @as(f64, @floatFromInt(sse)) / @as(f64, @floatFromInt(samples));
    return 10.0 * std.math.log10(255.0 * 255.0 / mse);
}

fn parseTimings(text: []const u8, out: *[presets.len]f64) !void {
    var lines = std.mem.tokenizeScalar(u8, text, '\n');
    var i: usize = 0;
    while (lines.next()) |line| : (i += 1) {
        var it = std.mem.tokenizeScalar(u8, line, ' ');
        const flags = try std.fmt.parseInt(u32, it.next() orelse return error.BadTimings, 10);
        if (i >= presets.len or flags != presets[i].flags) return error.BadTimings;
        out[i] = try std.fmt.parseFloat(f64, it.next() orelse return error.BadTimings);
    }
    if (i != presets.len) return error.BadTimings;
}

pub fn main(init: std.process.Init) !void {
    const gpa = init.gpa;
    const io = init.io;
    const arena = init.arena.allocator();
    const args = try init.minimal.args.toSlice(arena);

    var buf: [8192]u8 = undefined;
    var stdout = std.Io.File.stdout().writer(io, &buf);
    const w = &stdout.interface;

    if (args.len >= 2 and std.mem.eql(u8, args[1], "flags")) {
        for (presets) |p| try w.print("{d} ", .{p.flags});
        try w.print("\n", .{});
        return w.flush();
    }
    if (args.len < 4) {
        std.debug.print("usage: zbench flags | zbench <blocks.bin> <reps> <ref_out.bin> [label=timings.txt...]\n", .{});
        std.process.exit(2);
    }

    const cwd = std.Io.Dir.cwd();
    const blocks = try cwd.readFileAlloc(io, args[1], gpa, .unlimited);
    defer gpa.free(blocks);
    const reps = try std.fmt.parseInt(usize, args[2], 10);
    const ref_out = try cwd.readFileAlloc(io, args[3], gpa, .unlimited);
    defer gpa.free(ref_out);

    const pixels: []const bc7.Pixels = @ptrCast(@alignCast(blocks[0 .. blocks.len / 64 * 64]));
    const n = pixels.len;
    if (ref_out.len != n * 16 * presets.len) return error.RefSizeMismatch;

    var refs: std.ArrayList(Ref) = .empty;
    for (args[4..]) |arg| {
        const eq = std.mem.indexOfScalar(u8, arg, '=') orelse return error.BadArgument;
        var r: Ref = .{ .label = arg[0..eq], .ns = undefined };
        try parseTimings(try cwd.readFileAlloc(io, arg[eq + 1 ..], arena, .unlimited), &r.ns);
        try refs.append(arena, r);
    }

    const out = try gpa.alloc(bc7.Block, n);
    defer gpa.free(out);

    try w.print("{d} blocks ({d:.2} Mpix), single thread, best of {d} runs\n\n", .{ n, @as(f64, @floatFromInt(n * 16)) / 1e6, reps });
    try w.print("| preset | RGB PSNR | A PSNR | Zig Mpix/s |", .{});
    for (refs.items) |r| try w.print(" {s} Mpix/s | Zig / {s} |", .{ r.label, r.label });
    try w.print(" match |\n|---|---:|---:|---:|", .{});
    for (refs.items) |_| try w.print("---:|---:|", .{});
    try w.print(":---:|\n", .{});

    var all_match = true;
    for (presets, 0..) |p, pi| {
        var best: f64 = std.math.inf(f64);
        for (0..reps + 1) |r| { // run 0 is a warm-up
            const t0 = std.Io.Timestamp.now(io, .awake);
            for (pixels, out) |*px, *blk| _ = bc7.packAuto(blk, px, p.flags);
            const ns: f64 = @floatFromInt(t0.durationTo(std.Io.Timestamp.now(io, .awake)).toNanoseconds());
            if (r > 0) best = @min(best, ns);
        }
        const ns_blk = best / @as(f64, @floatFromInt(n));

        const match = std.mem.eql(u8, std.mem.sliceAsBytes(out), ref_out[pi * n * 16 ..][0 .. n * 16]);
        all_match = all_match and match;

        var sse_rgb: u64 = 0;
        var sse_a: u64 = 0;
        for (pixels, out) |*px, *blk| {
            const d = bc7.decode(blk) orelse return error.InvalidBlock;
            for (px, d) |s, e| {
                for (0..4) |c| {
                    const diff: i32 = @as(i32, s[c]) - @as(i32, e[c]);
                    const sq: u64 = @intCast(diff * diff);
                    if (c < 3) sse_rgb += sq else sse_a += sq;
                }
            }
        }

        const mpix = 16e3 / ns_blk;
        try w.print("| {s} | {d:.2} | {d:.2} | {d:.1} |", .{ p.name, psnr(sse_rgb, n * 48), psnr(sse_a, n * 16), mpix });
        for (refs.items) |r| try w.print(" {d:.1} | {d:.2}x |", .{ 16e3 / r.ns[pi], r.ns[pi] / ns_blk });
        try w.print(" {s} |\n", .{if (match) "yes" else "NO"});
        try w.flush();
    }
    try w.flush();
    if (!all_match) std.process.exit(1);
}
