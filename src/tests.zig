const std = @import("std");
const bc7f = @import("bc7f.zig");
const decoder = @import("decoder.zig");

const Flags = bc7f.Flags;
const Pixels = bc7f.Pixels;
const Block = bc7f.Block;

const presets = [_]u32{
    Flags.default_fastest,
    Flags.default_faster,
    Flags.default_fast,
    Flags.default,
    Flags.default_partially_analytical,
    Flags.default_non_analytical,
    Flags.default | Flags.astc_compatible,
    Flags.default & ~(Flags.pbit_opt | Flags.pbit_opt_mode6),
    Flags.default_partially_analytical & ~(Flags.pbit_opt | Flags.pbit_opt_mode6),
    Flags.default | Flags.disable_rgb_dual_plane,
};

const BlockKind = enum { random, gradient, two_colors, noisy_gradient, alpha_edge };

/// Makes a test block. `opaque_alpha` forces alpha to 255.
fn makeBlock(rng: std.Random, kind: BlockKind, opaque_alpha: bool) Pixels {
    var p: Pixels = undefined;
    switch (kind) {
        .random => for (&p) |*c| rng.bytes(c),
        .gradient, .noisy_gradient => {
            var a: [4]u8 = undefined;
            var b: [4]u8 = undefined;
            rng.bytes(&a);
            rng.bytes(&b);
            for (0..16) |i| {
                const t: i32 = @intCast((i % 4) + (i / 4));
                for (0..4) |c| {
                    var v = @divTrunc(@as(i32, a[c]) * (6 - t) + @as(i32, b[c]) * t, 6);
                    if (kind == .noisy_gradient) v += rng.intRangeAtMost(i32, -12, 12);
                    p[i][c] = @intCast(std.math.clamp(v, 0, 255));
                }
            }
        },
        .two_colors => {
            var a: [4]u8 = undefined;
            var b: [4]u8 = undefined;
            rng.bytes(&a);
            rng.bytes(&b);
            for (&p) |*c| c.* = if (rng.boolean()) a else b;
        },
        .alpha_edge => {
            var a: [4]u8 = undefined;
            rng.bytes(&a);
            for (0..16) |i| {
                p[i] = a;
                p[i][3] = if ((i % 4) < 2) 0 else 255;
            }
        },
    }
    if (opaque_alpha) {
        for (&p) |*c| c[3] = 255;
    }
    return p;
}

test "solid blocks are lossless" {
    var prng = std.Random.DefaultPrng.init(1);
    const rng = prng.random();
    for (presets) |flags| {
        for (0..200) |_| {
            var c: [4]u8 = undefined;
            rng.bytes(&c);
            if (rng.boolean()) c[3] = 255;
            const p: Pixels = @splat(c);
            var blk: Block = undefined;
            _ = bc7f.packAuto(&blk, &p, flags);
            try std.testing.expectEqual(@as(u32, 0), bc7f.calcSse(&blk, &p));
        }
    }
}

test "opaque blocks decode with alpha 255 when mode 6 p-bit optimization is off" {
    var prng = std.Random.DefaultPrng.init(2);
    const rng = prng.random();
    for (presets) |flags| {
        if ((flags & Flags.pbit_opt_mode6) != 0) continue;
        for (0..500) |n| {
            const kind: BlockKind = @fromBackingInt(@intCast(n % 4));
            const p = makeBlock(rng, kind, true);
            var blk: Block = undefined;
            _ = bc7f.packAuto(&blk, &p, flags);
            const d = decoder.decode(&blk).?;
            for (d) |c| try std.testing.expectEqual(@as(u8, 255), c[3]);
        }
    }
}

test "partially analytical paths report the real SSE" {
    var prng = std.Random.DefaultPrng.init(3);
    const rng = prng.random();
    const flag_sets = [_]u32{ Flags.default_partially_analytical, Flags.default_non_analytical };
    for (flag_sets) |flags| {
        for (0..2000) |n| {
            const kind: BlockKind = @fromBackingInt(@intCast(n % 5));
            const p = makeBlock(rng, kind, (n / 5) % 2 == 0);
            var blk: Block = undefined;
            const sse = bc7f.packAuto(&blk, &p, flags);
            try std.testing.expectEqual(bc7f.calcSse(&blk, &p), sse);
        }
    }
}

test "all presets produce valid blocks with bounded error on smooth content" {
    var prng = std.Random.DefaultPrng.init(4);
    const rng = prng.random();
    for (presets) |flags| {
        for (0..2000) |n| {
            const kind: BlockKind = @fromBackingInt(@intCast(n % 5));
            const opaque_alpha = (n / 5) % 2 == 0;
            const p = makeBlock(rng, kind, opaque_alpha);
            var blk: Block = undefined;
            _ = bc7f.packAuto(&blk, &p, flags);
            const sse = bc7f.calcSse(&blk, &p);
            try std.testing.expect(sse != std.math.maxInt(u32));
            if (kind == .gradient and opaque_alpha) {
                // A 2-color linear ramp. Allow some error for quantization (and alpha 254 with p-bit opt).
                try std.testing.expect(sse <= 16 * 4 * 25);
            }
        }
    }
}

test "partial analytical is not worse than mode 6 alone" {
    var prng = std.Random.DefaultPrng.init(5);
    const rng = prng.random();
    var total_fastest: u64 = 0;
    var total_partial: u64 = 0;
    for (0..3000) |n| {
        const p = makeBlock(rng, @fromBackingInt(@intCast(n % 5)), (n / 5) % 2 == 0);
        var blk: Block = undefined;
        _ = bc7f.packAuto(&blk, &p, Flags.default_fastest | Flags.pbit_opt_mode6);
        total_fastest += bc7f.calcSse(&blk, &p);
        total_partial += bc7f.packAuto(&blk, &p, Flags.default_partially_analytical);
    }
    try std.testing.expect(total_partial <= total_fastest);
}
