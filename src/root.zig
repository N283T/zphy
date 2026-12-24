//! zphy — Clean-room MIT pure-Zig Phylogenetics & Evolutionary Conservation Engine.

pub const alphabet = @import("alphabet.zig");
pub const newick = @import("newick.zig");
pub const models = @import("models.zig");
pub const dist = @import("dist.zig");
pub const nj = @import("nj.zig");
pub const ml = @import("ml.zig");
pub const conservation = @import("conservation.zig");

test {
    _ = alphabet;
    _ = newick;
    _ = models;
    _ = dist;
    _ = nj;
    _ = ml;
    _ = conservation;
}
