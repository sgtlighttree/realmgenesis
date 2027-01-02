//! The models, built in code: a few dozen houses, trees and the like.
//!
//! - Metres, standing on z = 0. Houses front south (-y), onto the street; x runs along it.
//! - Parts with alpha take the piece's tint: roofs of houses (walls of the flat-roofed ones), leaves
//!   of trees. Models are found by name through the constants in [`id`], in the order of [`models`].

mod builder;
mod buildings;
mod harbor;
mod modern;
mod tree_city;
mod trees;

pub use builder::{Builder, LIT, NEON};

use crate::Model;
use glam::Vec2;

/// Numbers of the models ([`crate::Piece::model`]).
pub mod id {
    macro_rules! number {
        ($($name:ident),* $(,)?) => { number!(@ 0u32; $($name,)*); };
        (@ $n:expr; $name:ident, $($rest:ident,)*) => { pub const $name: u32 = $n; number!(@ $n + 1; $($rest,)*); };
        (@ $n:expr;) => { /// How many there are.
            pub const COUNT: u32 = $n; };
    }
    // In the order of `kit::models`.
    number!(
        COTTAGE, HOUSE, HOUSE_HIP, HOUSE_L, TOWN_HOUSE, TOWN_HOUSE_WIDE, FLAT_HOUSE, FLAT_HOUSE_TALL, ROUND_HUT,
        STEEP_HOUSE, TRUNK_HOUSE, ROUND_HOUSE, DOME_HOUSE,
        BUNGALOW, ROW_HOUSES, APARTMENTS, SHOPS, OFFICE, TOWER_BLOCK, GLASS_TOWER, POD_HOUSE, TERRACES, FIN_TOWER, SPIRE, DISC_TOWER, LONGHOUSE,
        TOWER, KEEP, CHURCH, TEMPLE, MARKET_HALL, WINDMILL, WATERMILL, BARN, GRANARY, WELL, WALL, GATE, WALL_TOWER,
        BRIDGE, PIER, BOAT, FENCE, HEDGE, HAYSTACK, STALL, CRAG,
        GREAT_TREE, HOME_TREE, TREE_TOWER, TREE_HALL, ROPE_BRIDGE,
        FISHING_BOAT, SAILING_SHIP, GREAT_SHIP, LIGHTHOUSE, SEA_WALL, CRANE, TV_TOWER, ARCOLOGY, CARGO_SHIP, FERRY,
        FIR, PINE, ROUND_TREE, TALL_TREE, PALM, ACACIA, CYPRESS, DEAD_TREE, BUSH, CACTUS, REEDS, ROCK,
        FAR_HOUSES, FAR_FLAT_HOUSES, FAR_TREES, FAR_FIRS, FAR_DRY_TREES,
    );
}

/// In the order of [`crate::Piece::model`] and [`id`].
pub fn models() -> Vec<Model> {
    let mut all = buildings::near();
    // They are houses like the others, whose numbers end with the longhouse.
    all.splice(id::STEEP_HOUSE as usize..id::STEEP_HOUSE as usize, tree_city::houses().into_iter().chain(modern::houses()));
    all.extend(tree_city::near());
    all.extend(harbor::near());
    all.extend(modern::near());
    all.extend(trees::near());
    all.extend(buildings::far());
    all.extend(trees::far());
    all
}

/// Half the width and depth of every model, around its origin.
pub fn footprints() -> Vec<Vec2> {
    models()
        .iter()
        .map(|m| m.corners.iter().fold(Vec2::ZERO, |h, c| h.max(Vec2::new(c.at[0].abs(), c.at[1].abs()))))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use glam::Vec3;

    #[test]
    fn models_are_sound() {
        let all = models();
        assert_eq!(all.len(), id::COUNT as usize);
        for m in &all {
            assert!(!m.indices.is_empty() && m.indices.len().is_multiple_of(3), "{}", m.name);
            assert!(m.indices.iter().all(|&i| (i as usize) < m.corners.len()), "{}", m.name);
            // There is one great tree in a town.
            let most = match m.name {
                "Great tree" => 20_000,
                "Arcology" => 2000,
                "Tower block" | "Glass tower" | "Office" | "Spire" | "Fin tower" | "Disc tower" => 620,
                "Tree hall" | "TV tower" | "Apartments" | "Terraces" => 420,
                "Home tree" => 300,
                _ => 210,
            };
            assert!(m.indices.len() / 3 <= most, "{}: {} triangles", m.name, m.indices.len() / 3);
            for c in &m.corners {
                assert!((Vec3::from(c.normal).length() - 1.0).abs() < 1e-3, "{}: {:?}", m.name, c.normal);
                let deep = if ["Sea wall", "Lighthouse"].contains(&m.name) { -8.1 } else { -6.1 };
                assert!((c.at[2] >= deep || ["Great tree", "Arcology"].contains(&m.name)) && c.at.iter().all(|v| v.is_finite()), "{}", m.name);
            }
            // Flat faces, wound the way their normal says.
            for t in m.indices.chunks(3) {
                let [a, b, c] = [0, 1, 2].map(|k| Vec3::from(m.corners[t[k] as usize].at));
                assert!((b - a).cross(c - a).dot(m.corners[t[0] as usize].normal.into()) > 0.0, "{}", m.name);
            }
        }
    }

    #[test]
    fn trees_are_light() {
        for m in &models()[id::FIR as usize..=id::ROCK as usize] {
            assert!(m.indices.len() / 3 <= 44, "{}: {} triangles", m.name, m.indices.len() / 3);
        }
    }

    #[test]
    fn names_and_numbers_agree() {
        let all = models();
        for (n, name) in [
            (id::COTTAGE, "Cottage"), (id::KEEP, "Keep"), (id::WALL, "Wall"), (id::CRAG, "Crag"), (id::LONGHOUSE, "Longhouse"), (id::TRUNK_HOUSE, "Trunk house"), (id::GREAT_TREE, "Great tree"), (id::FISHING_BOAT, "Fishing boat"), (id::CRANE, "Crane"), (id::FIR, "Fir"),
            (id::ROCK, "Rock"), (id::FAR_HOUSES, "Far houses"), (id::FAR_DRY_TREES, "Far dry trees"),
        ] {
            assert_eq!(all[n as usize].name, name);
        }
    }
}
