//! Drawing lots for a coat of arms. Weights from Sampson's counts of medieval English coats
//! (docs/design/alive-world-powers.md §4.2, [S5]); more symbols of the place than those have.

use crate::{Arms, Band, Charge, Charges, Chief, Edge, Field, Ordinary, Partition, Shield, Tincture};
use Tincture::*;

/// What is known about the place.
#[derive(Clone, Debug, Default)]
pub struct Facts {
    pub shield: Shield,
    /// What could stand on the shield, and how well it fits (1 = well).
    pub symbols: Vec<(Charge, f64)>,
    /// A river runs through it: a band may be wavy.
    pub river: bool,
    /// Green is more likely.
    pub forest: bool,
}

struct Lots(u64);

impl Lots {
    /// 0 to 1.
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    fn of<T: Copy>(&mut self, list: &[(T, f64)]) -> T {
        let mut left = self.next() * list.iter().map(|l| l.1).sum::<f64>();
        for &(t, weight) in list {
            left -= weight;
            if left < 0.0 {
                return t;
            }
        }
        list[list.len() - 1].0
    }
}

/// The same facts and the same luck give the same arms.
pub fn design(facts: &Facts, luck: u64) -> Arms {
    let mut lots = Lots(luck);
    let green = if facts.forest { 14.0 } else { 3.0 };
    let tinctures = [(Argent, 26.6), (Gules, 24.7), (Or, 23.4), (Azure, 16.2), (Sable, 5.0), (Vert, green), (Ermine, 2.0), (Purpure, 0.6)];
    // One that shows on the other, or (`same`) one that doesn't: for a field of two.
    let other = |lots: &mut Lots, than: Tincture, shows: bool, not: Option<Tincture>| {
        let fits: Vec<(Tincture, f64)> = tinctures.into_iter().filter(|t| t.0 != than && t.0.shows_on(than) == shows && Some(t.0) != not && (t.0 != Ermine || shows)).collect();
        lots.of(&fits)
    };
    let ground = lots.of(&tinctures);
    let mut arms = Arms { shield: facts.shield, field: Field::Plain(ground), band: None, charges: None, chief: None, bordure: None };

    let symbol = |lots: &mut Lots| -> Charge {
        if facts.symbols.is_empty() { small(lots) } else { lots.of(&facts.symbols) }
    };
    let ink = other(&mut lots, ground, true, None);
    let count = |lots: &mut Lots| lots.of(&[(1u8, 62.0), (2, 4.0), (3, 26.0), (4, 2.0), (5, 3.0), (6, 3.0)]);
    let ordinary = |lots: &mut Lots| lots.of(&[(Ordinary::Fess, 38.0), (Ordinary::Bend, 26.0), (Ordinary::Chevron, 20.0), (Ordinary::Cross, 11.0), (Ordinary::Saltire, 6.0), (Ordinary::Pale, 5.0)]);
    let edge = |lots: &mut Lots, o: Ordinary| match o.has_edges() {
        true => lots.of(&[(Edge::Plain, 1.0), (Edge::Wavy, if facts.river { 1.6 } else { 0.0 }), (Edge::Embattled, 0.2)]),
        false => Edge::Plain,
    };
    #[derive(Clone, Copy)]
    enum Plan {
        Symbol,
        BandBetween,
        BandWith,
        Band,
        ChiefWith,
        Parted,
        Pattern,
    }
    let plans = [(Plan::Symbol, 40.0), (Plan::BandBetween, 16.0), (Plan::BandWith, 9.0), (Plan::Band, 5.0), (Plan::ChiefWith, 11.0), (Plan::Parted, 12.0), (Plan::Pattern, 7.0)];
    match lots.of(&plans) {
        Plan::Symbol => arms.charges = Some(Charges { charge: symbol(&mut lots), count: count(&mut lots), tincture: ink }),
        Plan::BandBetween => {
            let o = ordinary(&mut lots);
            arms.band = Some(Band { ordinary: o, edge: edge(&mut lots, o), tincture: ink, upon: None });
            let charge = symbol(&mut lots);
            // Often of the band's colour, else a third one.
            let tincture = if lots.next() < 0.6 { ink } else { other(&mut lots, ground, true, Some(ink)) };
            arms.charges = Some(Charges { charge, count: 1, tincture });
        }
        Plan::BandWith => {
            let o = ordinary(&mut lots);
            let on = if lots.next() < 0.5 { ground } else { other(&mut lots, ink, true, None) };
            // On fur nothing small can be made out.
            let (ink, on) = if ink == Ermine { (if ground == Argent { Gules } else { Argent }, ground) } else { (ink, if on == Ermine { Argent } else { on }) };
            arms.band = Some(Band { ordinary: o, edge: Edge::Plain, tincture: ink, upon: Some((symbol(&mut lots), on)) });
        }
        Plan::Band => {
            let o = ordinary(&mut lots);
            arms.band = Some(Band { ordinary: o, edge: edge(&mut lots, o), tincture: ink, upon: None });
        }
        Plan::ChiefWith => {
            let ink = if ink == Ermine { Argent } else { ink };
            arms.charges = Some(Charges { charge: symbol(&mut lots), count: 1, tincture: ink });
            let on = if ground == Ermine { Argent } else { ground };
            arms.chief = Some(Chief { tincture: ink, upon: Some((small(&mut lots), on)) });
        }
        Plan::Parted => {
            // Two of a kind, and the symbol of the other kind shows on both.
            let ground = if ground == Ermine { Argent } else { ground };
            let second = other(&mut lots, ground, false, None);
            let p = lots.of(&[(Partition::Pale, 5.0), (Partition::Quarterly, 4.0), (Partition::Fess, 3.0), (Partition::Bend, 2.0), (Partition::Saltire, 1.0), (Partition::Chevron, 2.0)]);
            arms.field = Field::Parted(p, ground, second);
            arms.charges = Some(Charges { charge: symbol(&mut lots), count: 1, tincture: if ink == Ermine { Argent } else { ink } });
        }
        Plan::Pattern => {
            let ground = if ground == Ermine { Argent } else { ground };
            let second = other(&mut lots, ground, true, None);
            let p = lots.of(&[(Partition::Barry, 5.0), (Partition::Paly, 4.0), (Partition::Chequy, 4.0), (Partition::Bendy, 3.0), (Partition::Lozengy, 2.0)]);
            arms.field = Field::Parted(p, ground, if second == Ermine { Argent } else { second });
            if lots.next() < 0.6 {
                let (metal, colour) = if ground.is_metal() { (ground, second) } else { (second, ground) };
                let metal = if metal == Ermine { Argent } else { metal };
                // Another colour with the metal on it.
                let t = other(&mut lots, metal, true, Some(colour));
                arms.chief = Some(Chief { tincture: t, upon: Some((symbol(&mut lots), metal)) });
            }
        }
    }
    let plain = matches!(arms.field, Field::Plain(_));
    if plain && arms.chief.is_none() && arms.band.is_none() && lots.next() < 0.12 {
        arms.bordure = Some(ink);
    }
    arms
}

impl Arms {
    /// The arms of a vassal: its own, with the overlord's colour and symbol in the chief.
    pub fn under(&self, lord: &Arms) -> Arms {
        let (Field::Plain(field) | Field::Parted(_, field, _)) = lord.field;
        let band = lord.band.map(|b| b.tincture);
        let sign = lord.charges.map(|c| (c.charge, c.tincture)).or(lord.band.and_then(|b| b.upon)).or(lord.chief.and_then(|c| c.upon));
        let second = if let Field::Parted(_, _, t) = lord.field { Some(t) } else { None };
        let other = [sign.map(|s| s.1), band, second].into_iter().flatten().find(|t| t.shows_on(field));
        // Small things can't be made out on fur.
        let plain = |t| if t == Ermine { Argent } else { t };
        let (one, two) = (plain(field), plain(other.unwrap_or(if field.is_metal() { Gules } else { Or })));
        // One of the two shows on the vassal's own field, and the other one on that.
        let shows = Arms { chief: Some(Chief { tincture: one, upon: None }), charges: None, band: None, bordure: None, ..*self }.is_clear();
        let (tincture, on) = if shows { (one, two) } else { (two, one) };
        Arms { chief: Some(Chief { tincture, upon: sign.map(|s| (s.0, on)) }), ..*self }
    }
}

/// Figures that say nothing about a place.
fn small(lots: &mut Lots) -> Charge {
    lots.of(&[(Charge::Star, 10.0), (Charge::Roundel, 9.0), (Charge::Crescent, 5.0), (Charge::Lozenge, 4.0), (Charge::Annulet, 4.0), (Charge::Billet, 3.0), (Charge::FleurDeLis, 5.0), (Charge::Rose, 4.0), (Charge::Trefoil, 3.0), (Charge::Shell, 4.0)])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{blazon, raster, svg};
    use std::collections::BTreeSet;

    fn many() -> impl Iterator<Item = Arms> {
        (0..10_000u64).map(|k| {
            let symbols = (0..k % 5).map(|j| (Charge::ALL[((k * 7 + j * 11) % 39) as usize], 1.0)).collect();
            let facts = Facts { shield: Shield::ALL[(k % 5) as usize], symbols, river: k % 3 == 0, forest: k % 7 == 0 };
            let own = design(&facts, k);
            if k % 4 == 0 { own.under(&design(&facts, k + 1_000_000)) } else { own }
        })
    }

    #[test]
    fn all_can_be_read_from_far_away() {
        let mut seen = BTreeSet::new();
        for a in many() {
            assert!(a.is_clear(), "{}", blazon(&a));
            seen.insert(blazon(&a));
        }
        assert!(seen.len() > 7000, "only {} different ones", seen.len());
    }

    #[test]
    fn words() {
        let mut a = Arms { shield: Shield::Heater, field: Field::Plain(Azure), band: Some(Band { ordinary: Ordinary::Bend, edge: Edge::Wavy, tincture: Argent, upon: None }), charges: Some(Charges { charge: Charge::Anchor, count: 1, tincture: Or }), chief: None, bordure: None };
        assert_eq!(blazon(&a), "Azure, a bend wavy argent between two anchors or");
        a = Arms { band: None, field: Field::Parted(Partition::Pale, Gules, Azure), chief: Some(Chief { tincture: Or, upon: Some((Charge::Axe, Sable)) }), bordure: Some(Or), ..a };
        assert_eq!(blazon(&a), "Per pale gules and azure, an anchor or, on a chief or three axes sable, a bordure or");
        let back: Arms = a; // plain data
        assert_eq!(back, a);
    }

    #[test]
    fn pictures_show_what_the_words_say() {
        let a = Arms { shield: Shield::Heater, field: Field::Plain(Azure), band: None, charges: Some(Charges { charge: Charge::Roundel, count: 1, tincture: Or }), chief: None, bordure: None };
        let (h, px) = raster(&a, 100);
        let at = |x: usize, y: usize| [0, 1, 2, 3].map(|c| px[4 * (y * 100 + x) + c]);
        assert_eq!(px.len(), 4 * 100 * h);
        assert!(at(50, 52)[..3] == Or.colour() && at(8, 10)[..3] == Azure.colour() && at(1, h - 2)[3] == 0);
        assert!(svg(&a).contains("Azure, a roundel or"));
    }
}
