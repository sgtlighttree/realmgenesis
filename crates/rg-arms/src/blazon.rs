//! The sentence that describes a coat: "Azure, a bend wavy argent between two anchors or".

use crate::{Arms, Charge, Edge, Field, Tincture};

impl Charge {
    pub const ALL: [Charge; 39] = {
        use Charge::*;
        [
            Anchor, Annulet, Arrow, Axe, Bell, Billet, Book, Bow, Bridge, Castle, Crescent, Crown, Cup, Fish, Flame, FleurDeLis, Grapes, Hammer, Horn, Horseshoe, Key, Leaf, Lozenge, Mountain, Pick, PineTree, Rose, Roundel,
            Sheaf, Shell, Ship, Sickle, Star, Sun, Sword, Tower, Tree, Trefoil, Wheel,
        ]
    };

    /// (one, several)
    fn words(self) -> (&'static str, &'static str) {
        match self {
            Charge::Anchor => ("anchor", "anchors"),
            Charge::Annulet => ("ring", "rings"),
            Charge::Arrow => ("arrow", "arrows"),
            Charge::Axe => ("axe", "axes"),
            Charge::Bell => ("bell", "bells"),
            Charge::Billet => ("billet", "billets"),
            Charge::Book => ("book", "books"),
            Charge::Bow => ("bow and arrow", "bows and arrows"),
            Charge::Bridge => ("bridge", "bridges"),
            Charge::Castle => ("castle", "castles"),
            Charge::Crescent => ("crescent", "crescents"),
            Charge::Crown => ("crown", "crowns"),
            Charge::Cup => ("cup", "cups"),
            Charge::Fish => ("fish", "fish"),
            Charge::Flame => ("flame", "flames"),
            Charge::FleurDeLis => ("fleur-de-lis", "fleurs-de-lis"),
            Charge::Grapes => ("bunch of grapes", "bunches of grapes"),
            Charge::Hammer => ("hammer", "hammers"),
            Charge::Horn => ("horn", "horns"),
            Charge::Horseshoe => ("horseshoe", "horseshoes"),
            Charge::Key => ("key", "keys"),
            Charge::Leaf => ("oak leaf", "oak leaves"),
            Charge::Lozenge => ("lozenge", "lozenges"),
            Charge::Mountain => ("mountain", "mountains"),
            Charge::Pick => ("pickaxe", "pickaxes"),
            Charge::PineTree => ("pine tree", "pine trees"),
            Charge::Rose => ("rose", "roses"),
            Charge::Roundel => ("roundel", "roundels"),
            Charge::Sheaf => ("sheaf", "sheaves"),
            Charge::Shell => ("shell", "shells"),
            Charge::Ship => ("ship", "ships"),
            Charge::Sickle => ("sickle", "sickles"),
            Charge::Star => ("star", "stars"),
            Charge::Sun => ("sun", "suns"),
            Charge::Sword => ("sword", "swords"),
            Charge::Tower => ("tower", "towers"),
            Charge::Tree => ("tree", "trees"),
            Charge::Trefoil => ("trefoil", "trefoils"),
            Charge::Wheel => ("wheel", "wheels"),
        }
    }

    pub fn word(self) -> &'static str {
        self.words().0
    }
}

fn some(charge: Charge, count: u8) -> String {
    let (one, many) = charge.words();
    match count {
        0 | 1 => format!("{} {one}", if one.starts_with(['a', 'e', 'i', 'o', 'u']) { "an" } else { "a" }),
        n => format!("{} {many}", ["", "", "two", "three", "four", "five", "six"][n.min(6) as usize]),
    }
}

pub fn blazon(a: &Arms) -> String {
    let mut text = match a.field {
        Field::Plain(t) => t.word().to_string(),
        Field::Parted(p, t, u) => format!("{} {} and {}", p.word(), t.word(), u.word()),
    };
    let colour = |t: Tincture| t.word();
    let mut parts: Vec<String> = Vec::new();
    match (a.band, a.charges) {
        (Some(b), beside) => {
            let edge = if b.edge == Edge::Plain || !b.ordinary.has_edges() { String::new() } else { format!(" {}", b.edge.word()) };
            let mut s = format!("a {}{edge} {}", b.ordinary.word(), colour(b.tincture));
            if let Some(c) = beside {
                s += &format!(" between {} {}", some(c.charge, b.ordinary.beside()), colour(c.tincture));
            }
            parts.push(s);
            if let Some((c, t)) = b.upon {
                // Said of the band, as it stands on it.
                parts.push(format!("on the {} {} {}", b.ordinary.word(), some(c, b.ordinary.upon()), colour(t)));
            }
        }
        (None, Some(c)) => parts.push(format!("{} {}", some(c.charge, c.count), colour(c.tincture))),
        (None, None) => {}
    }
    if let Some(c) = a.chief {
        parts.push(match c.upon {
            Some((k, t)) => format!("on a chief {} {} {}", colour(c.tincture), some(k, 3), colour(t)),
            None => format!("a chief {}", colour(c.tincture)),
        });
    }
    if let Some(t) = a.bordure {
        parts.push(format!("a bordure {}", colour(t)));
    }
    for p in parts {
        text += ", ";
        text += &p;
    }
    // The first letter large.
    text[..1].to_uppercase() + &text[1..]
}
