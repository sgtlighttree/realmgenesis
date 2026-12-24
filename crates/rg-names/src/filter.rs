//! Keeps out names that would embarrass someone. Design notes: `docs/design/names.md`.
//!
//! Two lists. The first is in plain text: real places, peoples and well-known fictional places,
//! and ordinary English words that look silly on a map. The second is a list of hashes: slurs
//! and crude words, stored so that nobody has to read them here. Add an entry with
//! `cargo run -p rg-names --example block_hash -- whole|edge|anywhere word…`.

use std::collections::BTreeSet;
use std::sync::OnceLock;

/// Whole words, in lower case. They count in every spelling that sounds alike ([`skeleton`]).
#[rustfmt::skip]
const AWKWARD: &[&str] = &[
    // Real countries, cities and peoples: a fantasy map should not claim them by accident.
    "accra", "algeria", "angola", "apache", "arab", "athens", "baghdad", "bali", "berber", "berlin",
    "bosnia", "brazil", "burma", "cairo", "canada", "celt", "chad", "chile", "china", "congo",
    "cuba", "dakar", "delhi", "dublin", "durban", "egypt", "fiji", "gabon", "gambia", "gaza",
    "ghana", "goa", "guam", "haiti", "hanoi", "harare", "hausa", "havana", "hawaii", "hindu",
    "hutu", "india", "iran", "iraq", "israel", "japan", "java", "judea", "kabul", "kenya",
    "kiev", "korea", "kosovo", "kurd", "kuwait", "kyoto", "lagos", "laos", "latvia", "libya",
    "lima", "lisbon", "london", "madrid", "malawi", "mali", "malta", "manila", "maori", "maya",
    "mecca", "medina", "mexico", "milan", "moscow", "mumbai", "nairobi", "namibia", "nauru", "navajo",
    "nepal", "niger", "nigeria", "oman", "osaka", "oslo", "palau", "panama", "paris", "peru",
    "poland", "qatar", "quito", "riga", "roma", "rome", "russia", "rwanda", "samoa", "seoul",
    "serbia", "sikh", "sinai", "slav", "somalia", "sudan", "syria", "taiwan", "tatar", "tehran",
    "texas", "tibet", "togo", "tokyo", "tonga", "tunis", "turin", "tutsi", "uganda", "ukraine",
    "vienna", "yemen", "yoruba", "zambia", "zulu",
    "arabia", "auschwitz", "baka", "bantu", "bengal", "dachau", "jew", "jews", "jordan", "kia", "korean",
    "lada", "nippon", "persia", "roman", "siam", "spain", "turk", "turkey", "uzbek",
    // Religions and tyrants.
    "adolf", "allah", "buddha", "islam", "jesus", "jihad", "judas", "koran", "krishna", "lenin", "mao",
    "quran", "satan", "shiva", "stalin", "torah",
    // Fictional places other people own.
    "arrakis", "azeroth", "eldenring", "gondor", "hogwarts", "hyrule", "mordor", "moria", "narnia",
    "rohan", "skyrim", "tamriel", "wakanda", "westeros",
    // English words that break the spell.
    "banana", "bikini", "burrito", "casino", "disease", "karate", "kebab", "khaki", "loser", "mama",
    "moron", "panda", "papa", "pizza", "potato", "salad", "salami", "sauna", "soda", "sofa",
    "tampon", "taxi", "toilet", "tuna", "yoga",
    // Short everyday English words, which read as a mistake rather than a name.
    "and", "ape", "are", "bad", "bag", "bed", "bin", "boy", "bra", "bug", "bus", "but", "can", "cow",
    "dad", "dig", "dog", "egg", "end", "evil", "fan", "fat", "fee", "fun", "germ", "get", "gun",
    "had", "ham", "has", "hen", "her", "hers", "him", "his", "hot", "how", "kid", "leg", "lemon",
    "man", "melon", "men", "mom", "mud", "mum", "none", "not", "nun", "one", "pan", "pen", "pet",
    "pig", "pin", "rat", "rum", "sad", "see", "she", "shes", "shin", "sin", "sun", "ten", "that",
    "area", "ash", "brian", "dish", "fish", "fresh", "kilo", "mana", "nikita", "wish",
    "jupiter", "mars", "saturn", "venus",
    "the", "them", "then", "these", "thin", "this", "toe", "was", "who", "yes", "you",
];

/// Where a blocked fragment counts.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Reach {
    /// Only when it is a whole word. For short fragments that also occur inside innocent names.
    Whole,
    /// At the start or the end of a word.
    Edge,
    /// Anywhere, even across the space between two words.
    Anywhere,
}

/// Fragments by the hash of their [`skeleton`].
#[rustfmt::skip]
const BLOCKED: &[(u64, Reach)] = &[
    // The made-up word "glimberwok", for the tests.
    (0x8d0a29c894dcd6ac, Reach::Anywhere),
    (0x00612c19135a8a96, Reach::Whole), (0x00613719135a9d47, Reach::Whole),
    (0x00ef32288a1656c5, Reach::Anywhere), (0x012dcf1a67b7fc0b, Reach::Edge),
    (0x01aaedd72bd6c79d, Reach::Edge), (0x03632e0deb843dce, Reach::Whole),
    (0x06197bab9536c9d3, Reach::Whole), (0x091a18bab4d80add, Reach::Edge),
    (0x091a25bab4d820f4, Reach::Anywhere), (0x091f7aea175e2072, Reach::Edge),
    (0x0a8421cc5f901dfb, Reach::Whole), (0x0c1cb9867d8fd451, Reach::Edge),
    (0x0cd6c46d964e8a74, Reach::Edge), (0x0dc3b9f5e7364fa6, Reach::Edge),
    (0x1403a8c177212846, Reach::Edge), (0x14e63ca38cdd7198, Reach::Edge),
    (0x18f4166bce09aa60, Reach::Edge), (0x19c9c2afd0106212, Reach::Edge),
    (0x1cafce8f45646e12, Reach::Whole), (0x1e359bef2e850857, Reach::Edge),
    (0x1e35a5ef2e851955, Reach::Edge), (0x20ae424676455c0f, Reach::Edge),
    (0x20dc3ebadd01b484, Reach::Edge), (0x22b4528aa04b7724, Reach::Edge),
    (0x232a7472e9a7b435, Reach::Edge), (0x2466341c6518e04d, Reach::Edge),
    (0x248e341c653a3261, Reach::Edge), (0x24cbb8ea411d2168, Reach::Edge),
    (0x286c446590946f1c, Reach::Edge), (0x2b8a4e0c97bb1000, Reach::Whole),
    (0x2d096fefd3e5867a, Reach::Edge), (0x2d2af018d416189b, Reach::Whole),
    (0x331415192fb5cbdd, Reach::Whole), (0x33e2c7d747c8e02b, Reach::Edge),
    (0x3434d5d7480f021d, Reach::Whole), (0x3da75c19363e491c, Reach::Whole),
    (0x3dbb5419364ee48e, Reach::Whole), (0x3dff361936887e60, Reach::Whole),
    (0x3dff391936888379, Reach::Whole), (0x3dff3c1936888892, Reach::Whole),
    (0x3dff4f193688a8db, Reach::Whole), (0x402d11cc7e6f8c70, Reach::Whole),
    (0x4047fecc7e8633df, Reach::Whole), (0x4073fbcc7eab69b1, Reach::Whole),
    (0x40f84d840f29eb57, Reach::Edge), (0x432b1a3b1589e601, Reach::Edge),
    (0x44d205d829895096, Reach::Whole), (0x45846a193a78282c, Reach::Whole),
    (0x45c4fea731b4e827, Reach::Edge), (0x461a13cd6e29bdb2, Reach::Edge),
    (0x46f05e18e29ecd13, Reach::Anywhere), (0x47ec2cc8d1432239, Reach::Edge),
    (0x4d01301fbff46244, Reach::Whole), (0x4de6eab296c5c207, Reach::Edge),
    (0x4e08a818e631ca61, Reach::Whole), (0x4e559ac80febccf0, Reach::Edge),
    (0x4e559ec80febd3bc, Reach::Edge), (0x4f81aa414b34c6ee, Reach::Anywhere),
    (0x51538e8f7455209f, Reach::Whole), (0x5498c466d3d9f924, Reach::Edge),
    (0x549b0a2f38699387, Reach::Whole), (0x56f2cc19445fa4be, Reach::Whole),
    (0x57544099439df70b, Reach::Edge), (0x5dbf0a58d0a16afe, Reach::Edge),
    (0x5e7d9bf62c23f27e, Reach::Edge), (0x5eb4f3194882e691, Reach::Whole),
    (0x5eb5041948830374, Reach::Whole), (0x5f2dd21e907c16da, Reach::Whole),
    (0x5f60b71e90a74292, Reach::Anywhere), (0x5f60bd1e90a74cc4, Reach::Edge),
    (0x6062f782fec7f901, Reach::Edge), (0x61eb2fe06faa1e91, Reach::Whole),
    (0x65c3c9c5b9eca1e5, Reach::Whole), (0x6acf1218f748a0db, Reach::Whole),
    (0x6b679c42603fe838, Reach::Edge), (0x6c74fc0e27583233, Reach::Edge),
    (0x6c75060e27584331, Reach::Whole), (0x6c750a0e275849fd, Reach::Whole),
    (0x6c80020e276243ea, Reach::Edge), (0x6d9ef21fd1da4113, Reach::Whole),
    (0x6f59918485a380d8, Reach::Anywhere), (0x714cd79952524ac7, Reach::Edge),
    (0x751c24ef5fd23b69, Reach::Whole), (0x77452cd703d231a4, Reach::Whole),
    (0x77af5b19565fdd73, Reach::Edge), (0x77f374195699d4ba, Reach::Whole),
    (0x794d550d52c072f0, Reach::Edge), (0x7adabccf0d586a96, Reach::Edge),
    (0x7c67e9fb08ce2933, Reach::Edge), (0x80fc91cc11f79cdb, Reach::Whole),
    (0x82299662b848e32b, Reach::Edge), (0x82f811e1df6207a8, Reach::Whole),
    (0x848f685ad1c04405, Reach::Edge), (0x84a51a426e551e48, Reach::Whole),
    (0x858e576730cea704, Reach::Whole), (0x869a80ef69c66dfc, Reach::Whole),
    (0x89057c843e8351d4, Reach::Edge), (0x89d174bc1b14ca39, Reach::Edge),
    (0x8b7dab19093cad32, Reach::Whole), (0x8b99a31909551a52, Reach::Whole),
    (0x8c2cf00da8936355, Reach::Edge), (0x8c2cf10da8936508, Reach::Whole),
    (0x8dc3a5dc85df9c3d, Reach::Edge), (0x8e8c1475c6bc8611, Reach::Whole),
    (0x90246184421bc231, Reach::Whole), (0x90d4d7d22c6e6e03, Reach::Edge),
    (0x927ce67659fdb7dd, Reach::Edge), (0x9280ca765a017120, Reach::Whole),
    (0x93e43199e32ec1ff, Reach::Edge), (0x9688ca8755942837, Reach::Whole),
    (0x96b9a783b558336b, Reach::Whole), (0x96e1bc83b579a92e, Reach::Whole),
    (0x9828a7de5a2c996d, Reach::Whole), (0xa040d930428d9d0b, Reach::Edge),
    (0xa329a40cdb04fc4a, Reach::Edge), (0xa3daf3d787064d41, Reach::Whole),
    (0xa5e9e2d9198581de, Reach::Edge), (0xa6fa30519692f94e, Reach::Whole),
    (0xa753ac585b374fef, Reach::Edge), (0xa7b8b8b1c0f3912b, Reach::Edge),
    (0xa8553ecf60b01ad2, Reach::Edge), (0xaabf1578f01bfdbc, Reach::Whole),
    (0xaacced78f027f720, Reach::Whole), (0xad615bab371474a4, Reach::Edge),
    (0xb3291e9f8165484a, Reach::Edge), (0xb6e8921921dc47c1, Reach::Edge),
    (0xbac4220d8e96f670, Reach::Edge), (0xbd2e96a764ff16e5, Reach::Edge),
    (0xc3c3013572754e05, Reach::Edge), (0xc463cdba8e172910, Reach::Whole),
    (0xc67c686c3068fd78, Reach::Edge), (0xc868f5e31ea90e78, Reach::Whole),
    (0xc9f2bb675749a924, Reach::Edge), (0xc9f2c9675749c0ee, Reach::Whole),
    (0xcaa82718f46e383f, Reach::Whole), (0xcc576b0a8c9b927c, Reach::Whole),
    (0xccbff6ff715b5339, Reach::Edge), (0xcde2cbad70ccfeeb, Reach::Whole),
    (0xcfe5e7722b3a37a8, Reach::Whole), (0xd3c78e94623164bd, Reach::Edge),
    (0xd4f74a18fabcab86, Reach::Whole), (0xd5194818fad98e86, Reach::Whole),
    (0xd60eee30618c669c, Reach::Edge), (0xdc907918febcf5dd, Reach::Anywhere),
    (0xdc9e9118fec95c01, Reach::Whole), (0xdcb97118fedfed59, Reach::Whole),
    (0xdcb97d18fee001bd, Reach::Whole), (0xde08259bd0179d78, Reach::Whole),
    (0xdecf8ea6c4f3d443, Reach::Edge), (0xded76b9bd0c7b0a5, Reach::Edge),
    (0xdff46c0dd73959f3, Reach::Whole), (0xe0f0c58862cd1066, Reach::Edge),
    (0xe12b1bd7a9f252b4, Reach::Whole), (0xe13112d7a9f6af17, Reach::Edge),
    (0xe2485446c7b4ec39, Reach::Edge), (0xe39c022d4327443e, Reach::Edge),
    (0xe54253baa03438e0, Reach::Edge), (0xe6fa17d6289383b3, Reach::Edge),
    (0xe71f9e190541507f, Reach::Whole), (0xe7463dc264a9856c, Reach::Edge),
    (0xec9241429bf3ab6c, Reach::Edge), (0xef565c7916c2282e, Reach::Whole),
    (0xef8b99d72158c429, Reach::Whole), (0xf0dc2805d495d618, Reach::Edge),
    (0xf470eba75516bfd6, Reach::Edge), (0xfa7f01e33a7e9596, Reach::Whole),
    (0xffa8d39be2da031f, Reach::Edge),
];

/// Reduces a spelling to what it sounds like when read quickly: lower case, letters only,
/// look-alike spellings merged and doubled letters made single. Blocked fragments go through
/// the same function, so one entry covers its spelling variants.
pub fn skeleton(ascii: &str) -> String {
    let letters: String = ascii.to_lowercase().chars().filter(|c| c.is_ascii_alphabetic()).collect();
    let merged = letters
        .replace("ph", "f")
        .replace("ck", "k")
        .replace("ch", "7") // keep "ch" apart from "c" and "h"
        .replace("kh", "k")
        .replace("qu", "kw")
        .replace(['c', 'q'], "k")
        .replace('x', "ks")
        .replace("oo", "u")
        .replace("ee", "i")
        .replace('y', "i")
        .replace('z', "s");
    let mut out = String::new();
    for c in merged.chars() {
        if !out.ends_with(c) {
            out.push(c);
        }
    }
    out
}

/// FNV-1a, 64 bit. It only has to hide words from casual reading, not to resist an attack.
pub fn hash(text: &str) -> u64 {
    text.bytes().fold(0xcbf2_9ce4_8422_2325, |h, b| (h ^ b as u64).wrapping_mul(0x100_0000_01b3))
}

/// The range of skeleton lengths that blocked fragments have.
const FRAGMENT: std::ops::RangeInclusive<usize> = 3..=10;

fn hits(text: &str, reaches: &[Reach]) -> bool {
    FRAGMENT.contains(&text.len()) && {
        let h = hash(text);
        BLOCKED.iter().any(|(blocked, reach)| *blocked == h && reaches.contains(reach))
    }
}

/// The skeletons of the plain list.
fn awkward() -> &'static BTreeSet<String> {
    static SET: OnceLock<BTreeSet<String>> = OnceLock::new();
    SET.get_or_init(|| AWKWARD.iter().map(|w| skeleton(w)).collect())
}

/// May this name (ASCII spelling) appear on a map?
pub fn is_acceptable(ascii: &str) -> bool {
    use Reach::*;
    for word in ascii.split(' ') {
        let s = skeleton(word);
        if awkward().contains(&s) || hits(&s, &[Whole, Edge]) {
            return false;
        }
        for cut in 0..=s.len() {
            if hits(&s[..cut], &[Edge]) || hits(&s[cut..], &[Edge]) {
                return false;
            }
        }
    }
    let s = skeleton(ascii);
    (0..s.len()).all(|a| FRAGMENT.filter(|n| a + n <= s.len()).all(|n| !hits(&s[a..a + n], &[Anywhere])))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plain_list_matches_whole_words_only() {
        assert!(!is_acceptable("Peru"));
        assert!(!is_acceptable("Tar Peru"));
        assert!(is_acceptable("Perulan"));
        assert!(!is_acceptable("Kongo"));
    }

    #[test]
    fn hashed_list_sees_through_spelling_and_spaces() {
        for bad in ["Glimberwok", "Ta Glimberwok", "Taglimberwokan", "Glim Berwok", "Glymmberwock"] {
            assert!(!is_acceptable(bad), "{bad}");
        }
        assert!(is_acceptable("Glimberok"));
    }

    #[test]
    fn skeleton_merges_spellings() {
        assert_eq!(skeleton("Phoo'cks"), skeleton("fuks"));
        assert_eq!(skeleton("Tazzy"), "tasi");
        assert_ne!(skeleton("chal"), skeleton("kal"));
    }
}
