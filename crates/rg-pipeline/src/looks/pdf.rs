//! Finished maps as PDF: in their own size, and cut up into A4 sheets for a printer at home.

use super::fonts;
use super::page::{MM, Paper};
use krilla::geom::{PathBuilder, Point, Rect, Size, Transform};
use krilla::page::PageSettings;
use krilla::paint::Stroke;
use krilla::surface::Surface;
use krilla::text::{Font, TextDirection};
use krilla_svg::{SurfaceExt, SvgSettings};
use std::sync::Arc;
/// `krilla` reads SVGs with an older `usvg` than ours.
use usvg_for_pdf as usvg;

/// What home printers leave white, and where the marks are.
const MARGIN: f64 = 10.0 * MM;
/// By this much the sheets overlap, to be glued.
const OVERLAP: f64 = 10.0 * MM;

/// A map from [`super::svg`], ready to be written.
pub struct Pdf {
    map: usvg::Tree,
    size: Size,
    title: String,
}

fn wrong(e: impl std::fmt::Debug) -> String {
    format!("can't write the PDF: {e:?}")
}

impl Pdf {
    pub fn new(svg: &str, title: &str, paper: Paper, upright: bool) -> Result<Self, String> {
        // As `fonts::database`, for the older `usvg`.
        let mut db = usvg::fontdb::Database::new();
        fonts::all().for_each(|f| db.load_font_data(f.to_vec()));
        db.set_serif_family(fonts::FELL);
        db.set_sans_serif_family(fonts::ALEGREYA_SANS);
        let options = usvg::Options { fontdb: Arc::new(db), font_family: fonts::ALEGREYA_SANS.into(), ..Default::default() };
        let map = usvg::Tree::from_str(svg, &options).map_err(wrong)?;
        let size = paper.size(upright);
        let size = Size::from_wh(size.x as f32, size.y as f32).ok_or("a page needs a size")?;
        Ok(Self { map, size, title: title.into() })
    }

    fn draw(&self, on: &mut Surface) -> Result<(), String> {
        // As a thing of its own the map is stored once, however many sheets show it.
        on.push_isolated();
        let drawn = on.draw_svg(&self.map, self.size, SvgSettings::default());
        on.pop();
        drawn.ok_or_else(|| "can't write the map as PDF".into())
    }

    fn document(&self) -> krilla::Document {
        let mut d = krilla::Document::new();
        d.set_metadata(krilla::metadata::Metadata::new().title(self.title.clone()).creator("RealmGenesis".into()));
        d
    }

    /// One page with all of it.
    pub fn whole(&self) -> Result<Vec<u8>, String> {
        let mut d = self.document();
        let mut page = d.start_page_with(PageSettings::new(self.size));
        let mut on = page.surface();
        self.draw(&mut on)?;
        on.finish();
        page.finish();
        d.finish().map_err(wrong)
    }

    /// In its true size on A4 sheets that overlap. Marks show where the next sheet begins. None if
    /// one sheet is enough.
    pub fn sheets(&self) -> Result<Option<Vec<u8>>, String> {
        let map = [self.size.width() as f64, self.size.height() as f64];
        let Some(cut) = Cut::fewest(map) else { return Ok(None) };
        let font = Font::new(fonts::regular().to_vec().into(), 0).ok_or("the font is broken")?;
        let thin = Stroke { width: 0.5, ..Default::default() };
        let mut d = self.document();
        for row in 0..cut.count[1] {
            for column in 0..cut.count[0] {
                let mut page = d.start_page_with(PageSettings::new(Size::from_wh(cut.sheet[0] as f32, cut.sheet[1] as f32).ok_or("a sheet needs a size")?));
                let mut on = page.surface();
                let from = [column as f64 * cut.step(0), row as f64 * cut.step(1)];
                // The last ones end where the map does.
                let shown = [0, 1].map(|k| cut.area(k).min(map[k] - from[k]));
                let clip = {
                    let mut p = PathBuilder::new();
                    p.push_rect(Rect::from_xywh(MARGIN as f32, MARGIN as f32, shown[0] as f32, shown[1] as f32).ok_or("a sheet shows nothing")?);
                    p.finish().ok_or("a sheet shows nothing")?
                };
                on.push_clip_path(&clip, &Default::default());
                on.push_transform(&Transform::from_translate((MARGIN - from[0]) as f32, (MARGIN - from[1]) as f32));
                self.draw(&mut on)?;
                on.pop();
                on.pop();

                on.set_fill(None);
                on.set_stroke(Some(thin.clone()));
                let mut marks = PathBuilder::new();
                let mut mark = |a: [f64; 2], b: [f64; 2]| {
                    marks.move_to(a[0] as f32, a[1] as f32);
                    marks.line_to(b[0] as f32, b[1] as f32);
                };
                // Next to the picture, in the margin.
                let (near, far) = (MARGIN - 1.0 * MM, MARGIN - 5.0 * MM);
                let end = shown.map(|v| MARGIN + v);
                if column + 1 < cut.count[0] {
                    let x = MARGIN + cut.step(0);
                    mark([x, near], [x, far]);
                    mark([x, end[1] + 1.0 * MM], [x, end[1] + 5.0 * MM]);
                }
                if row + 1 < cut.count[1] {
                    let y = MARGIN + cut.step(1);
                    mark([near, y], [far, y]);
                    mark([end[0] + 1.0 * MM, y], [end[0] + 5.0 * MM, y]);
                }
                if let Some(marks) = marks.finish() {
                    on.draw_path(&marks);
                }
                on.set_stroke(None);
                on.set_fill(Some(Default::default()));
                let first = row + column == 0;
                let help = if first { ". Print at 100%. Cut each sheet along the left and upper edge of its picture, then glue it onto its neighbors, up to the marks." } else { "" };
                let words = format!("Row {}, sheet {}{help}", row + 1, column + 1);
                on.draw_text(Point::from_xy(MARGIN as f32, (MARGIN - 6.0 * MM) as f32), font.clone(), 8.0, &words, false, TextDirection::Auto);
                on.finish();
                page.finish();
            }
        }
        d.finish().map(Some).map_err(wrong)
    }
}

/// How a map is divided, all in points, across and down.
#[derive(Debug, PartialEq)]
struct Cut {
    sheet: [f64; 2],
    count: [usize; 2],
}

impl Cut {
    /// What a sheet can show.
    fn area(&self, k: usize) -> f64 {
        self.sheet[k] - 2.0 * MARGIN
    }

    /// From one sheet to the next.
    fn step(&self, k: usize) -> f64 {
        self.area(k) - OVERLAP
    }

    /// Upright or lying sheets, whichever needs fewer. None: the map is no larger than a sheet.
    fn fewest(map: [f64; 2]) -> Option<Self> {
        let cut = |upright: bool| {
            let size = Paper::A4.size(upright);
            let mut c = Self { sheet: size.into(), count: [1, 1] };
            // Never a last sheet with less than a hair on it.
            c.count = [0, 1].map(|k| ((map[k] - c.area(k) - 0.01) / c.step(k)).ceil().max(0.0) as usize + 1);
            c
        };
        let fits = [true, false].iter().any(|&u| {
            let s = Paper::A4.size(u);
            map[0] <= s.x + 0.1 && map[1] <= s.y + 0.1
        });
        if fits { None } else { [cut(true), cut(false)].into_iter().min_by_key(|c| c.count[0] * c.count[1]) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sheets_cover_the_map() {
        for (paper, most) in [(Paper::A3, 4), (Paper::A2, 8)] {
            for upright in [true, false] {
                let map: [f64; 2] = paper.size(upright).into();
                let c = Cut::fewest(map).unwrap();
                assert!(c.count[0] * c.count[1] <= most, "{paper:?}: {c:?}");
                for k in [0, 1] {
                    let covered = c.step(k) * (c.count[k] - 1) as f64 + c.area(k);
                    assert!(covered >= map[k] - 0.1 && covered - c.step(k) < map[k], "{c:?}");
                }
            }
        }
        assert_eq!(Cut::fewest(Paper::A4.size(false).into()), None);
    }

    /// The page is as large as the paper, and more sheets don't make a much larger file.
    #[test]
    fn a_map_is_stored_once() {
        let line: String = (0..20_000).map(|i| format!("L{} {}", (i * 7919) % 1190, (i * 104_729) % 841)).collect();
        let svg = format!(r#"<svg xmlns="http://www.w3.org/2000/svg" width="420mm" height="297mm" viewBox="0 0 1190.55 841.89"><path d="M0 0{line}" stroke="black"/><text x="100" y="100" font-family="Alegreya Sans">Ümem</text></svg>"#);
        let pdf = Pdf::new(&svg, "A map", Paper::A3, false).unwrap();
        let (whole, sheets) = (pdf.whole().unwrap(), pdf.sheets().unwrap().unwrap());
        assert!(whole.starts_with(b"%PDF") && whole.len() > 50_000);
        assert!(sheets.len() < whole.len() + 40_000, "{} and {}", whole.len(), sheets.len());
        assert!(String::from_utf8_lossy(&whole).contains("[0 0 1190.5"));
        assert!(Pdf::new(&svg, "A map", Paper::A4, false).unwrap().sheets().unwrap().is_none());
    }
}
