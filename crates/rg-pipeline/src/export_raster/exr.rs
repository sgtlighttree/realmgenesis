//! A minimal OpenEXR writer: one 32-bit float channel, scanlines, ZIP compression.
//!
//! Why not the `exr` crate (1.74, BSD-3-Clause, pure Rust)? It would do the job, but it adds
//! about five crates to the tree (~22,000 lines in `exr` alone) for one file layout that
//! takes about a hundred lines here. ZIP only needs `flate2`, which `png` already pulls in.
//! If we ever **read** EXR files (imports), use the crate: reading means handling every
//! layout other programs write.
//!
//! Format: <https://openexr.com/en/latest/OpenEXRFileLayout.html>. The writer streams: it
//! holds one block of 16 rows at a time and fills in the block offsets at the end.

use std::io::{self, Seek, SeekFrom, Write};

/// Rows per compressed block. Fixed by the format for ZIP compression.
pub const ROWS_PER_BLOCK: usize = 16;

/// Writes a one-channel float image, top row first.
pub struct ExrWriter<W: Write + Seek> {
    out: W,
    width: usize,
    height: usize,
    /// Where the block offset table starts in the file.
    table_at: u64,
    /// File position of every block written so far.
    offsets: Vec<u64>,
    /// Bytes of the block being filled (little-endian floats).
    block: Vec<u8>,
    rows_done: usize,
}

impl<W: Write + Seek> ExrWriter<W> {
    /// Write the header. `channel` is the channel's name: "Y" is the standard name for a
    /// single greyscale channel. `comments` is stored as the standard text attribute.
    pub fn new(mut out: W, width: u32, height: u32, channel: &str, comments: &str) -> io::Result<Self> {
        let mut h: Vec<u8> = Vec::new();
        h.extend(20000630u32.to_le_bytes()); // magic number
        h.extend(2u32.to_le_bytes()); // version 2, no flags: a single scanline image

        let mut channels = Vec::new();
        channels.extend(channel.as_bytes());
        channels.push(0);
        channels.extend(2u32.to_le_bytes()); // pixel type: 32-bit float
        channels.extend([0u8; 4]); // "perceptually linear" hint (unused) and 3 reserved bytes
        channels.extend(1u32.to_le_bytes()); // x sampling
        channels.extend(1u32.to_le_bytes()); // y sampling
        channels.push(0); // end of the channel list

        // A window is xmin, ymin, xmax, ymax, all inclusive.
        let window: Vec<u8> = [0, 0, width - 1, height - 1].iter().flat_map(|v: &u32| v.to_le_bytes()).collect();
        attribute(&mut h, "channels", "chlist", &channels);
        attribute(&mut h, "comments", "string", comments.as_bytes());
        attribute(&mut h, "compression", "compression", &[3]); // ZIP, 16 rows per block
        attribute(&mut h, "dataWindow", "box2i", &window);
        attribute(&mut h, "displayWindow", "box2i", &window);
        attribute(&mut h, "lineOrder", "lineOrder", &[0]); // top row first
        attribute(&mut h, "pixelAspectRatio", "float", &1f32.to_le_bytes());
        attribute(&mut h, "screenWindowCenter", "v2f", &[0; 8]);
        attribute(&mut h, "screenWindowWidth", "float", &1f32.to_le_bytes());
        h.push(0); // end of the header

        out.write_all(&h)?;
        let table_at = out.stream_position()?;
        let blocks = (height as usize).div_ceil(ROWS_PER_BLOCK);
        out.write_all(&vec![0u8; blocks * 8])?; // the offset table, filled in by `finish`
        Ok(Self {
            out,
            width: width as usize,
            height: height as usize,
            table_at,
            offsets: Vec::with_capacity(blocks),
            block: Vec::with_capacity(width as usize * ROWS_PER_BLOCK * 4),
            rows_done: 0,
        })
    }

    /// Append whole rows (any number of them).
    pub fn write_rows(&mut self, values: &[f32]) -> io::Result<()> {
        for row in values.chunks(self.width) {
            if row.len() != self.width || self.rows_done == self.height {
                return Err(io::Error::other("EXR: rows don't match the image size"));
            }
            for v in row {
                self.block.extend_from_slice(&v.to_le_bytes());
            }
            self.rows_done += 1;
            if self.rows_done.is_multiple_of(ROWS_PER_BLOCK) || self.rows_done == self.height {
                self.write_block()?;
            }
        }
        Ok(())
    }

    fn write_block(&mut self) -> io::Result<()> {
        let first_row = self.offsets.len() * ROWS_PER_BLOCK;
        self.offsets.push(self.out.stream_position()?);
        let packed = zip(&self.block)?;
        // The format's rule: a block that doesn't shrink is stored as it is, and readers
        // recognise it by its size.
        let data = if packed.len() < self.block.len() { &packed } else { &self.block };
        self.out.write_all(&(first_row as i32).to_le_bytes())?;
        self.out.write_all(&(data.len() as i32).to_le_bytes())?;
        self.out.write_all(data)?;
        self.block.clear();
        Ok(())
    }

    /// Fill in the offset table. Fails if rows are missing.
    pub fn finish(mut self) -> io::Result<W> {
        if self.rows_done != self.height {
            return Err(io::Error::other(format!("EXR: {} of {} rows written", self.rows_done, self.height)));
        }
        self.out.seek(SeekFrom::Start(self.table_at))?;
        for o in &self.offsets {
            self.out.write_all(&o.to_le_bytes())?;
        }
        self.out.seek(SeekFrom::End(0))?;
        self.out.flush()?;
        Ok(self.out)
    }
}

/// Header attribute: name, type, size, value.
fn attribute(h: &mut Vec<u8>, name: &str, kind: &str, value: &[u8]) {
    h.extend(name.as_bytes());
    h.push(0);
    h.extend(kind.as_bytes());
    h.push(0);
    h.extend((value.len() as u32).to_le_bytes());
    h.extend(value);
}

/// OpenEXR's ZIP: split the bytes into even and odd positions, store each as the difference
/// from the one before (plus 128), then zlib. The split is made for 16-bit floats; on 32-bit
/// ones it saves less (see the design doc for sizes), but every reader supports it.
fn zip(raw: &[u8]) -> io::Result<Vec<u8>> {
    let mut bytes: Vec<u8> = raw.iter().step_by(2).chain(raw.iter().skip(1).step_by(2)).copied().collect();
    let mut previous = bytes[0];
    for b in &mut bytes[1..] {
        let current = *b;
        *b = current.wrapping_sub(previous).wrapping_add(128);
        previous = current;
    }
    let mut z = flate2::write::ZlibEncoder::new(Vec::with_capacity(raw.len() / 2), flate2::Compression::new(4));
    z.write_all(&bytes)?;
    z.finish()
}

/// Reads back what [`ExrWriter`] writes (tests only; not a general EXR reader).
#[cfg(test)]
pub(crate) fn read_back(file: &[u8]) -> (usize, usize, Vec<f32>) {
    use std::io::Read;
    let int = |at: usize| i32::from_le_bytes(file[at..at + 4].try_into().unwrap());
    assert_eq!((int(0), int(4)), (20000630, 2));
    let text = |at: &mut usize| {
        let len = file[*at..].iter().position(|&b| b == 0).unwrap();
        let s = String::from_utf8(file[*at..*at + len].to_vec()).unwrap();
        *at += len + 1;
        s
    };
    let (mut at, mut width, mut height) = (8, 0, 0);
    while file[at] != 0 {
        let (name, _kind) = (text(&mut at), text(&mut at));
        let size = int(at) as usize;
        at += 4;
        if name == "dataWindow" {
            (width, height) = (int(at + 8) as usize + 1, int(at + 12) as usize + 1);
        }
        at += size;
    }
    at += 1;
    let mut out = Vec::new();
    for b in 0..height.div_ceil(ROWS_PER_BLOCK) {
        let offset = u64::from_le_bytes(file[at + b * 8..at + b * 8 + 8].try_into().unwrap()) as usize;
        assert_eq!(int(offset) as usize, b * ROWS_PER_BLOCK, "block row");
        let size = int(offset + 4) as usize;
        let data = &file[offset + 8..offset + 8 + size];
        let rows = ROWS_PER_BLOCK.min(height - b * ROWS_PER_BLOCK);
        let raw = if size == rows * width * 4 {
            data.to_vec()
        } else {
            let mut d = Vec::new();
            flate2::read::ZlibDecoder::new(data).read_to_end(&mut d).unwrap();
            for i in 1..d.len() {
                d[i] = d[i].wrapping_add(d[i - 1]).wrapping_sub(128);
            }
            let half = d.len().div_ceil(2);
            (0..d.len()).map(|i| if i % 2 == 0 { d[i / 2] } else { d[half + i / 2] }).collect()
        };
        assert_eq!(raw.len(), rows * width * 4);
        out.extend(raw.as_chunks::<4>().0.iter().map(|b| f32::from_le_bytes(*b)));
    }
    (width, height, out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn round_trip(w: u32, h: u32, f: impl Fn(usize) -> f32) -> usize {
        let v: Vec<f32> = (0..(w * h) as usize).map(f).collect();
        let mut e = ExrWriter::new(io::Cursor::new(Vec::new()), w, h, "Y", "test").unwrap();
        // Rows arrive in uneven batches, as at the end of an image.
        for part in v.chunks(w as usize * 7) {
            e.write_rows(part).unwrap();
        }
        let file = e.finish().unwrap().into_inner();
        let (rw, rh, back) = read_back(&file);
        assert_eq!((rw, rh), (w as usize, h as usize));
        assert!(back.iter().zip(&v).all(|(a, b)| a.to_bits() == b.to_bits()), "{w}x{h}");
        file.len()
    }

    #[test]
    fn values_survive_bit_for_bit() {
        // Repeating rows compress; 37 rows leave a short last block.
        let size = round_trip(64, 37, |i| (i % 64) as f32 * 0.7);
        assert!(size < 64 * 37 * 4 / 2, "repeating data should shrink: {size}");
        // Random bits don't compress, so their blocks are stored raw.
        round_trip(33, 16, |i| f32::from_bits((i as u32).wrapping_mul(0x9E37_79B9) & 0x7F7F_FFFF));
        round_trip(1, 1, |_| -10994.0);
    }

    #[test]
    fn missing_or_extra_rows_are_errors() {
        let new = || ExrWriter::new(io::Cursor::new(Vec::new()), 4, 2, "Y", "").unwrap();
        let mut short = new();
        short.write_rows(&[0.0; 4]).unwrap();
        assert!(short.finish().is_err());
        assert!(new().write_rows(&[0.0; 12]).is_err());
        assert!(new().write_rows(&[0.0; 6]).is_err());
    }
}
