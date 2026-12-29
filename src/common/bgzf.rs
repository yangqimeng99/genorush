//! Strict, single-pass BGZF validation, including pipes. Generic gzip
//! decoding verifies CRCs but cannot verify the BC offsets or the EOF marker.
use std::io::{self, BufRead, BufReader, Cursor, Read};
use std::path::Path;

use crate::io_utils::open_raw;
use anyhow::Result;

const EOF: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

pub fn open(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    let stream = Blocks {
        raw: BufReader::with_capacity(256 * 1024, open_raw(path)?),
        encoded: Vec::new(),
        decoded: Cursor::new(Vec::new()),
        saw_eof: false,
    };
    Ok(Box::new(BufReader::with_capacity(65536, stream)))
}

struct Blocks<R> {
    raw: R,
    encoded: Vec<u8>,
    decoded: Cursor<Vec<u8>>,
    saw_eof: bool,
}

fn invalid(reason: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

fn block_size(mut fields: &[u8]) -> io::Result<usize> {
    let mut size = None;
    while !fields.is_empty() {
        let [a, b, lo, hi, rest @ ..] = fields else {
            return Err(invalid("invalid BGZF extra field"));
        };
        let n = usize::from(u16::from_le_bytes([*lo, *hi]));
        let Some((field, tail)) = rest.split_at_checked(n) else {
            return Err(invalid("short BGZF extra field"));
        };
        if [*a, *b] == *b"BC" {
            if n != 2 || size.is_some() {
                return Err(invalid("invalid BGZF BC field"));
            }
            size = Some(usize::from(u16::from_le_bytes([field[0], field[1]])) + 1);
        }
        fields = tail;
    }
    size.ok_or_else(|| invalid("missing BGZF BC field"))
}

impl<R: BufRead> Blocks<R> {
    fn decode(&mut self) -> io::Result<()> {
        let buf = &mut self.encoded;
        buf.resize(12, 0);
        self.raw.read_exact(buf)?;
        if buf[..4] != [31, 139, 8, 4] {
            return Err(invalid("expected a BGZF member"));
        }
        let header = 12 + usize::from(u16::from_le_bytes([buf[10], buf[11]]));
        buf.resize(header, 0);
        self.raw.read_exact(&mut buf[12..])?;
        let size = block_size(&buf[12..])?;
        if size < header + 10 {
            return Err(invalid("invalid BGZF BSIZE"));
        }
        buf.resize(size, 0);
        self.raw.read_exact(&mut buf[header..])?;
        self.saw_eof = buf.as_slice() == EOF;
        self.decoded.set_position(0);
        let out = self.decoded.get_mut();
        out.clear();
        let mut gz = flate2::bufread::GzDecoder::new(buf.as_slice());
        gz.by_ref().take(65537).read_to_end(out)?;
        if out.len() > 65536 || !gz.into_inner().is_empty() {
            return Err(invalid("invalid BGZF block length"));
        }
        Ok(())
    }
}

impl<R: BufRead> Read for Blocks<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        loop {
            let n = self.decoded.read(buf)?;
            if n > 0 {
                return Ok(n);
            }
            if self.raw.fill_buf()?.is_empty() {
                return if self.saw_eof {
                    Ok(0)
                } else {
                    Err(invalid("missing final BGZF EOF marker"))
                };
            }
            // Concatenated files can have empty members between data blocks.
            self.decode()?;
        }
    }
}
