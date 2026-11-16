//! FASTA input and aligned-FASTA output.

use std::fs;
use std::io::{self, BufWriter, Write};
use std::path::Path;

/// One input sequence: the full header line (without `>`) and its residues.
#[derive(Clone, Debug)]
pub struct Record {
    pub header: String,
    pub residues: Vec<u8>,
}

/// Read a FASTA file. Gap characters and whitespace inside sequences are dropped.
pub fn read_fasta(path: &Path) -> io::Result<Vec<Record>> {
    let text = fs::read_to_string(path)?;
    let mut records: Vec<Record> = Vec::new();
    for line in text.lines() {
        let line = line.trim_end();
        if let Some(header) = line.strip_prefix('>') {
            records.push(Record {
                header: header.to_string(),
                residues: Vec::new(),
            });
        } else if let Some(record) = records.last_mut() {
            record.residues.extend(
                line.bytes()
                    .filter(|b| !b.is_ascii_whitespace() && !is_gap(*b)),
            );
        } else if !line.trim().is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{}: sequence data before the first header", path.display()),
            ));
        }
    }
    if records.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{}: no sequences", path.display()),
        ));
    }
    Ok(records)
}

fn is_gap(byte: u8) -> bool {
    matches!(byte, b'-' | b'.' | b'~')
}

/// Write aligned rows in input order, 80 columns per line.
pub fn write_alignment(path: &Path, records: &[Record], rows: &[Vec<u8>]) -> io::Result<()> {
    let mut out = BufWriter::new(fs::File::create(path)?);
    for (record, row) in records.iter().zip(rows) {
        out.write_all(b">")?;
        out.write_all(record.header.as_bytes())?;
        out.write_all(b"\n")?;
        for chunk in row.chunks(80) {
            out.write_all(chunk)?;
            out.write_all(b"\n")?;
        }
    }
    out.flush()
}
