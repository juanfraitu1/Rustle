//! FASTA reader that keeps the full header lines; a name ending in `.gz` is inflated.

use anyhow::{bail, Result};
use std::io::BufRead;

/// All records; headers without the leading '>'. Sequence data before the first '>' is an error (the sandbox glued it onto
/// the first record, and read a file that is not FASTA as one garbage record); blank lines there are harmless.
pub fn read_fasta(path: &str) -> Result<Vec<(String, Vec<u8>)>> {
    let mut reader = crate::open_text(path)?;
    let mut seqs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut line = Vec::new();
    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            return Ok(seqs);
        }
        if line[0] == b'>' {
            seqs.push((String::from_utf8_lossy(&line[1..]).trim_end().to_string(), Vec::new()));
        } else if let Some((_, seq)) = seqs.last_mut() {
            seq.extend(line.iter().copied().filter(|b| !b.is_ascii_whitespace()));
        } else if !line.trim_ascii().is_empty() {
            bail!("sequence data before the first '>'");
        }
    }
}
