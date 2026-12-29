//! Shared VCF text scan after noodles has parsed the header.
use std::io::BufRead;

use anyhow::{ensure, Context, Result};

/// A truncated last line can end right after REF or mid-sample list. Check
/// the column count before trusting the prefix, even without a final newline.
/// This is not a genotype or INFO validator.
pub fn scan(
    input: &mut impl BufRead,
    header: &noodles_vcf::Header,
    mut visit: impl FnMut(&str, usize, &[u8]),
) -> Result<()> {
    let n = header.sample_names().len();
    let expected = if n == 0 { 8 } else { 9 + n };
    let mut line = String::new();
    let mut index = 0u64;
    loop {
        line.clear();
        if input.read_line(&mut line)? == 0 {
            break;
        }
        index += 1;
        let row = line.trim_end_matches(['\r', '\n']);
        let mut fields = row.split('\t');
        let mut required = || {
            fields
                .next()
                .filter(|v| !v.is_empty())
                .with_context(|| format!("missing field in VCF record #{index}"))
        };
        let chrom = required()?;
        let pos = required()?
            .parse::<usize>()
            .with_context(|| format!("invalid VCF POS at record #{index}"))?;
        required()?; // ID
        let allele = required()?;
        let mut actual = 4;
        for field in fields {
            ensure!(!field.is_empty(), "empty field at VCF record #{index}");
            actual += 1;
        }
        ensure!(
            actual == expected,
            "VCF record #{index}: expected {expected} columns, found {actual}"
        );
        visit(chrom, pos, allele.as_bytes());
    }
    Ok(())
}
