//! Output writers for the alignments, missing-data report, optional neighbor-joining
//! trees and optional recombination plot.
use anyhow::Result;
use std::ffi::OsStr;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

// Derive all output filenames from one prefix so `-o results/foo` writes
// `results/foo_filtered_alignment.fas`, `results/foo_filtered_missing.tsv`, and so on.
fn build_path(base: &Path, suffix: &str, ext: &str) -> PathBuf {
    let base_name = base.file_name().unwrap_or_else(|| OsStr::new("output"));
    let mut name = base_name.to_os_string();
    name.push(suffix);
    name.push(".");
    name.push(ext);
    let mut path = base.parent().map(Path::to_path_buf).unwrap_or_default();
    path.push(name);
    path
}

/// Paths of the output files, derived from the `-o` prefix.
pub struct OutputPaths {
    /// The prefix itself.
    pub prefix: PathBuf,
    /// Alignment before recombination masking.
    pub raw_alignment: PathBuf,
    /// Final alignment (recombinant SNPs masked, failing columns removed).
    pub filtered_alignment: PathBuf,
    /// Missing data per isolate in the raw alignment.
    pub raw_missing: PathBuf,
    /// Missing data per isolate in the filtered alignment.
    pub filtered_missing: PathBuf,
    /// NJ tree of the raw alignment (`--nj`).
    pub raw_tree: PathBuf,
    /// NJ tree of the filtered alignment (`--nj`).
    pub filtered_tree: PathBuf,
    /// Recombination plot (`--plot`).
    pub plot: PathBuf,
    /// Run log.
    pub log: PathBuf,
}

pub fn output_paths(out_base: &Path) -> OutputPaths {
    OutputPaths {
        prefix: out_base.to_path_buf(),
        raw_alignment: build_path(out_base, "_raw_alignment", "fas"),
        filtered_alignment: build_path(out_base, "_filtered_alignment", "fas"),
        raw_missing: build_path(out_base, "_raw_missing", "tsv"),
        filtered_missing: build_path(out_base, "_filtered_missing", "tsv"),
        raw_tree: build_path(out_base, "_raw_NJ", "tree"),
        filtered_tree: build_path(out_base, "_filtered_NJ", "tree"),
        plot: build_path(out_base, "_recombination", "gff"),
        log: build_path(out_base, "", "log"),
    }
}

/// Number of columns of an alignment, and of those without two different bases.
pub struct AlignmentSummary {
    pub length: usize,
    pub constant: usize,
}

/// Write an alignment in FASTA format (one row per isolate) and summarise it.
pub fn write_alignment(
    path: &Path,
    names: &[String],
    rows: &[Vec<u8>],
) -> Result<AlignmentSummary> {
    let total_len = rows.first().map(|v| v.len()).unwrap_or(0);
    let constant = (0..total_len)
        .filter(|&column| {
            let mut base = None;
            rows.iter().all(|row| match row[column] {
                b'-' | b'N' => true,
                b => {
                    base.is_none_or(|previous| previous == b) && {
                        base = Some(b);
                        true
                    }
                }
            })
        })
        .count();
    // FASTA output is wrapped at 60 characters for broad tool compatibility.
    let mut w = BufWriter::new(File::create(path)?);
    for (isolate, name) in names.iter().enumerate() {
        writeln!(w, ">{}", name)?;
        for ch in rows[isolate].chunks(60) {
            w.write_all(ch)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()?;
    Ok(AlignmentSummary {
        length: total_len,
        constant,
    })
}

/// Isolates with at least this percentage of missing data in the raw alignment are
/// reported in a warning at the end of the run.
pub const MISSING_WARNING_PCT: f64 = 40.0;

/// Write the percentage of missing cells of each isolate in an alignment, and return
/// these percentages (one per isolate, in the order of `names`).
pub fn write_missing(path: &Path, names: &[String], rows: &[Vec<u8>]) -> Result<Vec<f64>> {
    // Per-isolate missingness helps users identify problematic samples.
    let mut tw = BufWriter::new(File::create(path)?);
    writeln!(tw, "isolate\tpct_missing")?;
    let mut percentages = Vec::with_capacity(names.len());
    for (isolate, name) in names.iter().enumerate() {
        let len = rows[isolate].len().max(1);
        let m = rows[isolate]
            .iter()
            .filter(|&&b| b == b'-' || b == b'N')
            .count();
        let pct = 100.0 * m as f64 / len as f64;
        writeln!(tw, "{}\t{:.1}", name, pct)?;
        percentages.push(pct);
    }
    tw.flush()?;
    Ok(percentages)
}

/// Isolates with at least [`MISSING_WARNING_PCT`] percent of missing data,
/// with that percentage, from the most to the least incomplete (ties keep the input
/// order).
pub fn high_missing_isolates(names: &[String], percentages: &[f64]) -> Vec<(String, f64)> {
    let mut flagged: Vec<(String, f64)> = names
        .iter()
        .zip(percentages)
        .filter(|(_, &pct)| pct >= MISSING_WARNING_PCT)
        .map(|(name, &pct)| (name.clone(), pct))
        .collect();
    flagged.sort_by(|a, b| b.1.total_cmp(&a.1));
    flagged
}

/// Warning about the isolates returned by [`high_missing_isolates`], one isolate per
/// line, or `None` when there is none.
pub fn high_missing_warning(flagged: &[(String, f64)]) -> Option<String> {
    if flagged.is_empty() {
        return None;
    }
    let mut text = format!(
        "\n!!! WARNING: the following isolates have at least {MISSING_WARNING_PCT:.0}% of missing data in the raw alignment:"
    );
    for (name, pct) in flagged {
        text.push_str(&format!("\n  {pct:5.1}%  {name}"));
    }
    // Trailing newline: leaves an empty line after the list.
    text.push('\n');
    Some(text)
}

/// Write a tree in Newick format (see [`crate::phylo`]).
pub fn write_nj_tree(path: &Path, tree: &str) -> Result<()> {
    let mut tw = BufWriter::new(File::create(path)?);
    writeln!(tw, "{}", tree)?;
    tw.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(n: &[&str]) -> Vec<String> {
        n.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn missing_percentages_count_gaps_and_ns() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("missing.tsv");
        let rows = vec![b"ACGT".to_vec(), b"A-N-".to_vec(), b"ACG-".to_vec()];
        let pct = write_missing(&path, &names(&["a", "b", "c"]), &rows).unwrap();
        assert_eq!(pct, [0.0, 75.0, 25.0]);
        let text = std::fs::read_to_string(&path).unwrap();
        assert_eq!(text, "isolate\tpct_missing\na\t0.0\nb\t75.0\nc\t25.0\n");
    }

    #[test]
    fn threshold_is_inclusive_and_flagged_isolates_are_sorted() {
        let n = names(&["a", "b", "c", "d", "e"]);
        let flagged = high_missing_isolates(&n, &[10.0, 40.0, 55.5, 39.9, 55.5]);
        let flagged: Vec<(&str, f64)> = flagged.iter().map(|(n, p)| (n.as_str(), *p)).collect();
        assert_eq!(flagged, [("c", 55.5), ("e", 55.5), ("b", 40.0)]);
        assert!(high_missing_isolates(&n, &[0.0, 39.9, 1.0, 2.0, 3.0]).is_empty());
    }

    #[test]
    fn no_warning_without_flagged_isolates() {
        assert_eq!(high_missing_warning(&[]), None);
    }

    #[test]
    fn warning_lists_one_isolate_per_line() {
        let flagged = vec![("iso 1".to_string(), 72.34), ("iso2".to_string(), 41.0)];
        let text = high_missing_warning(&flagged).unwrap();
        assert!(text.contains("WARNING"), "{text}");
        assert!(
            text.contains("at least 40% of missing data in the raw alignment:"),
            "{text}"
        );
        let lines: Vec<&str> = text.lines().collect();
        assert!(lines.contains(&"   72.3%  iso 1"), "{text}");
        assert!(lines.contains(&"   41.0%  iso2"), "{text}");
    }
}
