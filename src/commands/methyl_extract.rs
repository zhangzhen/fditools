//! CLI wrapper for `fdi methyl-extract`.

use std::io::{self, Write as _};
use std::path::PathBuf;

use anyhow::{Context as _, Result};
use clap::Parser;
use fditools_lib::methyl_extract::{self, MethylExtractConfig, YesNo};

/// Extract single-molecule footprinting methylation and reconciled variant calls.
#[derive(Parser, Debug)]
#[command(rename_all = "kebab-case")]
pub struct MethylExtractArgs {
    /// Coordinate-sorted, indexed input BAM alignment file.
    #[arg(short = 'a', long)]
    pub alignment: PathBuf,

    /// Indexed reference FASTA file (.fai, plus .gzi if BGZF-compressed).
    #[arg(short = 'r', long)]
    pub reference: PathBuf,

    /// Output path for the 13-column post-reconciliation BED.
    #[arg(short = 'o', long)]
    pub output: PathBuf,

    /// Output path for the 10-column pre-reconciliation BED.
    #[arg(long)]
    pub output_all: PathBuf,

    /// Sample/cell prefix prepended to cell barcodes in column 10.
    #[arg(long)]
    pub cell_prefix: String,

    /// Optional BGZF-compressed truth VCF (.tbi or .csi required alongside).
    #[arg(long)]
    pub truth_vcf: Option<PathBuf>,

    /// Number of worker threads.
    #[arg(short = 'c', long, default_value_t = 1)]
    pub cpu: usize,

    /// Bases to trim from the 5' forward and 3' reverse ends of each read pair.
    #[arg(short = 't', long, default_value_t = 15)]
    pub trimming_tn5: u64,

    /// Strict minimum mapping quality threshold (mapq > threshold).
    #[arg(short = 'q', long, default_value_t = 5)]
    pub map_quality_filter: u8,

    /// Minimum Phred base quality required for a usable observation.
    #[arg(long, default_value_t = 20)]
    pub min_base_qual: u8,

    /// Retain unconverted fragments with zero CT and GA conversions (Y/N).
    #[arg(long, default_value = "Y")]
    pub atac: YesNo,

    /// Remove chimeric fragments with non-overlapping CT and GA conversion spans (Y/N).
    #[arg(long, default_value = "Y")]
    pub remove_chimera: YesNo,

    /// Genomic chunk width in base pairs.
    #[arg(long, default_value_t = 10_000_000)]
    pub chunk_size: u64,
}

impl MethylExtractArgs {
    /// Run `fdi methyl-extract` and write legacy 32-bin context counts to stdout.
    ///
    /// # Errors
    ///
    /// Propagates any validation, I/O, or BAM/FASTA/VCF processing error.
    pub fn run(self) -> Result<()> {
        let config = MethylExtractConfig {
            alignment: self.alignment,
            reference: self.reference,
            output: self.output,
            output_all: self.output_all,
            truth_vcf: self.truth_vcf,
            cell_prefix: self.cell_prefix,
            cpu: self.cpu,
            trimming_tn5: self.trimming_tn5,
            map_quality_filter: self.map_quality_filter,
            min_base_qual: self.min_base_qual,
            retain_unconverted: self.atac,
            remove_chimera: self.remove_chimera,
            chunk_size: self.chunk_size,
        };

        let report = methyl_extract::run(&config)?;
        log::info!(
            "methyl-extract finished: pre_rows={}, post_rows={}, missing_mates={}",
            report.pre_rows_written,
            report.post_rows_written,
            report.missing_mates
        );

        let mut stdout = io::stdout().lock();
        stdout
            .write_all(report.counts.format_tsv().as_bytes())
            .context("failed to write 32-bin context counts to stdout")?;
        stdout.flush().context("failed to flush stdout")?;
        Ok(())
    }
}
