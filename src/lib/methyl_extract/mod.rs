//! Single-molecule footprinting methylation and variant extraction (`fdi methyl-extract`).

pub mod bed;
pub mod caller;
pub mod chunk;
pub mod overlap;
pub mod truth;
pub mod types;

use std::fs::File;
use std::io::{BufWriter, Write as _};
use std::path::PathBuf;
use std::sync::Arc;

use anyhow::{bail, Context as _, Result};
use rayon::prelude::*;
use seqair::bam::IndexedBamReader;
use seqair::fasta::IndexedFastaReader;

use self::bed::{write_post_row, write_pre_row};
use self::chunk::{process_chunk, ChunkOutput, ChunkParams, ChunkSpec};
use self::overlap::OverlapParams;
use self::truth::TruthIndex;
pub use self::types::{ContextCounts, ExtractReport, YesNo};

const OUTPUT_BUFFER_BYTES: usize = 1 << 20;

/// Configuration for [`run`].
#[derive(Debug, Clone)]
pub struct MethylExtractConfig {
    /// Coordinate-sorted, indexed BAM file (`.bai` or `.csi` beside it).
    pub alignment: PathBuf,
    /// Indexed FASTA reference (`.fai`, plus `.gzi` if BGZF-compressed).
    pub reference: PathBuf,
    /// Output path for the 13-column post-reconciliation BED.
    pub output: PathBuf,
    /// Output path for the 10-column pre-reconciliation BED.
    pub output_all: PathBuf,
    /// Optional BGZF-compressed truth VCF with sibling `.tbi` or `.csi` index.
    pub truth_vcf: Option<PathBuf>,
    /// Sample/cell prefix prepended to each cell barcode in column 10.
    pub cell_prefix: String,
    /// Number of worker threads in the dedicated rayon pool.
    pub cpu: usize,
    /// Number of bases trimmed from 5' forward / 3' reverse mate ends.
    pub trimming_tn5: u64,
    /// Strict minimum MAPQ threshold (`mapq > map_quality_filter`).
    pub map_quality_filter: u8,
    /// Minimum Phred base quality required for a usable observation.
    pub min_base_qual: u8,
    /// Retain fragments with zero CT and GA conversions (`Y`/`N`).
    pub retain_unconverted: YesNo,
    /// Drop chimeric fragments whose CT and GA conversion spans do not overlap (`Y`/`N`).
    pub remove_chimera: YesNo,
    /// Genomic chunk width in base pairs.
    pub chunk_size: u64,
}

/// Execute the full `fdi methyl-extract` pipeline and stream globally sorted BED outputs.
///
/// # Errors
///
/// Returns an error if configuration parameters are invalid, if any required BAM/FASTA/VCF
/// file or index is missing or corrupt, if a non-empty truth VCF shares zero contigs with
/// the BAM header, if duplicate primary records collide on the same reciprocal pair key,
/// if required pair metadata (`_CB:Z:`, `XG`, `XR`, or `cD`) is malformed, or if writing
/// either output BED fails.
pub fn run(config: &MethylExtractConfig) -> Result<ExtractReport> {
    validate_config(config)?;

    let bam_reader = IndexedBamReader::open(&config.alignment).with_context(|| {
        format!(
            "failed to open indexed BAM alignment {}",
            config.alignment.display()
        )
    })?;
    let mut fasta_reader = IndexedFastaReader::open(&config.reference).with_context(|| {
        format!(
            "failed to open indexed FASTA reference {}",
            config.reference.display()
        )
    })?;

    let truth: Option<Arc<TruthIndex>> = if let Some(vcf_path) = config.truth_vcf.as_deref() {
        let index = TruthIndex::load(vcf_path, bam_reader.header(), &mut fasta_reader)?;
        Some(Arc::new(index))
    } else {
        log::warn!(
            "no --truth-vcf given: mutation calls are unfiltered; finalize via a separate \
             pileup-based approach downstream"
        );
        None
    };

    let chunks = build_chunk_schedule(&bam_reader, config.chunk_size);
    let mut out_pairs = create_buffered_writer(&config.output, "output")?;
    let mut out_all = create_buffered_writer(&config.output_all, "output-all")?;

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(config.cpu)
        .build()
        .context("failed to build methyl-extract rayon thread pool")?;

    let chunk_params = ChunkParams {
        overlap: OverlapParams {
            trim: config.trimming_tn5,
            min_base_qual: config.min_base_qual,
            retain_unconverted: config.retain_unconverted,
            remove_chimera: config.remove_chimera,
        },
        map_quality_filter: config.map_quality_filter,
        cell_prefix: config.cell_prefix.clone(),
    };

    let batch_size = config.cpu.saturating_mul(2).max(4);
    let mut report = ExtractReport::default();

    for batch in chunks.chunks(batch_size) {
        let mut prepared = Vec::with_capacity(batch.len());
        for chunk in batch {
            let forked_bam = bam_reader.fork().context("failed to fork BAM reader")?;
            let forked_fasta = fasta_reader.fork().context("failed to fork FASTA reader")?;
            prepared.push((chunk, forked_bam, forked_fasta));
        }

        let truth_ref = truth.as_deref();
        let results: Vec<Result<ChunkOutput>> = pool.install(|| {
            prepared
                .into_par_iter()
                .map(|(chunk, mut bam, fasta)| {
                    process_chunk(chunk, &mut bam, fasta, truth_ref, &chunk_params)
                })
                .collect()
        });

        for result in results {
            write_chunk_output(&result?, &mut out_all, &mut out_pairs, config, &mut report)?;
        }
    }

    out_all.flush().with_context(|| {
        format!(
            "failed flushing output-all file {}",
            config.output_all.display()
        )
    })?;
    out_pairs
        .flush()
        .with_context(|| format!("failed flushing output file {}", config.output.display()))?;

    Ok(report)
}

fn validate_config(config: &MethylExtractConfig) -> Result<()> {
    if config.cpu == 0 {
        bail!("--cpu must be at least 1");
    }
    if config.chunk_size == 0 {
        bail!("--chunk-size must be at least 1");
    }
    if config.cell_prefix.is_empty() {
        bail!("--cell-prefix must not be empty");
    }
    if config.output == config.output_all {
        bail!(
            "--output and --output-all must be distinct paths (both are {})",
            config.output.display()
        );
    }
    Ok(())
}

fn create_buffered_writer(path: &std::path::Path, label: &str) -> Result<BufWriter<File>> {
    let file = File::create(path)
        .with_context(|| format!("failed to create {label} file {}", path.display()))?;
    Ok(BufWriter::with_capacity(OUTPUT_BUFFER_BYTES, file))
}

fn write_chunk_output(
    chunk_out: &ChunkOutput,
    out_all: &mut BufWriter<File>,
    out_pairs: &mut BufWriter<File>,
    config: &MethylExtractConfig,
    report: &mut ExtractReport,
) -> Result<()> {
    report.counts.merge(&chunk_out.counts);
    report.missing_mates = report.missing_mates.saturating_add(chunk_out.missing_mates);

    for row in &chunk_out.pre_rows {
        write_pre_row(out_all, row).with_context(|| {
            format!(
                "failed writing pre-reconciliation row to {}",
                config.output_all.display()
            )
        })?;
        report.pre_rows_written = report.pre_rows_written.saturating_add(1);
    }

    for row in &chunk_out.post_rows {
        write_post_row(out_pairs, row).with_context(|| {
            format!(
                "failed writing post-reconciliation row to {}",
                config.output.display()
            )
        })?;
        report.post_rows_written = report.post_rows_written.saturating_add(1);
    }
    Ok(())
}

fn build_chunk_schedule(bam_reader: &IndexedBamReader, chunk_size: u64) -> Vec<ChunkSpec> {
    let mut chunks = Vec::new();
    for target in bam_reader.header().targets() {
        if target.length == 0 {
            continue;
        }
        let mut cs: u64 = 0;
        while cs < target.length {
            let ce = cs.saturating_add(chunk_size).min(target.length);
            chunks.push(ChunkSpec {
                tid: target.tid,
                tid_u32: target.tid.as_u32(),
                contig: target.name.to_string(),
                cs,
                ce,
            });
            cs = ce;
        }
    }
    chunks
}
