//! Integration and legacy-oracle parity tests for `fdi methyl-extract`.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::Write as _;
use std::num::NonZeroI32;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use fditools_lib::methyl_extract::{self, MethylExtractConfig, YesNo};
use seqair::bam::cigar::{CigarOp, CigarOpType};
use seqair::bam::{AuxData, BamHeader, BamWriterBuilder, MateFields, OwnedBamRecord};
use seqair::reader::Tid;
use seqair::vcf::{Alleles, ContigDef, FilterFieldDef, FilterId, OutputFormat, VcfHeader, Writer};
use seqair_types::{
    BamFlags, BaseQuality, IupacBase, MappingQuality, Pos0, Pos1, SmallVec, SmolStr,
};
use tempfile::TempDir;

const FLAG_R1_FWD_R2_REV: u16 = 0x001 | 0x002 | 0x020 | 0x040;
const FLAG_R2_REV_R1_FWD: u16 = 0x001 | 0x002 | 0x010 | 0x080;
const FLAG_R1_REV_R2_FWD: u16 = 0x001 | 0x002 | 0x010 | 0x040;
const FLAG_R2_FWD_R1_REV: u16 = 0x001 | 0x002 | 0x020 | 0x080;

fn pos0(p: u64) -> Pos0 {
    Pos0::try_from(p).expect("test position fits Pos0")
}

fn pos1(p: u64) -> Pos1 {
    Pos1::new(u32::try_from(p).expect("test 1-based pos fits u32")).expect("pos1 >= 1")
}

fn iupac_seq(s: &str) -> Vec<IupacBase> {
    s.bytes().map(IupacBase::from_ascii).collect()
}

fn uniform_qual(len: usize, q: u8) -> Vec<BaseQuality> {
    vec![BaseQuality::from_byte(q); len]
}

fn write_indexed_fasta(dir: &Path, stem: &str, contigs: &[(&str, &str)]) -> PathBuf {
    let fa_path = dir.join(format!("{stem}.fa"));
    let fai_path = dir.join(format!("{stem}.fa.fai"));
    let mut fa = File::create(&fa_path).expect("create fasta");
    let mut fai = File::create(&fai_path).expect("create fai");
    let mut offset: u64 = 0;

    for &(name, seq) in contigs {
        let header = format!(">{name}\n");
        fa.write_all(header.as_bytes()).expect("write fasta header");
        offset += u64::try_from(header.len()).expect("header len fits u64");

        fa.write_all(seq.as_bytes()).expect("write fasta seq");
        fa.write_all(b"\n").expect("write fasta newline");

        let seq_len = u64::try_from(seq.len()).expect("seq len fits u64");
        writeln!(
            fai,
            "{name}\t{seq_len}\t{offset}\t{seq_len}\t{}",
            seq_len + 1
        )
        .expect("write fai entry");
        offset += seq_len + 1;
    }

    fa_path
}

fn compute_md_tag(ref_seq: &[u8], raw_start: u64, cigar: &[CigarOp], query_seq: &[u8]) -> String {
    use std::fmt::Write as _;

    let mut md = String::new();
    let mut match_run: usize = 0;
    let mut rp = usize::try_from(raw_start).expect("start fits usize");
    let mut qp: usize = 0;

    for &op in cigar {
        let len = usize::try_from(op.len()).expect("cigar len fits usize");
        match op.op_type() {
            CigarOpType::Match | CigarOpType::SeqMatch | CigarOpType::SeqMismatch => {
                for _ in 0..len {
                    let rb = ref_seq[rp].to_ascii_uppercase();
                    let qb = query_seq[qp].to_ascii_uppercase();
                    if qb == rb || qb == b'=' {
                        match_run += 1;
                    } else {
                        let _ = write!(md, "{match_run}{}", char::from(rb));
                        match_run = 0;
                    }
                    rp += 1;
                    qp += 1;
                }
            }
            CigarOpType::Insertion | CigarOpType::SoftClip => {
                qp += len;
            }
            CigarOpType::Deletion => {
                let _ = write!(md, "{match_run}^");
                match_run = 0;
                for _ in 0..len {
                    md.push(char::from(ref_seq[rp].to_ascii_uppercase()));
                    rp += 1;
                }
            }
            CigarOpType::RefSkip => {
                rp += len;
            }
            CigarOpType::HardClip | CigarOpType::Padding | CigarOpType::Unknown(_) => {}
        }
    }
    let _ = write!(md, "{match_run}");
    md
}

struct MateSpec<'a> {
    pos: u64,
    cigar: Vec<CigarOp>,
    seq: &'a str,
    qual: Option<Vec<u8>>,
    mapq: u8,
    cd: Option<i64>,
}

impl<'a> MateSpec<'a> {
    fn simple(pos: u64, seq: &'a str) -> Self {
        let len = u32::try_from(seq.len()).expect("seq len fits u32");
        Self {
            pos,
            cigar: vec![CigarOp::new(CigarOpType::Match, len)],
            seq,
            qual: None,
            mapq: 40,
            cd: Some(2),
        }
    }
}

struct RecordSpec<'a> {
    contig: &'a str,
    qname: &'a str,
    flags: u16,
    mate: &'a MateSpec<'a>,
    mate_pos: u64,
    tlen: Option<NonZeroI32>,
    xg: Option<&'a str>,
    xr: Option<&'a str>,
}

struct PairSpec<'a> {
    contig: &'a str,
    qname: &'a str,
    xg: &'a str,
    r1_is_reverse: bool,
    r1: MateSpec<'a>,
    r2: MateSpec<'a>,
}

struct BamFixtureBuilder {
    contigs: Vec<(String, String)>,
    header: BamHeader,
    records: Vec<OwnedBamRecord>,
}

impl BamFixtureBuilder {
    fn new(contigs: &[(&str, &str)]) -> Self {
        use std::fmt::Write as _;

        let mut sam_text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
        for &(name, seq) in contigs {
            let _ = writeln!(sam_text, "@SQ\tSN:{name}\tLN:{}", seq.len());
        }
        let header = BamHeader::from_sam_text(&sam_text).expect("valid BAM header");
        Self {
            contigs: contigs
                .iter()
                .map(|&(n, s)| (n.to_owned(), s.to_owned()))
                .collect(),
            header,
            records: Vec::new(),
        }
    }

    fn tid(&self, contig: &str) -> Tid {
        self.header.tid(contig).expect("contig exists in header")
    }

    fn contig_seq(&self, contig: &str) -> &[u8] {
        self.contigs
            .iter()
            .find(|(n, _)| n == contig)
            .expect("contig exists")
            .1
            .as_bytes()
    }

    fn build_mate_record(&self, spec: &RecordSpec<'_>) -> OwnedBamRecord {
        let tid = self.tid(spec.contig);
        let ref_seq = self.contig_seq(spec.contig);
        let md = compute_md_tag(
            ref_seq,
            spec.mate.pos,
            &spec.mate.cigar,
            spec.mate.seq.as_bytes(),
        );
        let mut aux = AuxData::new();
        if let Some(xg_val) = spec.xg {
            aux.set_string(*b"XG", xg_val.as_bytes()).expect("set XG");
        }
        if let Some(xr_val) = spec.xr {
            aux.set_string(*b"XR", xr_val.as_bytes()).expect("set XR");
        }
        if let Some(cd_val) = spec.mate.cd {
            aux.set_int(*b"cD", cd_val).expect("set cD");
        }
        aux.set_string(*b"MD", md.as_bytes()).expect("set MD");

        let qual = match &spec.mate.qual {
            Some(qs) => qs.iter().copied().map(BaseQuality::from_byte).collect(),
            None => uniform_qual(spec.mate.seq.len(), 35),
        };

        OwnedBamRecord::builder(
            Some(tid),
            Some(pos0(spec.mate.pos)),
            spec.qname.as_bytes().to_vec(),
        )
        .flags(BamFlags::from(spec.flags))
        .mapq(MappingQuality::from_byte(spec.mate.mapq))
        .cigar(spec.mate.cigar.clone())
        .seq(iupac_seq(spec.mate.seq))
        .qual(qual)
        .mate_fields(MateFields {
            tid: Some(tid),
            pos: Some(pos0(spec.mate_pos)),
            template_len: spec.tlen,
        })
        .aux(aux)
        .build()
        .expect("valid BAM record")
    }

    fn add_pair(&mut self, spec: &PairSpec<'_>) {
        let (f1, f2, xr1, xr2) = if spec.r1_is_reverse {
            (FLAG_R1_REV_R2_FWD, FLAG_R2_FWD_R1_REV, "GA", "CT")
        } else {
            (FLAG_R1_FWD_R2_REV, FLAG_R2_REV_R1_FWD, "CT", "GA")
        };
        let tlen_mag = i32::try_from(
            spec.r1
                .pos
                .abs_diff(spec.r2.pos)
                .saturating_add(u64::try_from(spec.r2.seq.len()).expect("len fits u64"))
                .max(1),
        )
        .expect("tlen fits i32");
        let tlen1 = NonZeroI32::new(if spec.r1_is_reverse {
            -tlen_mag
        } else {
            tlen_mag
        });
        let tlen2 = NonZeroI32::new(if spec.r1_is_reverse {
            tlen_mag
        } else {
            -tlen_mag
        });

        let rec1 = self.build_mate_record(&RecordSpec {
            contig: spec.contig,
            qname: spec.qname,
            flags: f1,
            mate: &spec.r1,
            mate_pos: spec.r2.pos,
            tlen: tlen1,
            xg: Some(spec.xg),
            xr: Some(xr1),
        });
        let rec2 = self.build_mate_record(&RecordSpec {
            contig: spec.contig,
            qname: spec.qname,
            flags: f2,
            mate: &spec.r2,
            mate_pos: spec.r1.pos,
            tlen: tlen2,
            xg: Some(spec.xg),
            xr: Some(xr2),
        });
        self.records.push(rec1);
        self.records.push(rec2);
    }

    fn add_record(&mut self, rec: OwnedBamRecord) {
        self.records.push(rec);
    }

    fn write(mut self, dir: &Path, stem: &str) -> PathBuf {
        self.records.sort_by_key(|r| {
            (
                r.tid.map_or(u32::MAX, Tid::as_u32),
                r.pos.map_or(u64::MAX, Pos0::as_u64),
            )
        });

        let bam_path = dir.join(format!("{stem}.bam"));
        let bai_path = dir.join(format!("{stem}.bam.bai"));
        let mut writer = BamWriterBuilder::to_path(&bam_path, &self.header)
            .write_index(true)
            .build()
            .expect("create BAM writer");
        for rec in &self.records {
            writer.write(rec).expect("write BAM record");
        }
        let (_, idx_opt) = writer.finish().expect("finish BAM writer");
        let idx = idx_opt.expect("BAI index builder present");
        let bai_file = File::create(&bai_path).expect("create BAI file");
        idx.write_bai(bai_file, self.header.target_count())
            .expect("write BAI index");
        bam_path
    }
}

#[derive(Clone, Copy)]
enum VcfFilter {
    Pass,
    Dot,
    LowQual,
    PassAndLowQual,
}

#[derive(Clone, Copy)]
enum VcfIndexKind {
    Tbi,
    Csi,
    None,
}

struct VcfRecordSpec<'a> {
    contig: &'a str,
    pos1: u64,
    ref_allele: &'a str,
    alt_alleles: &'a [&'a str],
    filter: VcfFilter,
}

fn write_vcf(
    dir: &Path,
    stem: &str,
    contigs: &[(&str, u64)],
    records: &[VcfRecordSpec<'_>],
    index_kind: VcfIndexKind,
) -> PathBuf {
    let vcf_path = dir.join(format!("{stem}.vcf.gz"));

    let mut hdr_builder = VcfHeader::builder();
    let mut contig_ids = HashMap::new();
    let mut contig_names = Vec::new();
    for &(name, len) in contigs {
        let cid = hdr_builder
            .register_contig(name, ContigDef { length: Some(len) })
            .expect("register VCF contig");
        contig_ids.insert(name.to_owned(), cid);
        contig_names.push(SmolStr::from(name));
    }
    let mut filter_builder = hdr_builder.filters();
    let low_qual_def = FilterFieldDef::new("LowQual", "Low quality variant");
    let low_qual_id = filter_builder
        .register_filter(&low_qual_def)
        .expect("register LowQual filter");
    let header = filter_builder.build().expect("build VCF header");

    let file = File::create(&vcf_path).expect("create vcf.gz");
    let mut writer = Writer::new(file, OutputFormat::VcfGz)
        .write_header(&header)
        .expect("write VCF header");

    for rec in records {
        let cid = contig_ids
            .get(rec.contig)
            .expect("VCF record contig registered");
        let alts: SmallVec<SmolStr, 2> =
            rec.alt_alleles.iter().map(|&a| SmolStr::from(a)).collect();
        let alleles = Alleles::complex(SmolStr::from(rec.ref_allele), alts);
        let enc = writer
            .begin_record(cid, pos1(rec.pos1), &alleles, Some(50.0))
            .expect("begin VCF record");
        let filtered = match rec.filter {
            VcfFilter::Pass => enc.filter_pass(),
            VcfFilter::Dot => enc.no_filter(),
            VcfFilter::LowQual => enc.filter_fail([&low_qual_id]),
            VcfFilter::PassAndLowQual => enc.filter_fail([&FilterId::PASS, &low_qual_id]),
        };
        filtered.emit().expect("emit VCF record");
    }

    let (_, coord_idx_opt) = writer.finish().expect("finish VCF writer");
    let coord_idx = coord_idx_opt.expect("VcfGz produces coordinate index");

    match index_kind {
        VcfIndexKind::Tbi => {
            let tbi_path = dir.join(format!("{stem}.vcf.gz.tbi"));
            let tbi_file = File::create(&tbi_path).expect("create .tbi");
            coord_idx
                .builder()
                .write_tbi(tbi_file, &contig_names)
                .expect("write .tbi");
        }
        VcfIndexKind::Csi => {
            let csi_path = dir.join(format!("{stem}.vcf.gz.csi"));
            coord_idx.write_to_path(&csi_path).expect("write .csi");
        }
        VcfIndexKind::None => {}
    }

    vcf_path
}

fn default_config(bam: PathBuf, fasta: PathBuf, dir: &Path, tag: &str) -> MethylExtractConfig {
    MethylExtractConfig {
        alignment: bam,
        reference: fasta,
        output: dir.join(format!("{tag}.pairs.bed")),
        output_all: dir.join(format!("{tag}.all.bed")),
        truth_vcf: None,
        cell_prefix: "SAMPLE".to_owned(),
        cpu: 1,
        trimming_tn5: 0,
        map_quality_filter: 5,
        min_base_qual: 20,
        retain_unconverted: YesNo::Yes,
        remove_chimera: YesNo::Yes,
        chunk_size: 10_000,
    }
}

fn mutate_slice(reference: &str, start: u64, end: u64, edits: &[(u64, char)]) -> String {
    let s = usize::try_from(start).expect("start fits usize");
    let e = usize::try_from(end).expect("end fits usize");
    let mut bytes = reference.as_bytes()[s..e].to_vec();
    for &(pos, ch) in edits {
        let idx = usize::try_from(pos - start).expect("edit offset fits usize");
        bytes[idx] = u8::try_from(ch).expect("ASCII base");
    }
    String::from_utf8(bytes).expect("valid ASCII")
}

fn assert_ref_base(reference: &str, pos: usize, expected: &str) {
    assert_eq!(
        &reference[pos..=pos],
        expected,
        "fixture reference base mismatch at position {pos}"
    );
}

fn parse_bed_rows(path: &Path) -> Vec<Vec<String>> {
    let text = fs::read_to_string(path).expect("read BED file");
    text.lines()
        .filter(|l| !l.is_empty())
        .map(|line| line.split('\t').map(ToOwned::to_owned).collect())
        .collect()
}

fn sort_bed_rows(rows: &mut [Vec<String>]) {
    rows.sort_by(|a, b| {
        let key = |r: &Vec<String>| {
            (
                r[0].clone(),
                r[1].parse::<u64>().expect("start u64"),
                r[2].parse::<u64>().expect("end u64"),
                r[9].clone(),
                r[6].clone(),
                r[3].clone(),
                r[8].clone(),
            )
        };
        key(a).cmp(&key(b))
    });
}

fn parse_stdout_counts(stdout: &[u8]) -> [u64; 32] {
    let s = std::str::from_utf8(stdout).expect("UTF-8 stdout").trim();
    let parts: Vec<u64> = s
        .split('\t')
        .map(|tok| tok.parse::<u64>().expect("u64 count"))
        .collect();
    assert_eq!(
        parts.len(),
        32,
        "expected 32 context count columns, got {s:?}"
    );
    let mut out = [0u64; 32];
    out.copy_from_slice(&parts);
    out
}

fn run_fdi(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fdi"))
        .args(args)
        .output()
        .expect("execute fdi binary")
}

fn run_legacy_python(args: &[&str]) -> Output {
    let script = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("legacy/tools/methyl_extract_XCX-test.new.with-muts.py");
    Command::new("uv")
        .args([
            "run",
            "--offline",
            "--with",
            "pysam",
            "--with",
            "numpy",
            "python3",
        ])
        .arg(&script)
        .args(args)
        .output()
        .expect("execute legacy python oracle via uv")
}

fn build_chunk_boundary_fixture(dir: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let mut ref_bytes = b"ACGTACGTACGTACGTACGTACGTACGTACGTACG".to_vec();
    ref_bytes.extend_from_slice(b"GAAAAAAAAT");
    while ref_bytes.len() < 200 {
        ref_bytes.extend_from_slice(b"ACGTACCGTCGA");
    }
    ref_bytes.truncate(200);
    let ref_str = String::from_utf8(ref_bytes).expect("ASCII reference");
    assert_ref_base(&ref_str, 53, "T");

    let fa = write_indexed_fasta(dir, "ref", &[("chr1", &ref_str)]);
    let mut bam_b = BamFixtureBuilder::new(&[("chr1", &ref_str)]);

    let s1_r1 = mutate_slice(&ref_str, 10, 30, &[(13, 'T')]);
    let s1_r2 = mutate_slice(&ref_str, 46, 66, &[(50, 'T')]);
    bam_b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "cross_chunk_CB:Z:BC01",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(10, &s1_r1),
        r2: MateSpec::simple(46, &s1_r2),
    });

    let dovetail_r1 = mutate_slice(&ref_str, 36, 66, &[(46, 'T'), (51, 'C')]);
    let dovetail_r2 = mutate_slice(&ref_str, 42, 72, &[(46, 'T'), (51, 'C')]);
    bam_b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "rev_before_cs_CB:Z:BC02",
        xg: "CT",
        r1_is_reverse: true,
        r1: MateSpec::simple(36, &dovetail_r1),
        r2: MateSpec::simple(42, &dovetail_r2),
    });

    let dup_ct_r1 = mutate_slice(&ref_str, 28, 56, &[(29, 'T'), (53, 'G')]);
    let dup_ct_r2 = mutate_slice(&ref_str, 48, 76, &[(53, 'G')]);
    bam_b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "straddle_ct_CB:Z:BC03",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(28, &dup_ct_r1),
        r2: MateSpec::simple(48, &dup_ct_r2),
    });
    let dup_ga_r1 = mutate_slice(&ref_str, 28, 56, &[(30, 'A'), (53, 'G')]);
    let dup_ga_r2 = mutate_slice(&ref_str, 48, 76, &[(53, 'G')]);
    bam_b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "straddle_ga_CB:Z:BC03",
        xg: "GA",
        r1_is_reverse: false,
        r1: MateSpec::simple(28, &dup_ga_r1),
        r2: MateSpec::simple(48, &dup_ga_r2),
    });

    let mut del_seq = String::new();
    del_seq.push_str(&ref_str[40..42]);
    del_seq.push_str(&ref_str[43..62]);
    let del_r2_seq = mutate_slice(&ref_str, 45, 65, &[(50, 'T')]);
    bam_b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "homopoly_del_CB:Z:BC04",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec {
            pos: 40,
            cigar: vec![
                CigarOp::new(CigarOpType::Match, 2),
                CigarOp::new(CigarOpType::Deletion, 1),
                CigarOp::new(CigarOpType::Match, 19),
            ],
            seq: &del_seq,
            qual: None,
            mapq: 40,
            cd: Some(3),
        },
        r2: MateSpec::simple(45, &del_r2_seq),
    });

    let bam = bam_b.write(dir, "boundary");
    let vcf = write_vcf(
        dir,
        "truth",
        &[("chr1", 200)],
        &[
            VcfRecordSpec {
                contig: "chr1",
                pos1: 36,
                ref_allele: "GA",
                alt_alleles: &["G"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 54,
                ref_allele: "T",
                alt_alleles: &["G"],
                filter: VcfFilter::Pass,
            },
        ],
        VcfIndexKind::Tbi,
    );

    (bam, fa, vcf)
}

#[test]
fn chunk_boundary_invariance_and_out_of_chunk_mate_resolution() {
    let dir = TempDir::new().expect("tempdir");
    let (bam, fa, vcf) = build_chunk_boundary_fixture(dir.path());

    let mut baseline_all: Option<Vec<u8>> = None;
    let mut baseline_pairs: Option<Vec<u8>> = None;
    let mut baseline_counts = None;

    for (chunk_size, cpu) in [
        (40u64, 1usize),
        (40, 4),
        (80, 1),
        (80, 4),
        (10_000, 1),
        (10_000, 4),
    ] {
        let mut cfg = default_config(
            bam.clone(),
            fa.clone(),
            dir.path(),
            &format!("c{chunk_size}_p{cpu}"),
        );
        cfg.chunk_size = chunk_size;
        cfg.cpu = cpu;
        cfg.truth_vcf = Some(vcf.clone());
        let report = methyl_extract::run(&cfg).expect("methyl_extract run succeeded");
        assert_eq!(report.missing_mates, 0);

        let all_bytes = fs::read(&cfg.output_all).expect("read output-all");
        let pairs_bytes = fs::read(&cfg.output).expect("read output");
        if let (Some(b_all), Some(b_pairs), Some(b_cnt)) =
            (&baseline_all, &baseline_pairs, baseline_counts)
        {
            assert_eq!(
                &all_bytes, b_all,
                "output-all diverged for chunk_size={chunk_size}, cpu={cpu}"
            );
            assert_eq!(
                &pairs_bytes, b_pairs,
                "output diverged for chunk_size={chunk_size}, cpu={cpu}"
            );
            assert_eq!(
                report.counts, b_cnt,
                "counts diverged for chunk_size={chunk_size}, cpu={cpu}"
            );
        } else {
            baseline_all = Some(all_bytes);
            baseline_pairs = Some(pairs_bytes);
            baseline_counts = Some(report.counts);
        }
    }

    let pairs_text = String::from_utf8(baseline_pairs.expect("baseline pairs")).expect("UTF-8");
    assert!(
        pairs_text.contains("cross_chunk_CB:Z:BC01"),
        "out-of-chunk reverse mate pair must be emitted"
    );
    assert!(
        pairs_text.contains("rev_before_cs_CB:Z:BC02"),
        "reverse-before-cs pair must be emitted"
    );
    assert!(
        pairs_text.contains("53:T>G/duplex"),
        "chunk-straddling duplex pair must reconcile as duplex: {pairs_text}"
    );
    assert!(
        pairs_text.contains("41:AA>A/simplex"),
        "homopolymer indel anchored in chunk 1 must match chunk 0 truth VCF while preserving BAM anchor 41: {pairs_text}"
    );
}

#[test]
fn missing_mates_increment_counter_and_skip_without_error() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "ACGTACGTACGTACGT".repeat(10);
    let fa = write_indexed_fasta(dir.path(), "ref", &[("chr1", &ref_str)]);
    let mut bam_b = BamFixtureBuilder::new(&[("chr1", &ref_str)]);

    let valid_s = mutate_slice(&ref_str, 4, 20, &[(5, 'T')]);
    bam_b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "valid_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(4, &valid_s),
        r2: MateSpec::simple(4, &valid_s),
    });

    let orphan_in_chunk = bam_b.build_mate_record(&RecordSpec {
        contig: "chr1",
        qname: "orphan_in_chunk_CB:Z:BC2",
        flags: FLAG_R1_FWD_R2_REV,
        mate: &MateSpec::simple(8, &ref_str[8..24]),
        mate_pos: 25,
        tlen: NonZeroI32::new(33),
        xg: Some("CT"),
        xr: Some("CT"),
    });
    bam_b.add_record(orphan_in_chunk);

    let orphan_out_chunk = bam_b.build_mate_record(&RecordSpec {
        contig: "chr1",
        qname: "orphan_out_chunk_CB:Z:BC3",
        flags: FLAG_R1_FWD_R2_REV,
        mate: &MateSpec::simple(12, &ref_str[12..28]),
        mate_pos: 80,
        tlen: NonZeroI32::new(84),
        xg: Some("CT"),
        xr: Some("CT"),
    });
    bam_b.add_record(orphan_out_chunk);

    let orphan_waiting_fwd = bam_b.build_mate_record(&RecordSpec {
        contig: "chr1",
        qname: "orphan_waiting_fwd_CB:Z:BC4",
        flags: FLAG_R2_REV_R1_FWD,
        mate: &MateSpec::simple(30, &ref_str[30..46]),
        mate_pos: 15,
        tlen: NonZeroI32::new(-31),
        xg: Some("CT"),
        xr: Some("GA"),
    });
    bam_b.add_record(orphan_waiting_fwd);

    let bam = bam_b.write(dir.path(), "missing");
    let mut cfg = default_config(bam, fa, dir.path(), "missing");
    cfg.chunk_size = 50;

    let report = methyl_extract::run(&cfg).expect("missing mates must not fail");
    assert_eq!(report.missing_mates, 3);
    assert_eq!(report.pre_rows_written, 1);
    assert_eq!(report.post_rows_written, 1);
}

#[test]
fn duplicate_primary_records_hard_fail() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "ACGTACGTACGTACGT".repeat(10);
    let fa = write_indexed_fasta(dir.path(), "ref", &[("chr1", &ref_str)]);

    {
        let mut b = BamFixtureBuilder::new(&[("chr1", &ref_str)]);
        let fwd = b.build_mate_record(&RecordSpec {
            contig: "chr1",
            qname: "dup_fwd_CB:Z:BC1",
            flags: FLAG_R1_FWD_R2_REV,
            mate: &MateSpec::simple(10, &ref_str[10..26]),
            mate_pos: 20,
            tlen: NonZeroI32::new(26),
            xg: Some("CT"),
            xr: Some("CT"),
        });
        b.add_record(fwd.clone());
        b.add_record(fwd);
        let bam = b.write(dir.path(), "dup_fwd");
        let cfg = default_config(bam, fa.clone(), dir.path(), "dup_fwd");
        let err = methyl_extract::run(&cfg).expect_err("duplicate primary forward must fail");
        assert!(
            err.to_string().contains("duplicate primary forward"),
            "unexpected error: {err:#}"
        );
    }

    {
        let mut b = BamFixtureBuilder::new(&[("chr1", &ref_str)]);
        let rev = b.build_mate_record(&RecordSpec {
            contig: "chr1",
            qname: "dup_rev_in_CB:Z:BC1",
            flags: FLAG_R2_REV_R1_FWD,
            mate: &MateSpec::simple(20, &ref_str[20..36]),
            mate_pos: 10,
            tlen: NonZeroI32::new(-26),
            xg: Some("CT"),
            xr: Some("GA"),
        });
        b.add_record(rev.clone());
        b.add_record(rev);
        let bam = b.write(dir.path(), "dup_rev_in");
        let cfg = default_config(bam, fa.clone(), dir.path(), "dup_rev_in");
        let err =
            methyl_extract::run(&cfg).expect_err("duplicate primary reverse in-chunk must fail");
        assert!(
            err.to_string().contains("duplicate primary reverse"),
            "unexpected error: {err:#}"
        );
    }

    {
        let mut b = BamFixtureBuilder::new(&[("chr1", &ref_str)]);
        let fwd = b.build_mate_record(&RecordSpec {
            contig: "chr1",
            qname: "dup_rev_out_CB:Z:BC1",
            flags: FLAG_R1_FWD_R2_REV,
            mate: &MateSpec::simple(5, &ref_str[5..21]),
            mate_pos: 55,
            tlen: NonZeroI32::new(66),
            xg: Some("CT"),
            xr: Some("CT"),
        });
        let rev = b.build_mate_record(&RecordSpec {
            contig: "chr1",
            qname: "dup_rev_out_CB:Z:BC1",
            flags: FLAG_R2_REV_R1_FWD,
            mate: &MateSpec::simple(55, &ref_str[55..71]),
            mate_pos: 5,
            tlen: NonZeroI32::new(-66),
            xg: Some("CT"),
            xr: Some("GA"),
        });
        b.add_record(fwd);
        b.add_record(rev.clone());
        b.add_record(rev);
        let bam = b.write(dir.path(), "dup_rev_out");
        let mut cfg = default_config(bam, fa, dir.path(), "dup_rev_out");
        cfg.chunk_size = 40;
        let err = methyl_extract::run(&cfg)
            .expect_err("duplicate primary reverse out-of-chunk must fail");
        assert!(
            err.to_string().contains("duplicate primary reverse"),
            "unexpected error: {err:#}"
        );
    }
}

#[test]
fn secondary_supplementary_unmapped_improper_and_same_orientation_ignored() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "ACGTACGTACGTACGT".repeat(6);
    let fa = write_indexed_fasta(dir.path(), "ref", &[("chr1", &ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", &ref_str)]);

    let s = mutate_slice(&ref_str, 10, 26, &[(13, 'T')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "good_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(10, &s),
        r2: MateSpec::simple(10, &s),
    });

    let ignored_flags = [
        ("secondary_CB:Z:BC2", FLAG_R1_FWD_R2_REV | 0x100),
        ("supp_CB:Z:BC3", FLAG_R1_FWD_R2_REV | 0x800),
        ("unmapped_CB:Z:BC4", FLAG_R1_FWD_R2_REV | 0x004),
        ("mate_unmapped_CB:Z:BC5", FLAG_R1_FWD_R2_REV | 0x008),
        ("not_proper_CB:Z:BC6", 0x001 | 0x020 | 0x040),
        ("both_fwd_CB:Z:BC7", 0x001 | 0x002 | 0x040),
        ("both_rev_CB:Z:BC8", 0x001 | 0x002 | 0x010 | 0x020 | 0x040),
        ("neither_r1_r2_CB:Z:BC9", 0x001 | 0x002 | 0x020),
    ];
    for (qname, flag) in ignored_flags {
        let rec = b.build_mate_record(&RecordSpec {
            contig: "chr1",
            qname,
            flags: flag,
            mate: &MateSpec::simple(10, &s),
            mate_pos: 10,
            tlen: NonZeroI32::new(16),
            xg: None,
            xr: None,
        });
        b.add_record(rec);
    }

    let bam = b.write(dir.path(), "filtered");
    let cfg = default_config(bam, fa, dir.path(), "filtered");
    let report = methyl_extract::run(&cfg).expect("ignored flags must skip cleanly");
    assert_eq!(report.missing_mates, 0);
    assert_eq!(report.pre_rows_written, 1);
    assert_eq!(report.post_rows_written, 1);
}

struct MetadataErrorCase<'a> {
    label: &'a str,
    qname: &'a str,
    xg1: Option<&'a str>,
    xg2: Option<&'a str>,
    xr1: Option<&'a str>,
    xr2: Option<&'a str>,
}

#[test]
fn malformed_pair_metadata_hard_fails() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "ACGTACGTACGTACGT".repeat(4);
    let fa = write_indexed_fasta(dir.path(), "ref", &[("chr1", &ref_str)]);
    let seq = &ref_str[8..24];

    let cases = [
        MetadataErrorCase {
            label: "missing_cb",
            qname: "read_without_barcode",
            xg1: Some("CT"),
            xg2: Some("CT"),
            xr1: Some("CT"),
            xr2: Some("GA"),
        },
        MetadataErrorCase {
            label: "empty_cb",
            qname: "read_CB:Z:",
            xg1: Some("CT"),
            xg2: Some("CT"),
            xr1: Some("CT"),
            xr2: Some("GA"),
        },
        MetadataErrorCase {
            label: "missing_xg",
            qname: "read_CB:Z:BC1",
            xg1: None,
            xg2: Some("CT"),
            xr1: Some("CT"),
            xr2: Some("GA"),
        },
        MetadataErrorCase {
            label: "missing_xr",
            qname: "read_CB:Z:BC1",
            xg1: Some("CT"),
            xg2: Some("CT"),
            xr1: None,
            xr2: Some("GA"),
        },
        MetadataErrorCase {
            label: "mismatched_xg",
            qname: "read_CB:Z:BC1",
            xg1: Some("CT"),
            xg2: Some("GA"),
            xr1: Some("CT"),
            xr2: Some("GA"),
        },
        MetadataErrorCase {
            label: "identical_xr",
            qname: "read_CB:Z:BC1",
            xg1: Some("CT"),
            xg2: Some("CT"),
            xr1: Some("CT"),
            xr2: Some("CT"),
        },
    ];

    for case in cases {
        let mut b = BamFixtureBuilder::new(&[("chr1", &ref_str)]);
        let r1 = b.build_mate_record(&RecordSpec {
            contig: "chr1",
            qname: case.qname,
            flags: FLAG_R1_FWD_R2_REV,
            mate: &MateSpec::simple(8, seq),
            mate_pos: 8,
            tlen: NonZeroI32::new(16),
            xg: case.xg1,
            xr: case.xr1,
        });
        let r2 = b.build_mate_record(&RecordSpec {
            contig: "chr1",
            qname: case.qname,
            flags: FLAG_R2_REV_R1_FWD,
            mate: &MateSpec::simple(8, seq),
            mate_pos: 8,
            tlen: NonZeroI32::new(-16),
            xg: case.xg2,
            xr: case.xr2,
        });
        b.add_record(r1);
        b.add_record(r2);
        let bam = b.write(dir.path(), case.label);
        let cfg = default_config(bam, fa.clone(), dir.path(), case.label);
        assert!(
            methyl_extract::run(&cfg).is_err(),
            "metadata error case `{}` must hard fail",
            case.label
        );
    }
}

#[test]
fn two_ct_plus_one_ga_collision_emits_three_independent_simplex_rows() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "ACGTACGTACGTACGTACGTACGTACGTACGT";
    let fa = write_indexed_fasta(dir.path(), "ref", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);

    let ct1 = mutate_slice(ref_str, 4, 24, &[(5, 'T'), (8, 'G')]);
    let ga1 = mutate_slice(ref_str, 4, 24, &[(6, 'A'), (8, 'G')]);
    let ct2 = mutate_slice(ref_str, 4, 24, &[(9, 'T'), (8, 'G')]);

    for (qname, xg, seq) in [
        ("r1_ct_CB:Z:BC1", "CT", ct1),
        ("r2_ga_CB:Z:BC1", "GA", ga1),
        ("r3_ct_CB:Z:BC1", "CT", ct2),
    ] {
        b.add_pair(&PairSpec {
            contig: "chr1",
            qname,
            xg,
            r1_is_reverse: false,
            r1: MateSpec::simple(4, &seq),
            r2: MateSpec::simple(4, &seq),
        });
    }

    let bam = b.write(dir.path(), "collision");
    let cfg = default_config(bam, fa, dir.path(), "collision");
    let report = methyl_extract::run(&cfg).expect("collision run succeeds");
    assert_eq!(report.pre_rows_written, 3);
    assert_eq!(report.post_rows_written, 3);

    let post_rows = parse_bed_rows(&cfg.output);
    assert_eq!(post_rows.len(), 3);
    for row in &post_rows {
        assert_eq!(
            row[10], "8:A>G/simplex",
            "every row in 2 CT + 1 GA collision must be emitted as simplex: {row:?}"
        );
    }
}

#[test]
fn multi_contig_deterministic_ordering_follows_bam_header_order() {
    let dir = TempDir::new().expect("tempdir");
    let ref2 = "ACGTACGTACGTACGT".repeat(5);
    let ref1 = "TGCATGCATGCATGCA".repeat(5);
    let contigs = [("chr2", ref2.as_str()), ("chr1", ref1.as_str())];
    let fa = write_indexed_fasta(dir.path(), "ref", &contigs);
    let mut b = BamFixtureBuilder::new(&contigs);

    let s2a = mutate_slice(&ref2, 10, 26, &[(13, 'T')]);
    let s2b = mutate_slice(&ref2, 10, 26, &[(14, 'A')]);
    let s2c = mutate_slice(&ref2, 35, 51, &[(37, 'T')]);
    let s1a = mutate_slice(&ref1, 5, 21, &[(7, 'T')]);
    let s1b = mutate_slice(&ref1, 40, 56, &[(43, 'T')]);

    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "z_r1_CB:Z:BC2",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(40, &s1b),
        r2: MateSpec::simple(40, &s1b),
    });
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "a_r1_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(5, &s1a),
        r2: MateSpec::simple(5, &s1a),
    });
    b.add_pair(&PairSpec {
        contig: "chr2",
        qname: "r_ga_CB:Z:BC1",
        xg: "GA",
        r1_is_reverse: false,
        r1: MateSpec::simple(10, &s2b),
        r2: MateSpec::simple(10, &s2b),
    });
    b.add_pair(&PairSpec {
        contig: "chr2",
        qname: "r_ct_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(10, &s2a),
        r2: MateSpec::simple(10, &s2a),
    });
    b.add_pair(&PairSpec {
        contig: "chr2",
        qname: "r_late_CB:Z:BC0",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(35, &s2c),
        r2: MateSpec::simple(35, &s2c),
    });

    let bam = b.write(dir.path(), "multi");
    let mut cfg = default_config(bam, fa, dir.path(), "multi");
    cfg.chunk_size = 30;
    cfg.cpu = 4;

    methyl_extract::run(&cfg).expect("multi-contig run succeeds");

    for path in [&cfg.output_all, &cfg.output] {
        let rows = parse_bed_rows(path);
        let actual: Vec<(&str, u64, &str, &str)> = rows
            .iter()
            .map(|r| {
                (
                    r[0].as_str(),
                    r[1].parse::<u64>().expect("start"),
                    r[6].as_str(),
                    r[3].as_str(),
                )
            })
            .collect();
        assert_eq!(
            actual,
            vec![
                ("chr2", 10, "CT", "r_ct_CB:Z:BC1"),
                ("chr2", 10, "GA", "r_ga_CB:Z:BC1"),
                ("chr2", 35, "CT", "r_late_CB:Z:BC0"),
                ("chr1", 5, "CT", "a_r1_CB:Z:BC1"),
                ("chr1", 40, "CT", "z_r1_CB:Z:BC2"),
            ],
            "rows in {} must follow BAM header contig order then deterministic tie-breakers",
            path.display()
        );
    }
}

#[test]
fn truth_vcf_accepts_tbi_and_csi_and_rejects_missing_index() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "ACGTACGTACGTACGTACGTACGTACGTACGT";
    let fa = write_indexed_fasta(dir.path(), "ref", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);
    let s = mutate_slice(ref_str, 4, 24, &[(5, 'T'), (8, 'G')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "r1_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(4, &s),
        r2: MateSpec::simple(4, &s),
    });
    let bam = b.write(dir.path(), "reads");

    let recs = [VcfRecordSpec {
        contig: "chr1",
        pos1: 9,
        ref_allele: "A",
        alt_alleles: &["G"],
        filter: VcfFilter::Pass,
    }];
    let vcf_tbi = write_vcf(
        dir.path(),
        "with_tbi",
        &[("chr1", 32)],
        &recs,
        VcfIndexKind::Tbi,
    );
    let vcf_csi = write_vcf(
        dir.path(),
        "with_csi",
        &[("chr1", 32)],
        &recs,
        VcfIndexKind::Csi,
    );
    let vcf_none = write_vcf(
        dir.path(),
        "no_idx",
        &[("chr1", 32)],
        &recs,
        VcfIndexKind::None,
    );

    let mut cfg_tbi = default_config(bam.clone(), fa.clone(), dir.path(), "tbi");
    cfg_tbi.truth_vcf = Some(vcf_tbi);
    methyl_extract::run(&cfg_tbi).expect(".tbi truth VCF must succeed");

    let mut cfg_csi = default_config(bam.clone(), fa.clone(), dir.path(), "csi");
    cfg_csi.truth_vcf = Some(vcf_csi);
    methyl_extract::run(&cfg_csi).expect(".csi truth VCF must succeed");

    assert_eq!(
        fs::read(&cfg_tbi.output).expect("read tbi output"),
        fs::read(&cfg_csi.output).expect("read csi output"),
        ".tbi and .csi truth VCF runs must produce identical BED output"
    );
    let rows = parse_bed_rows(&cfg_tbi.output);
    assert_eq!(rows[0][10], "8:A>G/simplex");

    let mut cfg_none = default_config(bam, fa, dir.path(), "none");
    cfg_none.truth_vcf = Some(vcf_none);
    let err = methyl_extract::run(&cfg_none).expect_err("missing .tbi/.csi must hard fail");
    assert!(
        err.to_string().contains("requires a sibling .tbi or .csi"),
        "unexpected error: {err:#}"
    );
}

#[test]
fn truth_vcf_empty_zero_shared_contigs_and_partial_contigs() {
    let dir = TempDir::new().expect("tempdir");
    let ref1 = "ACGTACGTACGTACGTACGTACGTACGTACGT";
    let ref2 = "ACGTACGTACGTACGTACGTACGTACGTACGT";
    let contigs = [("chr1", ref1), ("chr2", ref2)];
    let fa = write_indexed_fasta(dir.path(), "ref", &contigs);
    let mut b = BamFixtureBuilder::new(&contigs);

    let s1 = mutate_slice(ref1, 4, 24, &[(5, 'T'), (8, 'G')]);
    let s2 = mutate_slice(ref2, 4, 24, &[(5, 'T'), (8, 'G')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "c1_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(4, &s1),
        r2: MateSpec::simple(4, &s1),
    });
    b.add_pair(&PairSpec {
        contig: "chr2",
        qname: "c2_CB:Z:BC2",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(4, &s2),
        r2: MateSpec::simple(4, &s2),
    });
    let bam = b.write(dir.path(), "reads");

    let vcf_empty = write_vcf(
        dir.path(),
        "empty",
        &[("chr1", 32), ("chr2", 32)],
        &[],
        VcfIndexKind::Tbi,
    );
    let mut cfg_empty = default_config(bam.clone(), fa.clone(), dir.path(), "empty");
    cfg_empty.truth_vcf = Some(vcf_empty);
    methyl_extract::run(&cfg_empty).expect("empty indexed VCF must succeed");
    let rows_empty = parse_bed_rows(&cfg_empty.output);
    assert_eq!(rows_empty.len(), 2);
    assert!(
        rows_empty.iter().all(|r| r[10].is_empty()),
        "empty truth VCF must filter out all mutations"
    );

    let vcf_disjoint = write_vcf(
        dir.path(),
        "disjoint",
        &[("chrUnrelated", 32)],
        &[VcfRecordSpec {
            contig: "chrUnrelated",
            pos1: 9,
            ref_allele: "A",
            alt_alleles: &["G"],
            filter: VcfFilter::Pass,
        }],
        VcfIndexKind::Tbi,
    );
    let mut cfg_disjoint = default_config(bam.clone(), fa.clone(), dir.path(), "disjoint");
    cfg_disjoint.truth_vcf = Some(vcf_disjoint);
    let err = methyl_extract::run(&cfg_disjoint)
        .expect_err("non-empty VCF with zero shared contigs must fail");
    assert!(
        err.to_string().contains("shares zero contig names"),
        "unexpected error: {err:#}"
    );

    let vcf_partial = write_vcf(
        dir.path(),
        "partial",
        &[("chr1", 32)],
        &[VcfRecordSpec {
            contig: "chr1",
            pos1: 9,
            ref_allele: "A",
            alt_alleles: &["G"],
            filter: VcfFilter::Pass,
        }],
        VcfIndexKind::Csi,
    );
    let mut cfg_partial = default_config(bam, fa, dir.path(), "partial");
    cfg_partial.truth_vcf = Some(vcf_partial);
    methyl_extract::run(&cfg_partial).expect("VCF missing one BAM contig must succeed");
    let rows_partial = parse_bed_rows(&cfg_partial.output);
    assert_eq!(rows_partial.len(), 2);
    assert_eq!(rows_partial[0][0], "chr1");
    assert_eq!(rows_partial[0][10], "8:A>G/simplex");
    assert_eq!(rows_partial[1][0], "chr2");
    assert_eq!(rows_partial[1][10], "");
}

#[test]
fn truth_vcf_filter_multiallelic_and_symbolic_allele_rules() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    let fa = write_indexed_fasta(dir.path(), "ref", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);

    let s1 = mutate_slice(
        ref_str,
        4,
        32,
        &[
            (5, 'T'),
            (8, 'G'),
            (12, 'G'),
            (16, 'G'),
            (20, 'G'),
            (24, 'G'),
        ],
    );
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "f1_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(4, &s1),
        r2: MateSpec::simple(4, &s1),
    });

    let s2 = mutate_slice(ref_str, 4, 32, &[(6, 'A'), (24, 'C')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "f2_CB:Z:BC2",
        xg: "GA",
        r1_is_reverse: false,
        r1: MateSpec::simple(4, &s2),
        r2: MateSpec::simple(4, &s2),
    });

    let bam = b.write(dir.path(), "reads");
    let vcf = write_vcf(
        dir.path(),
        "filters",
        &[("chr1", 48)],
        &[
            VcfRecordSpec {
                contig: "chr1",
                pos1: 9,
                ref_allele: "A",
                alt_alleles: &["G"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 13,
                ref_allele: "A",
                alt_alleles: &["G"],
                filter: VcfFilter::Dot,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 17,
                ref_allele: "A",
                alt_alleles: &["G"],
                filter: VcfFilter::LowQual,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 21,
                ref_allele: "A",
                alt_alleles: &["G"],
                filter: VcfFilter::PassAndLowQual,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 25,
                ref_allele: "A",
                alt_alleles: &["<DEL>", "*", "G", "C"],
                filter: VcfFilter::Pass,
            },
        ],
        VcfIndexKind::Tbi,
    );

    let mut cfg = default_config(bam, fa, dir.path(), "filters");
    cfg.truth_vcf = Some(vcf);
    methyl_extract::run(&cfg).expect("filter/multiallelic run succeeds");

    let rows = parse_bed_rows(&cfg.output);
    assert_eq!(rows.len(), 2);
    assert_eq!(
        rows[0][10], "8:A>G/simplex,12:A>G/simplex,24:A>G/simplex",
        "PASS, '.', and concrete multiallelic G must pass while LowQual and PASS;LowQual are rejected"
    );
    assert_eq!(
        rows[1][10], "24:A>C/simplex",
        "second concrete multiallelic ALT C must pass while <DEL> and * are ignored"
    );
}

#[test]
fn cli_rejects_legacy_underscore_flags_and_accepts_kebab_case() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "ACGTACGTACGTACGTACGTACGTACGTACGT";
    let fa = write_indexed_fasta(dir.path(), "ref", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);
    let s = mutate_slice(ref_str, 4, 24, &[(5, 'T')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "r1_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(4, &s),
        r2: MateSpec::simple(4, &s),
    });
    let bam = b.write(dir.path(), "reads");
    let out = dir.path().join("out.pairs.bed");
    let out_all = dir.path().join("out.all.bed");

    let bam_s = bam.to_str().expect("utf8");
    let fa_s = fa.to_str().expect("utf8");
    let out_s = out.to_str().expect("utf8");
    let all_s = out_all.to_str().expect("utf8");

    for bad_flag in [
        ["--trimming_Tn5", "5"],
        ["--cell_prefix", "P"],
        ["--ATAC", "Y"],
        ["--remove_chimera", "Y"],
        ["--map_quality_filter", "5"],
        ["--min_base_qual", "20"],
    ] {
        let mut args = vec![
            "methyl-extract",
            "-a",
            bam_s,
            "-r",
            fa_s,
            "-o",
            out_s,
            "--output-all",
            all_s,
        ];
        if bad_flag[0] != "--cell_prefix" {
            args.extend(["--cell-prefix", "P"]);
        }
        args.extend(bad_flag);
        let res = run_fdi(&args);
        assert!(
            !res.status.success(),
            "legacy underscore flag `{}` must be rejected by clap",
            bad_flag[0]
        );
    }

    let ok = run_fdi(&[
        "methyl-extract",
        "-a",
        bam_s,
        "-r",
        fa_s,
        "-o",
        out_s,
        "--output-all",
        all_s,
        "--cell-prefix",
        "SAMPLE",
        "-c",
        "2",
        "-t",
        "2",
        "-q",
        "5",
        "--min-base-qual",
        "20",
        "--atac",
        "Y",
        "--remove-chimera",
        "Y",
        "--chunk-size",
        "1000",
    ]);
    assert!(
        ok.status.success(),
        "valid kebab-case CLI failed: {}",
        String::from_utf8_lossy(&ok.stderr)
    );
    let counts = parse_stdout_counts(&ok.stdout);
    assert!(counts.iter().sum::<u64>() > 0);
}

const PARITY_REF: &str = concat!(
    "AAACAACTACCACGTCATCTTCCTCGCCACCTCCCCCG",
    "GCAGCTGCTGCCGCGACGTACGTACGTAACGTACGTAC",
    "GTACGTACGTACGTACGTACGTACGTACGTACGTACGT",
    "ACGTACGTACGTACGTACGTACGTACGTACGTACGTAC",
    "GTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAAAAAA"
);

fn add_parity_duplex_pair(b: &mut BamFixtureBuilder, ref_str: &str) {
    for (pos, expected) in [
        (13, "G"),
        (14, "T"),
        (19, "T"),
        (21, "C"),
        (24, "C"),
        (28, "A"),
        (30, "C"),
        (34, "C"),
        (38, "G"),
        (41, "G"),
    ] {
        assert_ref_base(ref_str, pos, expected);
    }

    // GA conversions at 13 and 41 bracket r3-agree C>T at 21 so GA is non-chimeric.
    let dup_ct_edits = [
        (14, 'C'),
        (19, 'G'),
        (21, 'T'),
        (24, 'T'),
        (28, 'T'),
        (30, 'T'),
        (34, 'A'),
        (38, 'T'),
    ];
    let dup_ga_edits = [
        (13, 'A'),
        (14, 'C'),
        (21, 'T'),
        (28, 'C'),
        (30, 'A'),
        (34, 'G'),
        (41, 'A'),
    ];
    let ct_r1 = mutate_slice(ref_str, 4, 36, &dup_ct_edits[..7]);
    let ct_r2 = mutate_slice(ref_str, 20, 48, &dup_ct_edits[2..]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "dup/ct_CB:Z:BC01",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec {
            cd: Some(5),
            ..MateSpec::simple(4, &ct_r1)
        },
        r2: MateSpec {
            cd: Some(7),
            ..MateSpec::simple(20, &ct_r2)
        },
    });
    let ga_r1 = mutate_slice(ref_str, 4, 36, &dup_ga_edits[..6]);
    let ga_r2 = mutate_slice(ref_str, 20, 48, &dup_ga_edits[2..]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "dup/ga_CB:Z:BC01",
        xg: "GA",
        r1_is_reverse: false,
        r1: MateSpec {
            cd: Some(4),
            ..MateSpec::simple(4, &ga_r1)
        },
        r2: MateSpec {
            cd: Some(6),
            ..MateSpec::simple(20, &ga_r2)
        },
    });
}

fn add_parity_auxiliary_pairs(b: &mut BamFixtureBuilder, ref_str: &str) {
    for (pos, expected) in [
        (54, "C"),
        (56, "T"),
        (70, "A"),
        (80, "G"),
        (90, "A"),
        (155, "C"),
        (168, "G"),
    ] {
        assert_ref_base(ref_str, pos, expected);
    }

    let no_r2 = mutate_slice(ref_str, 50, 71, &[(54, 'T'), (56, 'G')]);
    let no_r1 = mutate_slice(ref_str, 80, 102, &[(90, 'C')]);
    let mut no_r1_q = vec![35u8; no_r1.len()];
    no_r1_q[6] = 10;
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "nonov_CB:Z:BC02",
        xg: "CT",
        r1_is_reverse: true,
        r1: MateSpec {
            qual: Some(no_r1_q),
            cd: None,
            ..MateSpec::simple(80, &no_r1)
        },
        r2: MateSpec {
            cd: None,
            ..MateSpec::simple(50, &no_r2)
        },
    });

    let mut ind_r1_seq = mutate_slice(ref_str, 110, 120, &[(115, 'T')]);
    ind_r1_seq.push_str("GG");
    ind_r1_seq.push_str(&ref_str[120..126]);
    ind_r1_seq.push_str(&ref_str[128..140]);
    let ind_r2_seq = mutate_slice(ref_str, 128, 152, &[(135, 'T')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "indels_CB:Z:BC03",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec {
            pos: 110,
            cigar: vec![
                CigarOp::new(CigarOpType::Match, 10),
                CigarOp::new(CigarOpType::Insertion, 2),
                CigarOp::new(CigarOpType::Match, 6),
                CigarOp::new(CigarOpType::Deletion, 2),
                CigarOp::new(CigarOpType::Match, 12),
            ],
            seq: &ind_r1_seq,
            qual: None,
            mapq: 40,
            cd: Some(3),
        },
        r2: MateSpec::simple(128, &ind_r2_seq),
    });

    let chim = mutate_slice(ref_str, 150, 178, &[(155, 'T'), (168, 'A')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "chimera_CB:Z:BC04",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(150, &chim),
        r2: MateSpec::simple(150, &chim),
    });

    let unconv = ref_str[152..176].to_owned();
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "unconv_CB:Z:BC05",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(152, &unconv),
        r2: MateSpec::simple(152, &unconv),
    });

    let lowq_s = mutate_slice(ref_str, 154, 176, &[(159, 'T')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "lowq_CB:Z:BC06",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec {
            mapq: 5,
            ..MateSpec::simple(154, &lowq_s)
        },
        r2: MateSpec::simple(154, &lowq_s),
    });

    let short_s = ref_str[156..162].to_owned();
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "short_CB:Z:BC07",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(156, &short_s),
        r2: MateSpec::simple(156, &short_s),
    });
}

fn write_parity_truth_vcf(dir: &Path, ref_str: &str) -> PathBuf {
    let ins_ref = &ref_str[119..120];
    let ins_alt = format!("{ins_ref}GG");
    let del_ref = &ref_str[125..128];
    let del_alt = &ref_str[125..126];
    write_vcf(
        dir,
        "parity_truth",
        &[("chr1", 200)],
        &[
            VcfRecordSpec {
                contig: "chr1",
                pos1: 15,
                ref_allele: "T",
                alt_alleles: &["C"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 20,
                ref_allele: "T",
                alt_alleles: &["G"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 22,
                ref_allele: "C",
                alt_alleles: &["T"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 29,
                ref_allele: "A",
                alt_alleles: &["C"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 31,
                ref_allele: "C",
                alt_alleles: &["A"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 35,
                ref_allele: "C",
                alt_alleles: &["G"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 39,
                ref_allele: "G",
                alt_alleles: &["T"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 57,
                ref_allele: "T",
                alt_alleles: &["G"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 91,
                ref_allele: "A",
                alt_alleles: &["C"],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 120,
                ref_allele: ins_ref,
                alt_alleles: &[ins_alt.as_str()],
                filter: VcfFilter::Pass,
            },
            VcfRecordSpec {
                contig: "chr1",
                pos1: 126,
                ref_allele: del_ref,
                alt_alleles: &[del_alt],
                filter: VcfFilter::Pass,
            },
        ],
        VcfIndexKind::Tbi,
    )
}

fn assert_parity_mode(dir: &Path, bam: &Path, fa: &Path, vcf: Option<&Path>, mode: &str) {
    let rust_pairs_path = dir.join(format!("rust_{mode}.pairs.bed"));
    let rust_all_path = dir.join(format!("rust_{mode}.all.bed"));
    let py_pairs_path = dir.join(format!("py_{mode}.pairs.bed"));
    let py_all_path = dir.join(format!("py_{mode}.all.bed"));

    let mut rust_args = vec![
        "methyl-extract",
        "-a",
        bam.to_str().expect("utf8"),
        "-r",
        fa.to_str().expect("utf8"),
        "-o",
        rust_pairs_path.to_str().expect("utf8"),
        "--output-all",
        rust_all_path.to_str().expect("utf8"),
        "--cell-prefix",
        "PAR",
        "-c",
        "2",
        "-t",
        "3",
        "-q",
        "5",
        "--min-base-qual",
        "20",
        "--atac",
        "Y",
        "--remove-chimera",
        "Y",
        "--chunk-size",
        "60",
    ];
    let mut py_args = vec![
        "-a",
        bam.to_str().expect("utf8"),
        "-fo",
        py_pairs_path.to_str().expect("utf8"),
        "-fa",
        py_all_path.to_str().expect("utf8"),
        "--cell_prefix",
        "PAR",
        "-c",
        "1",
        "-t",
        "3",
        "-q",
        "5",
        "--min-base-qual",
        "20",
        "--ATAC",
        "Y",
        "--remove_chimera",
        "Y",
        "--chunk-size",
        "60",
    ];
    if let Some(vcf_path) = vcf {
        let vcf_s = vcf_path.to_str().expect("utf8");
        rust_args.extend(["--truth-vcf", vcf_s]);
        py_args.extend(["--truth-vcf", vcf_s]);
    }

    let rust_out = run_fdi(&rust_args);
    assert!(
        rust_out.status.success(),
        "fdi failed ({mode}): {}",
        String::from_utf8_lossy(&rust_out.stderr)
    );
    let py_out = run_legacy_python(&py_args);
    assert!(
        py_out.status.success(),
        "legacy python failed ({mode}): {}",
        String::from_utf8_lossy(&py_out.stderr)
    );

    let mut rust_all_rows = parse_bed_rows(&rust_all_path);
    let mut py_all_rows = parse_bed_rows(&py_all_path);
    sort_bed_rows(&mut rust_all_rows);
    sort_bed_rows(&mut py_all_rows);
    assert_eq!(
        rust_all_rows, py_all_rows,
        "10-col pre-reconciliation BED mismatch ({mode})"
    );

    let mut rust_pair_rows = parse_bed_rows(&rust_pairs_path);
    let mut py_pair_rows = parse_bed_rows(&py_pairs_path);
    sort_bed_rows(&mut rust_pair_rows);
    sort_bed_rows(&mut py_pair_rows);
    assert_eq!(
        rust_pair_rows, py_pair_rows,
        "13-col post-reconciliation BED mismatch ({mode})"
    );
    assert!(
        rust_pair_rows.len() >= 5,
        "parity fixture must retain duplex, non-overlapping, indel, and unconverted rows ({mode})"
    );

    let rust_cnt = parse_stdout_counts(&rust_out.stdout);
    let py_cnt = parse_stdout_counts(&py_out.stdout);
    assert_eq!(
        rust_cnt, py_cnt,
        "32-bin stdout context counts mismatch ({mode})"
    );
}

#[test]
fn legacy_python_parity_without_and_with_truth_vcf() {
    let dir = TempDir::new().expect("tempdir");
    assert_eq!(PARITY_REF.len(), 200, "parity reference must be 200 bp");
    let fa = write_indexed_fasta(dir.path(), "ref", &[("chr1", PARITY_REF)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", PARITY_REF)]);
    add_parity_duplex_pair(&mut b, PARITY_REF);
    add_parity_auxiliary_pairs(&mut b, PARITY_REF);
    let bam = b.write(dir.path(), "parity");
    let vcf = write_parity_truth_vcf(dir.path(), PARITY_REF);

    assert_parity_mode(dir.path(), &bam, &fa, None, "no_vcf");
    assert_parity_mode(dir.path(), &bam, &fa, Some(&vcf), "with_vcf");
}

struct BothRuns {
    rust_pairs: Vec<Vec<String>>,
    py_pairs: Vec<Vec<String>>,
    rust_counts: [u64; 32],
    py_counts: [u64; 32],
}

fn run_both_zero_trim(
    dir: &Path,
    tag: &str,
    bam: &Path,
    fa: &Path,
    vcf: Option<&Path>,
) -> BothRuns {
    let rust_pairs = dir.join(format!("{tag}_rust.pairs.bed"));
    let rust_all = dir.join(format!("{tag}_rust.all.bed"));
    let py_pairs = dir.join(format!("{tag}_py.pairs.bed"));
    let py_all = dir.join(format!("{tag}_py.all.bed"));

    let mut rust_args = vec![
        "methyl-extract",
        "-a",
        bam.to_str().expect("utf8"),
        "-r",
        fa.to_str().expect("utf8"),
        "-o",
        rust_pairs.to_str().expect("utf8"),
        "--output-all",
        rust_all.to_str().expect("utf8"),
        "--cell-prefix",
        "D",
        "-c",
        "1",
        "-t",
        "0",
        "-q",
        "5",
        "--min-base-qual",
        "20",
        "--atac",
        "Y",
        "--remove-chimera",
        "Y",
        "--chunk-size",
        "1000",
    ];
    let mut py_args = vec![
        "-a",
        bam.to_str().expect("utf8"),
        "-fo",
        py_pairs.to_str().expect("utf8"),
        "-fa",
        py_all.to_str().expect("utf8"),
        "--cell_prefix",
        "D",
        "-c",
        "1",
        "-t",
        "0",
        "-q",
        "5",
        "--min-base-qual",
        "20",
        "--ATAC",
        "Y",
        "--remove_chimera",
        "Y",
        "--chunk-size",
        "1000",
    ];
    if let Some(v) = vcf {
        let v_str = v.to_str().expect("utf8");
        rust_args.extend(["--truth-vcf", v_str]);
        py_args.extend(["--truth-vcf", v_str]);
    }

    let r_out = run_fdi(&rust_args);
    assert!(
        r_out.status.success(),
        "fdi failed ({tag}): {}",
        String::from_utf8_lossy(&r_out.stderr)
    );
    let p_out = run_legacy_python(&py_args);
    assert!(
        p_out.status.success(),
        "python failed ({tag}): {}",
        String::from_utf8_lossy(&p_out.stderr)
    );

    let mut rp = parse_bed_rows(&rust_pairs);
    let mut pp = parse_bed_rows(&py_pairs);
    sort_bed_rows(&mut rp);
    sort_bed_rows(&mut pp);
    BothRuns {
        rust_pairs: rp,
        py_pairs: pp,
        rust_counts: parse_stdout_counts(&r_out.stdout),
        py_counts: parse_stdout_counts(&p_out.stdout),
    }
}

#[test]
fn intentional_diff_read_edge_context_resolved_from_fasta() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "AACAAAAA";
    let fa = write_indexed_fasta(dir.path(), "d1", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);
    let s = mutate_slice(ref_str, 2, 7, &[(2, 'T')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "edge_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(2, &s),
        r2: MateSpec::simple(2, &s),
    });
    let bam = b.write(dir.path(), "d1");
    let res = run_both_zero_trim(dir.path(), "d1", &bam, &fa, None);
    assert_eq!(res.rust_pairs.len(), 1);
    assert_eq!(res.rust_pairs[0][4], "0");
    assert_eq!(
        res.rust_counts[1], 1,
        "Rust resolves ACA->a at read edge from FASTA"
    );
    assert!(
        res.py_pairs.is_empty(),
        "legacy emits '.' at read edge so drops 0-site row"
    );
    assert_eq!(res.py_counts, [0u64; 32]);
}

#[test]
fn intentional_diff_single_mate_low_quality_base_survives_overlap_merge() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "AAACAAACAA";
    let fa = write_indexed_fasta(dir.path(), "d2", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);
    let s = mutate_slice(ref_str, 1, 9, &[(3, 'T')]);
    let mut q1 = vec![35u8; s.len()];
    q1[2] = 10;
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "lowq_mate_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec {
            qual: Some(q1),
            ..MateSpec::simple(1, &s)
        },
        r2: MateSpec::simple(1, &s),
    });
    let bam = b.write(dir.path(), "d2");
    let res = run_both_zero_trim(dir.path(), "d2", &bam, &fa, None);
    assert_eq!(
        res.rust_pairs[0][4], "2,6",
        "Rust retains valid R2 base at pos 3 (offset 2)"
    );
    assert_eq!(res.rust_pairs[0][11], ".");
    assert_eq!(
        res.py_pairs[0][4], "6",
        "legacy drops pos 3 because min(10, 35) < 20"
    );
    assert_eq!(res.py_pairs[0][11], "3");
}

#[test]
fn intentional_diff_trailing_cigar_soft_clip_ignored() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "AAACAAACAAA";
    let fa = write_indexed_fasta(dir.path(), "d3", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);
    let mut s1 = mutate_slice(ref_str, 1, 8, &[(3, 'T')]);
    s1.push_str("GGG");
    let s2 = mutate_slice(ref_str, 1, 8, &[(3, 'T')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "softclip_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec {
            pos: 1,
            cigar: vec![
                CigarOp::new(CigarOpType::Match, 7),
                CigarOp::new(CigarOpType::SoftClip, 3),
            ],
            seq: &s1,
            qual: None,
            mapq: 40,
            cd: Some(2),
        },
        r2: MateSpec::simple(1, &s2),
    });
    let bam = b.write(dir.path(), "d3");
    let res = run_both_zero_trim(dir.path(), "d3", &bam, &fa, None);
    assert_eq!(
        res.rust_pairs[0][10], "",
        "Rust ignores trailing 3S soft clip"
    );
    assert_eq!(
        res.py_pairs[0][10], "7:C>CGGG/simplex",
        "legacy falsely emits trailing 3S soft clip as an insertion"
    );
}

#[test]
fn intentional_diff_two_ct_plus_one_ga_group_emitted_as_three_simplex() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "AAACAAAGGAAA";
    let fa = write_indexed_fasta(dir.path(), "d4", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);
    let ct1 = mutate_slice(ref_str, 1, 11, &[(3, 'T'), (5, 'G')]);
    let ga1 = mutate_slice(ref_str, 1, 11, &[(7, 'A'), (5, 'G')]);
    let ct2 = mutate_slice(ref_str, 1, 11, &[(3, 'T'), (5, 'G')]);
    for (qn, xg, seq) in [
        ("a_ct1_CB:Z:BC1", "CT", ct1),
        ("b_ga1_CB:Z:BC1", "GA", ga1),
        ("c_ct2_CB:Z:BC1", "CT", ct2),
    ] {
        b.add_pair(&PairSpec {
            contig: "chr1",
            qname: qn,
            xg,
            r1_is_reverse: false,
            r1: MateSpec::simple(1, &seq),
            r2: MateSpec::simple(1, &seq),
        });
    }
    let bam = b.write(dir.path(), "d4");
    let res = run_both_zero_trim(dir.path(), "d4", &bam, &fa, None);
    assert_eq!(res.rust_pairs.len(), 3);
    assert!(
        res.rust_pairs.iter().all(|r| r[10] == "5:A>G/simplex"),
        "Rust emits all 3 rows as simplex: {:?}",
        res.rust_pairs
    );
    let py_duplex_cnt = res
        .py_pairs
        .iter()
        .filter(|r| r[10] == "5:A>G/duplex")
        .count();
    let py_simplex_cnt = res
        .py_pairs
        .iter()
        .filter(|r| r[10] == "5:A>G/simplex")
        .count();
    assert_eq!(
        (py_duplex_cnt, py_simplex_cnt),
        (2, 1),
        "legacy greedily pairs first CT+GA as duplex and leaves 3rd as simplex"
    );
}

#[test]
fn intentional_diff_truth_vcf_dropping_r3_agree_restores_methylation() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "AAACAAACAA";
    let fa = write_indexed_fasta(dir.path(), "d5", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);
    let s = mutate_slice(ref_str, 1, 9, &[(3, 'T')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "r3ct_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(1, &s),
        r2: MateSpec::simple(1, &s),
    });
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "r3ga_CB:Z:BC1",
        xg: "GA",
        r1_is_reverse: false,
        r1: MateSpec::simple(1, &s),
        r2: MateSpec::simple(1, &s),
    });
    let bam = b.write(dir.path(), "d5");
    let empty_vcf = write_vcf(
        dir.path(),
        "d5_empty",
        &[("chr1", 10)],
        &[],
        VcfIndexKind::Tbi,
    );
    let res = run_both_zero_trim(dir.path(), "d5", &bam, &fa, Some(&empty_vcf));
    assert_eq!(res.rust_pairs.len(), 1);
    assert_eq!(
        res.rust_pairs[0][4], "2,6",
        "Rust restores converted site at offset 2"
    );
    assert_eq!(res.rust_pairs[0][5], "1,0");
    assert_eq!(res.py_pairs.len(), 1);
    assert_eq!(
        res.py_pairs[0][4], "6",
        "legacy keeps offset 2 masked after dropping r3-agree"
    );
    assert_eq!(res.py_pairs[0][5], "0");
}

#[test]
fn intentional_diff_truth_vcf_dual_confirmed_conflict_keeps_each_allele() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "AAACAAAGGAAA";
    let fa = write_indexed_fasta(dir.path(), "d6", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);
    let ct = mutate_slice(ref_str, 1, 11, &[(3, 'T'), (5, 'C')]);
    let ga = mutate_slice(ref_str, 1, 11, &[(7, 'A'), (5, 'G')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "conf_ct_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(1, &ct),
        r2: MateSpec::simple(1, &ct),
    });
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "conf_ga_CB:Z:BC1",
        xg: "GA",
        r1_is_reverse: false,
        r1: MateSpec::simple(1, &ga),
        r2: MateSpec::simple(1, &ga),
    });
    let bam = b.write(dir.path(), "d6");
    let both_vcf = write_vcf(
        dir.path(),
        "d6_both",
        &[("chr1", 12)],
        &[VcfRecordSpec {
            contig: "chr1",
            pos1: 6,
            ref_allele: "A",
            alt_alleles: &["C", "G"],
            filter: VcfFilter::Pass,
        }],
        VcfIndexKind::Tbi,
    );
    let res = run_both_zero_trim(dir.path(), "d6", &bam, &fa, Some(&both_vcf));
    assert_eq!(res.rust_pairs.len(), 2);
    assert_eq!(
        res.rust_pairs[0][10], "5:A>C/r2-disagree",
        "Rust keeps CT allele on CT row"
    );
    assert_eq!(
        res.rust_pairs[1][10], "5:A>G/r2-disagree",
        "Rust keeps GA allele on GA row"
    );
    assert_eq!(res.py_pairs.len(), 2);
    assert_eq!(
        res.py_pairs[0][10], res.py_pairs[1][10],
        "legacy collapses dual-confirmed conflict to a single allele on both rows"
    );
}

#[test]
fn intentional_diff_truth_vcf_filters_normalized_indels_preserving_bam_anchor() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "AAACGAAAAATAATCAAA";
    assert_eq!(&ref_str[4..11], "GAAAAAT");
    assert_eq!(&ref_str[13..15], "TC");
    let fa = write_indexed_fasta(dir.path(), "d7", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);

    let mut seq = String::new();
    seq.push_str(&mutate_slice(ref_str, 1, 9, &[(3, 'T')]));
    seq.push_str(&ref_str[10..14]);
    seq.push_str(&ref_str[15..17]);
    let cigar = vec![
        CigarOp::new(CigarOpType::Match, 8),
        CigarOp::new(CigarOpType::Deletion, 1),
        CigarOp::new(CigarOpType::Match, 4),
        CigarOp::new(CigarOpType::Deletion, 1),
        CigarOp::new(CigarOpType::Match, 2),
    ];
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "ind_filt_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec {
            pos: 1,
            cigar: cigar.clone(),
            seq: &seq,
            qual: None,
            mapq: 40,
            cd: Some(2),
        },
        r2: MateSpec {
            pos: 1,
            cigar,
            seq: &seq,
            qual: None,
            mapq: 40,
            cd: Some(2),
        },
    });
    let bam = b.write(dir.path(), "d7");
    let vcf = write_vcf(
        dir.path(),
        "d7_vcf",
        &[("chr1", 18)],
        &[VcfRecordSpec {
            contig: "chr1",
            pos1: 5,
            ref_allele: "GA",
            alt_alleles: &["G"],
            filter: VcfFilter::Pass,
        }],
        VcfIndexKind::Tbi,
    );
    let res = run_both_zero_trim(dir.path(), "d7", &bam, &fa, Some(&vcf));
    assert_eq!(
        res.rust_pairs[0][10], "8:AA>A/simplex",
        "Rust keeps normalized-matching indel with original BAM anchor 8 and drops unfiltered 13:TC>T"
    );
    assert_eq!(
        res.py_pairs[0][10], "8:AA>A/simplex,13:TC>T/simplex",
        "legacy leaves both indels unfiltered"
    );
}

#[test]
fn intentional_diff_mutation_only_post_row_retained_with_zero_sites() {
    let dir = TempDir::new().expect("tempdir");
    let ref_str = "AAAAAAAAAAAA";
    let fa = write_indexed_fasta(dir.path(), "d8", &[("chr1", ref_str)]);
    let mut b = BamFixtureBuilder::new(&[("chr1", ref_str)]);
    let s = mutate_slice(ref_str, 1, 11, &[(5, 'G')]);
    b.add_pair(&PairSpec {
        contig: "chr1",
        qname: "mutonly_CB:Z:BC1",
        xg: "CT",
        r1_is_reverse: false,
        r1: MateSpec::simple(1, &s),
        r2: MateSpec::simple(1, &s),
    });
    let bam = b.write(dir.path(), "d8");
    let res = run_both_zero_trim(dir.path(), "d8", &bam, &fa, None);
    assert_eq!(
        res.rust_pairs.len(),
        1,
        "Rust retains mutation-only post-reconciliation row"
    );
    assert_eq!(res.rust_pairs[0][4], "");
    assert_eq!(res.rust_pairs[0][5], "");
    assert_eq!(res.rust_pairs[0][7], "0");
    assert_eq!(res.rust_pairs[0][10], "5:A>G/simplex");
    assert!(
        res.py_pairs.is_empty(),
        "legacy drops post-reconciliation rows with 0 methylation sites"
    );
}
