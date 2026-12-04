#!/usr/bin/env python3
import argparse
from array import array
from dataclasses import dataclass, field
import os
from pathlib import Path
import shutil
import sys

CONTIG = "chr1"
CONTIG_LEN = 120
DEFAULT_BQ = 35
FLAG_R1_FWD = 0x1 | 0x2 | 0x20 | 0x40
FLAG_R2_REV = 0x1 | 0x2 | 0x10 | 0x80

REF_OVERRIDES: dict[int, str] = {
    20: "C",
    30: "T",
    35: "G",
    40: "C",
    50: "G",
    85: "C",
}


@dataclass(frozen=True)
class PairSpec:
    qname: str
    xg: str
    r1_span: tuple[int, int]
    r2_span: tuple[int, int]
    mapq: int
    r1_cd: int | None = None
    r2_cd: int | None = None
    subs: dict[int, str] = field(default_factory=dict)
    low_bq: dict[int, int] = field(default_factory=dict)


PAIR_SPECS: tuple[PairSpec, ...] = (
    PairSpec(
        qname="dup_ct_CB:Z:BC01",
        xg="CT",
        r1_span=(10, 55),
        r2_span=(25, 70),
        mapq=30,
        r1_cd=3,
        r2_cd=2,
        subs={20: "T", 30: "G", 40: "T"},
        low_bq={15: 5},
    ),
    PairSpec(
        qname="dup_ga_CB:Z:BC01",
        xg="GA",
        r1_span=(10, 55),
        r2_span=(25, 70),
        mapq=30,
        r1_cd=4,
        r2_cd=5,
        subs={30: "G", 35: "A", 40: "T", 50: "A"},
    ),
    PairSpec(
        qname="unconv_CB:Z:BC02",
        xg="CT",
        r1_span=(75, 100),
        r2_span=(90, 115),
        mapq=30,
    ),
    PairSpec(
        qname="chimera_CB:Z:BC03",
        xg="CT",
        r1_span=(10, 55),
        r2_span=(25, 70),
        mapq=30,
        subs={20: "T", 50: "A"},
    ),
    PairSpec(
        qname="lowq_CB:Z:BC04",
        xg="CT",
        r1_span=(75, 100),
        r2_span=(90, 115),
        mapq=5,
        subs={85: "T"},
    ),
)

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    f"##contig=<ID={CONTIG},length={CONTIG_LEN}>\n"
    '##FILTER=<ID=PASS,Description="All filters passed">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)

TRUTH_RECORDS = (f"{CONTIG}\t31\t.\tT\tG\t.\tPASS\t.\n",)


def build_reference() -> str:
    bases = ["A"] * CONTIG_LEN
    for pos, base in REF_OVERRIDES.items():
        bases[pos] = base
    return "".join(bases)


def write_fasta(pysam, out_dir: Path, ref_seq: str) -> Path:
    ref_fa = out_dir / "ref.fa"
    ref_fai = out_dir / "ref.fa.fai"
    if ref_fai.exists():
        ref_fai.unlink()
    ref_fa.write_text(f">{CONTIG}\n{ref_seq}\n", encoding="ascii")
    pysam.faidx(str(ref_fa))
    return ref_fa


def build_mate_record(pysam, header, pair: PairSpec, *, is_read1: bool, ref_seq: str):
    start, end = pair.r1_span if is_read1 else pair.r2_span
    mate_start = pair.r2_span[0] if is_read1 else pair.r1_span[0]
    span_len = end - start
    tlen_mag = max(pair.r1_span[1], pair.r2_span[1]) - min(pair.r1_span[0], pair.r2_span[0])

    seq = list(ref_seq[start:end])
    for pos, base in pair.subs.items():
        if start <= pos < end:
            seq[pos - start] = base

    quals = array("B", [DEFAULT_BQ] * span_len)
    for pos, qual in pair.low_bq.items():
        if start <= pos < end:
            quals[pos - start] = qual

    rec = pysam.AlignedSegment(header)
    rec.query_name = pair.qname
    rec.flag = FLAG_R1_FWD if is_read1 else FLAG_R2_REV
    rec.reference_id = 0
    rec.reference_start = start
    rec.mapping_quality = pair.mapq
    rec.cigartuples = [(0, span_len)]
    rec.next_reference_id = 0
    rec.next_reference_start = mate_start
    rec.template_length = tlen_mag if is_read1 else -tlen_mag
    rec.query_sequence = "".join(seq)
    rec.query_qualities = quals

    rec.set_tag("XG", pair.xg, value_type="Z")
    rec.set_tag("XR", "CT" if is_read1 else "GA", value_type="Z")
    cd = pair.r1_cd if is_read1 else pair.r2_cd
    if cd is not None:
        rec.set_tag("cD", cd, value_type="i")
    return rec


def write_bam(pysam, out_dir: Path, ref_seq: str) -> Path:
    reads_bam = out_dir / "reads.bam"
    reads_bai = out_dir / "reads.bam.bai"
    if reads_bai.exists():
        reads_bai.unlink()

    header_dict = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": CONTIG, "LN": CONTIG_LEN}],
    }
    header = pysam.AlignmentHeader.from_dict(header_dict)

    records = []
    for pair in PAIR_SPECS:
        records.append(build_mate_record(pysam, header, pair, is_read1=True, ref_seq=ref_seq))
        records.append(build_mate_record(pysam, header, pair, is_read1=False, ref_seq=ref_seq))
    records.sort(key=lambda r: (r.reference_id, r.reference_start, r.query_name, r.flag))

    with pysam.AlignmentFile(str(reads_bam), "wb", header=header) as bam:
        for rec in records:
            bam.write(rec)

    pysam.index(str(reads_bam))
    return reads_bam


def write_indexed_vcf(pysam, out_dir: Path, stem: str, records: tuple[str, ...]) -> Path:
    plain_vcf = out_dir / f"{stem}.vcf"
    gz_vcf = out_dir / f"{stem}.vcf.gz"
    tbi_vcf = out_dir / f"{stem}.vcf.gz.tbi"
    for path in (plain_vcf, gz_vcf, tbi_vcf):
        if path.exists():
            path.unlink()

    plain_vcf.write_text(VCF_HEADER + "".join(records), encoding="ascii")
    pysam.tabix_index(str(plain_vcf), preset="vcf", force=True, keep_original=False)
    if plain_vcf.exists():
        plain_vcf.unlink()
    return gz_vcf


def write_vcfs(pysam, out_dir: Path) -> tuple[Path, Path, Path]:
    truth_vcf = write_indexed_vcf(pysam, out_dir, "truth", TRUTH_RECORDS)
    empty_vcf = write_indexed_vcf(pysam, out_dir, "empty", ())

    unindexed_vcf = out_dir / "unindexed.vcf.gz"
    for suffix in (".tbi", ".csi"):
        stale_index = out_dir / f"unindexed.vcf.gz{suffix}"
        if stale_index.exists():
            stale_index.unlink()
    shutil.copyfile(truth_vcf, unindexed_vcf)
    return truth_vcf, empty_vcf, unindexed_vcf


def parse_args(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="make-methyl-fixtures.py",
        description="Generate deterministic indexed fixtures for fdi methyl-extract verification.",
    )
    parser.add_argument("out_dir", metavar="<out-dir>", help="Output directory for generated fixtures.")
    return parser.parse_args(argv)


def main(argv: list[str]) -> int:
    args = parse_args(argv)
    if not args.out_dir or not args.out_dir.strip():
        print("error: <out-dir> must not be empty", file=sys.stderr)
        return 1

    out_dir = Path(os.path.abspath(args.out_dir))
    if out_dir.exists() and not out_dir.is_dir():
        print(f"error: output path exists and is not a directory: {out_dir}", file=sys.stderr)
        return 1

    try:
        import pysam
    except ImportError as exc:
        print(f"error: pysam is required to generate methyl-extract fixtures ({exc})", file=sys.stderr)
        return 1

    out_dir.mkdir(parents=True, exist_ok=True)
    ref_seq = build_reference()
    ref_fa = write_fasta(pysam, out_dir, ref_seq)
    reads_bam = write_bam(pysam, out_dir, ref_seq)
    truth_vcf, empty_vcf, unindexed_vcf = write_vcfs(pysam, out_dir)

    print(f"REF_FA={ref_fa}")
    print(f"READS_BAM={reads_bam}")
    print(f"TRUTH_VCF={truth_vcf}")
    print(f"EMPTY_VCF={empty_vcf}")
    print(f"UNINDEXED_VCF={unindexed_vcf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
