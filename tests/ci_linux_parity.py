#!/usr/bin/env python3
"""Self-contained Linux/macOS differential parity check for LagottoSV vs pinned Sniffles2 v2.8.1."""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import pysam

IGNORED_HEADERS = ("##fileDate=", "##command=", "##genotypeFileDate=", "##genotypeCommand=")


def parse_vcf(path: Path) -> tuple[list[str], str, Counter[tuple]]:
    headers: list[str] = []
    chrom = ""
    records: Counter[tuple] = Counter()
    for raw in path.read_text(encoding="utf-8").splitlines():
        if not raw:
            continue
        if raw.startswith("##"):
            if raw.startswith(IGNORED_HEADERS):
                continue
            headers.append(raw)
        elif raw.startswith("#CHROM"):
            chrom = raw
        else:
            cols = raw.split("\t")
            info_items = []
            for item in cols[7].split(";"):
                if not item:
                    continue
                if item.startswith("RNAMES="):
                    rnames = ",".join(sorted(item[7:].split(",")))
                    info_items.append(("RNAMES", rnames))
                elif "=" in item:
                    k, v = item.split("=", 1)
                    info_items.append((k, v))
                else:
                    info_items.append((item, True))
            rec = (cols[0], int(cols[1]), cols[2], cols[3], cols[4], cols[5], cols[6], tuple(sorted(info_items)), tuple(cols[8:]))
            records[rec] += 1
    return sorted(headers), chrom, records


def assert_vcf_equal(a: Path, b: Path, label: str) -> int:
    ha, ca, ra = parse_vcf(a)
    hb, cb, rb = parse_vcf(b)
    assert ha == hb, f"{label}: header diff:\nA={set(ha)-set(hb)}\nB={set(hb)-set(ha)}"
    assert ca == cb, f"{label}: #CHROM line mismatch"
    assert ra == rb, f"{label}: record diff:\nmissing={ra-rb}\nextra={rb-ra}"
    return sum(ra.values())


def build_synthetic_inputs(work: Path) -> tuple[Path, Path, Path]:
    rng_bases = "ACGT"
    seq1 = "".join(rng_bases[(i * 7 + i // 11) % 4] for i in range(120_000))
    seq2 = "".join(rng_bases[(i * 13 + i // 5) % 4] for i in range(80_000))
    ref_fa = work / "ref.fa"
    ref_fa.write_text(f">ctg1\n{seq1}\n>ctg2\n{seq2}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))

    del_start, del_end = 30_000, 30_250
    ins_pos = 70_000
    ins_seq = "".join(rng_bases[(i * 3 + 1) % 4] for i in range(250))

    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "ctg1", "LN": len(seq1)}, {"SN": "ctg2", "LN": len(seq2)}],
    })

    def write_bam(out_bam: Path, seed_offset: int) -> None:
        unsorted = work / f"unsorted_{out_bam.name}"
        with pysam.AlignmentFile(unsorted, "wb", header=header) as bam:
            idx = 0
            # Reference reads across ctg1 (~16x depth)
            for start in range(1_000, 105_000, 500):
                read = pysam.AlignedSegment(header)
                read.query_name = f"ref_ctg1_{seed_offset}_{idx}"
                read.flag = 0
                read.reference_id = 0
                read.reference_start = start
                read.mapping_quality = 60
                rseq = seq1[read.reference_start : read.reference_start + 8_000]
                read.query_sequence = rseq
                read.cigar = [(7, len(rseq))]
                read.query_qualities = pysam.qualitystring_to_array("I" * len(rseq))
                bam.write(read)
                idx += 1

            # Planted DEL (-250 bp at 30_000)
            for rep in range(20):
                rs = 26_000 + rep * 23
                read = pysam.AlignedSegment(header)
                read.query_name = f"del_ctg1_{seed_offset}_{rep}"
                read.flag = 0
                read.reference_id = 0
                read.reference_start = rs
                read.mapping_quality = 60
                left = seq1[rs:del_start]
                right = seq1[del_end : rs + 8_000]
                read.query_sequence = left + right
                read.cigar = [(7, len(left)), (2, del_end - del_start), (7, len(right))]
                read.query_qualities = pysam.qualitystring_to_array("I" * len(read.query_sequence))
                bam.write(read)

            # Planted INS (+250 bp at 70_000)
            for rep in range(20):
                rs = 66_000 + rep * 29
                read = pysam.AlignedSegment(header)
                read.query_name = f"ins_ctg1_{seed_offset}_{rep}"
                read.flag = 0
                read.reference_id = 0
                read.reference_start = rs
                read.mapping_quality = 60
                left = seq1[rs:ins_pos]
                right = seq1[ins_pos : rs + 8_000]
                read.query_sequence = left + ins_seq + right
                read.cigar = [(7, len(left)), (1, len(ins_seq)), (7, len(right))]
                read.query_qualities = pysam.qualitystring_to_array("I" * len(read.query_sequence))
                bam.write(read)

            # ctg2 baseline reads
            for start in range(1_000, 65_000, 600):
                for rep in range(4):
                    read = pysam.AlignedSegment(header)
                    read.query_name = f"ref_ctg2_{seed_offset}_{start}_{rep}"
                    read.flag = 0
                    read.reference_id = 1
                    read.reference_start = start + rep * 11
                    read.mapping_quality = 60
                    rseq = seq2[read.reference_start : read.reference_start + 8_000]
                    read.query_sequence = rseq
                    read.cigar = [(7, len(rseq))]
                    read.query_qualities = pysam.qualitystring_to_array("I" * len(rseq))
                    bam.write(read)

        pysam.sort("-o", str(out_bam), str(unsorted))
        pysam.index(str(out_bam))
        unsorted.unlink()

    bam_a = work / "sampleA.bam"
    bam_b = work / "sampleB.bam"
    write_bam(bam_a, 1)
    write_bam(bam_b, 2)
    return ref_fa, bam_a, bam_b


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify LagottoSV vs upstream Sniffles2 v2.8.1 parity.")
    parser.add_argument("--upstream-bin", required=True, help="Path to upstream sniffles binary")
    parser.add_argument("--lagotto-bin", required=True, help="Path to LagottoSV lagottosv binary")
    args = parser.parse_args()

    with tempfile.TemporaryDirectory(prefix="lagotto_ci_parity_") as tmp:
        work = Path(tmp)
        ref_fa, bam_a, bam_b = build_synthetic_inputs(work)

        up_vcf_a = work / "up_A.vcf"
        up_snf_a = work / "up_A.snf"
        up_snf_b = work / "up_B.snf"
        lg_vcf_a = work / "lg_A.vcf"
        lg_snf_a = work / "lg_A.snf"
        lg_snf_b = work / "lg_B.snf"
        py_vcf_a = work / "py_A.vcf"

        subprocess.run([args.upstream_bin, "-i", str(bam_a), "-v", str(up_vcf_a), "--snf", str(up_snf_a), "--reference", str(ref_fa), "--all-contigs", "-t", "2"], check=True)
        subprocess.run([args.upstream_bin, "-i", str(bam_b), "--snf", str(up_snf_b), "--reference", str(ref_fa), "--all-contigs", "-t", "2"], check=True)

        subprocess.run([args.lagotto_bin, "-i", str(bam_a), "-v", str(lg_vcf_a), "--snf", str(lg_snf_a), "--reference", str(ref_fa), "--all-contigs", "-t", "2"], check=True)
        subprocess.run([args.lagotto_bin, "-i", str(bam_b), "--snf", str(lg_snf_b), "--reference", str(ref_fa), "--all-contigs", "-t", "2"], check=True)

        env_py = os.environ.copy()
        env_py["LAGOTTOSV_FORCE_PYTHON"] = "1"
        subprocess.run([args.lagotto_bin, "-i", str(bam_a), "-v", str(py_vcf_a), "--reference", str(ref_fa), "--all-contigs", "-t", "2"], env=env_py, check=True)

        n_a = assert_vcf_equal(up_vcf_a, lg_vcf_a, "Rust vs B0 sampleA")
        assert_vcf_equal(up_vcf_a, py_vcf_a, "Force-Python vs B0 sampleA")
        assert n_a >= 2, f"Expected >= 2 planted SVs, got {n_a}"

        vcf_txt = lg_vcf_a.read_text(encoding="utf-8")
        assert "##source=Sniffles2_2.8.1" in vcf_txt
        assert "Sniffles2." in vcf_txt

        # Verify 2x2 bidirectional SNF combine parity using TSV sample names
        def write_tsv(tsv_path: Path, snf_a: Path, snf_b: Path) -> None:
            tsv_path.write_text(f"{snf_a}\tsample_A\n{snf_b}\tsample_B\n", encoding="utf-8")

        tsv_b0_b0 = work / "b0_b0.tsv"
        tsv_lg_lg = work / "lg_lg.tsv"
        tsv_b0_lg = work / "b0_lg.tsv"
        tsv_lg_b0 = work / "lg_b0.tsv"
        write_tsv(tsv_b0_b0, up_snf_a, up_snf_b)
        write_tsv(tsv_lg_lg, lg_snf_a, lg_snf_b)
        write_tsv(tsv_b0_lg, lg_snf_a, up_snf_b)
        write_tsv(tsv_lg_b0, up_snf_a, lg_snf_b)

        c_b0_b0 = work / "comb_b0_b0.vcf"
        c_lg_lg = work / "comb_lg_lg.vcf"
        c_b0_lg = work / "comb_b0_lg.vcf"
        c_lg_b0 = work / "comb_lg_b0.vcf"

        subprocess.run([args.upstream_bin, "--input", str(tsv_b0_b0), "--vcf", str(c_b0_b0), "-t", "2"], check=True)
        subprocess.run([args.lagotto_bin, "--input", str(tsv_lg_lg), "--vcf", str(c_lg_lg), "-t", "2"], check=True)
        subprocess.run([args.upstream_bin, "--input", str(tsv_b0_lg), "--vcf", str(c_b0_lg), "-t", "2"], check=True)
        subprocess.run([args.lagotto_bin, "--input", str(tsv_lg_b0), "--vcf", str(c_lg_b0), "-t", "2"], check=True)

        n_comb = assert_vcf_equal(c_b0_b0, c_lg_lg, "2x2 SNF Lagotto->Lagotto")
        assert_vcf_equal(c_b0_b0, c_b0_lg, "2x2 SNF Lagotto->B0")
        assert_vcf_equal(c_b0_b0, c_lg_b0, "2x2 SNF B0->Lagotto")

        from lagottosv.snf import SNFile
        with open(lg_snf_a, "rb") as fh:
            snf_obj = SNFile(SimpleNamespace(combine_close_handles=False, reqc="auto"), fh, str(lg_snf_a))
            snf_obj.read_header()
            assert snf_obj.reqc is False

        print(f"Linux/macOS differential parity PASS: {n_a} single-sample SVs, {n_comb} 2x2 combined SVs, 0 diffs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
