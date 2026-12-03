![LagottoSV](assets/lagottosv-wordmark.svg)

# LagottoSV 0.2.0rc1 accelerates Sniffles2 v2.8.1 on Apple Silicon with a portable Rust data plane and exact VCF/SNF compatibility

**Sniff out variation. Carry less.**

LagottoSV is a performance-engineered derivative of Sniffles2 that replaces dense Python alignment loops and HTSlib Cython bindings with a portable `cp311-abi3` Rust data plane, compact arena storage, sparse genomic coverage, and zero-`fork()` multithreaded BAM scheduling while preserving the upstream structural variant calling model.

LagottoSV (`0.2.0rc1`) derives from upstream [Sniffles2 `v2.8.1`](https://github.com/fritzsedlazeck/Sniffles) (commit `684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3`, MIT License, authored by Moritz Smolka, Hermann Romanek, and Fritz J. Sedlazeck). It is an independent community-maintained derivative and is not endorsed by, affiliated with, or officially supported by the Sniffles2 authors or their institutions. See [PROVENANCE.md](PROVENANCE.md), [PROJECT_IDENTITY.md](PROJECT_IDENTITY.md), and [AUTHORS.md](AUTHORS.md).

## Supported platforms and release status: portable cp311-abi3 macOS Apple Silicon wheel

- **Release version:** `0.2.0rc1` (tag `v0.2.0rc1` on branch `release/lagottosv-0.2.0rc1`).
- **Prebuilt binary wheel (`lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl`):** Requires CPython `>=3.11` (`cp311-abi3`), macOS `11.0+` (`arm64`), and any stock PyPI `pysam>=0.22.0` (zero Homebrew `htslib` compilation required). Compiled with `-C target-cpu=apple-m1` (portable Apple Silicon ISA baseline across M1 through M5); empirically verified only on Apple M5 Pro running macOS `27.2` and CPython `3.14.7`.
- **Source distribution (`lagottosv-0.2.0rc1.tar.gz`):** Targets macOS Apple Silicon (`arm64`) with Python `>=3.11`, Rust (`cargo`), `maturin`, and Apple Clang.
- **Untested platforms:** Apple M1 through M4 hardware, macOS 11 to 15, Python 3.11 to 3.13, Linux, and x86-64 are not built or tested in `0.2.0rc1`.
- **Distribution status:** Local release-candidate artifacts only (`dist/lagottosv-0.2.0rc1.tar.gz` and `dist/lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl`). No public upload to PyPI or Bioconda has been performed. Post-build qualification digests and reports (`RELEASE_QUALIFICATION.md` and `SNF_COMPATIBILITY_REPORT.md`) are published alongside the frozen archives per [QUALIFICATION_POLICY.md](QUALIFICATION_POLICY.md).

## Install LagottoSV directly with stock PyPI pysam

Because `lagottosv._rust_core` (internal codename Truffle Engine) handles indexed BAM decompression, CIGAR/SA lead extraction, sparse coverage, cluster merge, and NEON consensus entirely in Rust with statically linked `libdeflate`, it links strictly macOS system libraries (`/usr/lib/libiconv.2.dylib` and `/usr/lib/libSystem.B.dylib`). No Homebrew `htslib` build or source-compiled `pysam` is needed:

```zsh
# 1. Create an isolated Python >=3.11 arm64 virtual environment
python3 -m venv .venv-lagotto
source .venv-lagotto/bin/activate

# 2. Install the prebuilt cp311-abi3 wheel and standard PyPI dependencies
pip install dist/lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl

# 3. Verify version, upstream lineage, and active Rust cp311-abi3 NEON backend
lagottosv --version
```

Expected `--version` output on macOS Apple Silicon:

```text
LagottoSV 0.2.0rc1
Derived from Sniffles2 v2.8.1
Upstream commit: 684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3
Native backend: Truffle Engine (Rust cp311-abi3, arm64 NEON, cpu=apple-m1)
```

LagottoSV installs only the `lagottosv` console script and `lagottosv` Python package (zero `sniffles` or `sniffles_native` files), allowing side-by-side coexistence and clean uninstall alongside upstream `sniffles==2.8.1`. Set `LAGOTTOSV_FORCE_PYTHON=1` at runtime to bypass `lagottosv._rust_core`. See [PACKAGING.md](PACKAGING.md) and [BUILD.md](BUILD.md).

## Run single-sample BAM, CRAM, SNF, and multi-sample structural variant calling

LagottoSV preserves all upstream Sniffles2 `v2.8.1` CLI flags (plus `--memory-budget` and opt-in `--bridge-decoy-splits`, which is off by default):

```zsh
# Single-sample BAM calling (zero-fork Rust data plane)
lagottosv -i sample.sorted.bam -v sample.vcf -t 8

# Single-sample BAM with reference FASTA, read names, and SNF candidate archive
lagottosv -i sample.sorted.bam -v sample.vcf --snf sample.snf --reference ref.fa --output-rnames -t 8

# CRAM calling (requires matching reference FASTA)
lagottosv -i sample.cram -v sample.vcf --snf sample.snf --reference ref.fa -t 8

# Multi-sample calling combining Sniffles2 v2.8.1 and/or LagottoSV .snf files
lagottosv -i sample1.snf sample2.snf -v cohort.vcf --reference ref.fa -t 8

# Force pure-Python fallback at runtime
LAGOTTOSV_FORCE_PYTHON=1 lagottosv -i sample.sorted.bam -v sample.vcf -t 4
```

## Bound peak physical memory with --memory-budget while keeping high throughput

Pass `--memory-budget <SIZE>` (accepting IEC/SI suffixes such as `1G`, `2G`, `1500M`, or `2GiB`) to cap total memory without altering variant calls. LagottoSV estimates memory from BAM/CRAM header lengths and index counts, caps concurrent workers to fit the budget, and redistributes freed CPU threads into intra-contig parallel BGZF decompression threads inside Rust:

```zsh
# Whole-mouse-genome calling capped under 2 GiB physical memory
lagottosv -i wgs.sorted.bam -v wgs.vcf --snf wgs.snf --reference ref.fa -t 15 --memory-budget 2G
```

## Architecture replaces Cython/HTSlib bindings and forked workers with a single Rust data plane

LagottoSV `0.2.0rc1` combines six engineering layers on top of Sniffles2 `v2.8.1`:

1. **Zero-`libhts` indexed BAM reader and parallel `libdeflate` (`crates/lagottosv-core/src/bam_reader.rs`):** Reads `.bam` + `.bai`/`.csi` directly via `noodles-bam`, `noodles-csi`, and statically linked `libdeflate` (`1.26.1`) with `4 MiB` buffered I/O, chunk coalescing, bounded `rayon` parallel BGZF inflation, `CG:B,I` long-CIGAR decoding, and signed `int64` `read_id` bounds guards.
2. **Compact Rust arenas, 2-bit/4-bit `SeqSlab`, and ARM64 NEON kernels (`store.rs`, `neon.rs`, `consensus.rs`):** Stores passing leads in `#[repr(C)]` `CompactLead` (`48` B) and `ReadMeta` (`32` B) arenas with CSR per-`svtype` bin indexes, packs insertion sequences into 16 MiB chunked 2-bit ACGT / 4-bit NT16 slabs, drops consumed slabs immediately after each SV type finishes, and runs explicit `core::arch::aarch64` NEON intrinsics for CIGAR walking, 4-bit sequence decoding, and insertion consensus outside the GIL.
3. **Sparse interval coverage and streaming reference masking (`coverage.rs`):** Replaces dense `1 bp` `uint16` per-contig arrays (`~364 MiB` on mouse `chr1`, `~475 MiB` on human `chr1`) with sorted `int32` interval arrays (`~8` bytes per passing read), exact `raw & 0xFFFF` wraparound with automatic `100 kb` tiled fallback above `65,535x` depth, `f64::round_ties_even()` SNF block rounding, and GIL-free `.fai`-guided uppercase-`'N'` FASTA scanning.
4. **0-ULP `U256` statistics and GIL-free `O(M)` cluster merge (`cluster_merge.rs`):** Matches CPython `statistics._float_sqrt_of_frac` to `0` ULP using exact integer arithmetic, runs two-stack `O(M)` cluster merging inside Rust, and synchronizes in-place `merge_inner` `INS` length updates back to `RustLeadStore` for exact `DUP` genotyping parity.
5. **Zero-`fork()` LPT thread pool and streaming SNF spill (`parallel.py`, `cli.py`):** Dispatches indexed BAM contigs longest-processing-time first on `ThreadPoolExecutor` (zero `os.fork()` calls), spills SNF candidates per task in bounded batches to temporary files, and assembles one `100 kb` SNF block at a time after freeing lead arenas. Any worker error closes and removes partial `.vcf`, `.vcf.gz`, `.tbi`, `.snf`, and temp spill files and exits with status `1`.
6. **Bidirectional SNF `S2_rc4` wire bridge (`snf.py`, `vcf.py`):** Preserves VCF `##source=Sniffles2_2.8.1`, `Sniffles2.` IDs, and contig-start `END >= POS`, writes SNF `config.build = "2.8.1"` (preventing false `reqc = True`) plus informational `"producer"` metadata, canonicalizes protocol-4 `STACK_GLOBAL` opcodes for the closed 7-class SNF contract to `sniffles.*`, and reads both `sniffles.*` and `lagottosv.*` blocks via a restricted `_SNFCompatUnpickler`.

## Scientific equivalence and qualification scope

LagottoSV targets exact scientific equivalence with Sniffles2 `v2.8.1` and frozen `LagottoSV 0.1.0rc3` under default settings (plus opt-in `--bridge-decoy-splits` parity). Prior `B7-final` and `0.1.0rc1` through `0.1.0rc3` audits verified exact `0`-diff VCF and SNF parity across regional, extreme-depth (`~10,000x`), whole-genome HiFi (`27,569` SVs), and 61-contig CLR (`53,050` SVs) datasets. Direct independent qualification benchmarks, memory receipts, and SHA-256 digests of the frozen `0.2.0rc1` wheel and sdist are published post-build in `RELEASE_QUALIFICATION.md` and `SNF_COMPATIBILITY_REPORT.md` alongside `dist/lagottosv-0.2.0rc1*` ([QUALIFICATION_POLICY.md](QUALIFICATION_POLICY.md)).

## Limitations and unsupported configurations

See [LIMITATIONS.md](LIMITATIONS.md) and [ABI_CONTRACT.md](ABI_CONTRACT.md) for full details covering macOS `arm64` platform scope, untested hardware/OS/Python combinations (`M1` through `M4`, `macOS 11` to `15`, `Python 3.11` to `3.13`, Linux, x86-64), storage-tier I/O ceilings, per-contig worker granularity, the `INT32_MAX` (`2.147 Gb`) contig fallback, CRAM reference caching, legacy SNF pickle trust boundaries, and exact `Sniffles2 v2.8.1` parity scope.

## Citation and licensing

LagottoSV is released under the [MIT License](LICENSE), preserving the original Sniffles2 copyright notices (`2021- Moritz Smolka`, `2023- Hermann Romanek`) alongside `2026 LagottoSV Contributors`. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md), [AUTHORS.md](AUTHORS.md), and [CITATION.cff](CITATION.cff).

If you use LagottoSV in published scientific work, cite LagottoSV (`0.2.0rc1`) and the upstream Sniffles2 publications:

- Smolka, M., Paulin, L. F., Grochowski, C. M., et al. Detection of mosaic and population-level structural variants with Sniffles2. *Nature Biotechnology* **42**, 1571-1580 (2024). `https://doi.org/10.1038/s41587-023-02024-y`
- Sedlazeck, F. J., Rescheneder, P., Smolka, M., et al. Accurate detection of complex structural variations using single-molecule sequencing. *Nature Methods* **15**, 461-468 (2018). `https://doi.org/10.1038/s41592-018-0001-7`

LagottoSV is an independent derivative and is not endorsed by or affiliated with the Sniffles2 authors.
