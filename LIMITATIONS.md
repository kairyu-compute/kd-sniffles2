# LagottoSV preserves Sniffles2 v2.8.1 semantics and documents hardware, format, and scope boundaries

Every optimization in LagottoSV (`0.2.0rc1`, derived from `Sniffles2 v2.8.1` commit `684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3`) preserves exact `v2.8.1` VCF and bidirectional `S2_rc4` SNF equivalence under default settings, while hardware physics, Sniffles2's per-contig algorithm, and file-format boundaries impose clear limits. This document states each limit once, plainly.

## Supported platform and testing boundaries

- **Prebuilt binary wheel (`lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl`):** Requires CPython `>=3.11` (`cp311-abi3`), macOS `11.0+` (`arm64`), and any stock PyPI `pysam>=0.22.0`. Compiled with `-C target-cpu=apple-m1` (portable Apple Silicon ISA baseline across M1 through M5), empirically tested only on Apple M5 Pro running macOS `27.2` and CPython `3.14.7`.
- **Source distribution (`lagottosv-0.2.0rc1.tar.gz`):** Targets macOS Apple Silicon (`arm64`) with Python `>=3.11`, Rust (`cargo`), `maturin`, and Apple Clang.
- **Untested configurations:** Apple M1 through M4 hardware, macOS 11 to 15, Python 3.11 to 3.13, Linux, and x86-64 are not built or tested in `0.2.0rc1`.
- **CRAM and non-indexed input path:** Indexed BAM files (`.bam` with `.bai` or `.csi`) run on the zero-`fork()` Rust data plane (`lagottosv._rust_core`). CRAM files, SAM files, unindexed BAMs, multi-sample `.snf` combine mode, and `--genotype-vcf` mode use `pysam` (with pure-Python extraction for CRAM/SAM and the existing multi-process scheduler where `pysam` requires process isolation).

## Exact Sniffles2 v2.8.1 parity intentionally preserves upstream quirks

Because LagottoSV enforces exact scientific parity with immutable upstream tag `v2.8.1`, it does not alter upstream calling thresholds or backport later upstream formatting commits:

1. **Post-`v2.8.1` upstream formatting changes are excluded:** Upstream changes after `v2.8.1` (such as IUPAC breakend ALT cleanup or `INFO/COVERAGE` `None` formatting) are omitted so LagottoSV matches `v2.8.1` byte-for-byte.
2. **`--output-rnames` list ordering varies with `PYTHONHASHSEED`:** Upstream `sv.py` builds read-name lists from a Python `set`; read-name multisets are identical across runs while list order follows hash randomization.
3. **BAM-versus-CRAM `.snf` header offset:** Because `bam_in.mapped` returns `0` for CRAM files, `config.task_read_id_offset_mult` uses base-10 scaling floored at `10**9` (`10 ** max(9, len(str(int(total_mapped))))`) on indexed BAMs and `10**9` on CRAM, keeping per-task `read_id` values inside signed `int64` bounds even above `24.15M` mapped reads.

## Storage bandwidth caps whole-genome wall time on rotational HDDs and external USB SSDs

Once whole-mouse-genome CPU time drops by an order of magnitude, wall time is governed by storage read throughput:

- On rotational USB HDDs (`55` to `70 MiB/s`), unconstrained high worker counts create seek contention; passing `--memory-budget 2G` limits active disk readers and improves throughput, but remains disk-bound.
- On external USB SSDs (`~220 MiB/s`), multiple workers saturate the USB bridge while leaving CPU cores mostly idle.
- Achieving full multi-fold whole-genome and regional wall-time speedups requires placing BAM/CRAM inputs on internal Apple NVMe SSD or fast high-bandwidth storage.

## Single-chromosome runs scale through intra-contig BGZF decompression threads

Sniffles2 `v2.8.1` executes one `CallTask` per chromosome (`task_count_multiplier = 0`). Splitting a single chromosome across multiple `CallTask` workers alters SV genotypes, drops PASS calls, and corrupts SNF `contig_coverages`, so LagottoSV keeps exact per-contig task boundaries and scales single-contig BAMs through bounded `rayon` parallel BGZF decompression threads (`libdeflate`) inside Rust.

## Per-contig int32 coordinate ceiling triggers automatic dense fallback above 2.147 Gb

`RustCoverage`, `CompactLead`, and `HapRefStore` store genomic coordinates as signed 32-bit integers (`INT32_MAX = 2,147,483,647 bp`), well above mouse (`195 Mb`), human (`249 Mb`), and BAM `.bai` (`512 Mb`) limits. Contigs exceeding `2,147,483,647 bp` (for example giant-genome `.csi` contigs) automatically fall back to dense `uint16` coverage arrays and pure-Python extraction.

## CRAM reference caching, memory model, and legacy SNF pickle trust boundary

1. **Per-worker CRAM reference slice cache:** CRAM mode delegates alignment decoding to `pysam`/`htslib`, where each worker retains `~300 MiB` of CRAM reference slice buffers and CRAM `rANS`/`lzma` codecs are not accelerated by `libdeflate`. Pass `--memory-budget` on `16 GiB` Macs running multi-contig CRAM WGS.
2. **Memory model estimates from index metadata:** `estimate_memory_model()` uses BAM/CRAM header lengths and index mapped counts without scanning CIGAR strings, so it is conservative on sparse enrichment BAMs and enforces a hard `1`-worker floor (never dropping reads or altering thresholds).
3. **Legacy SNF pickle trust model:** Upstream `S2_rc4` `.snf` files embed gzipped Python pickles. Although `_SNFCompatUnpickler` restricts class resolution strictly to the closed 7-class SNF contract plus safe built-in/NumPy primitives, load `.snf` files only from trusted pipelines.
4. **Untested extreme modes:** Non-standard string `HP:Z` tags (outside SAM-standard `HP:i`), cohorts exceeding `100` `.snf` files, `>100x` `--mosaic` calling, and `--dev-locasm-do` were not benchmarked beyond unit, integration, and `2`-sample `3x3` SNF suites.
