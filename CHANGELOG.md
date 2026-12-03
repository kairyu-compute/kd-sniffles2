# Release history traces LagottoSV 0.2.0rc1 from upstream Sniffles2 v2.8.1

This changelog tracks every milestone from immutable upstream Sniffles2 `v2.8.1` (`684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3`) through frozen `B7-final` (`a501f259d37d1b1e79ba65fc6e015c80a52d746a`), `LagottoSV 0.1.0rc1` (`v0.1.0rc1`), `LagottoSV 0.1.0rc2` (`v0.1.0rc2`), `LagottoSV 0.1.0rc3` (`v0.1.0rc3`), and `LagottoSV 0.2.0rc1` (`v0.2.0rc1`).

## 0.2.0rc1 (Portable cp311-abi3 Rust Data Plane, Zero HTSlib Coupling, Zero-Fork BAM Workers, and Bounded-Memory SNF Spill, 2026-11-28 UTC)

- **Branch / Tag:** `release/lagottosv-0.2.0rc1` (`v0.2.0rc1`), branched cleanly from frozen `v0.1.0rc3` (`6935954f916c317f3d6b4026a8446b7536ac91d3`).
- **Single portable `cp311-abi3` Rust extension (`lagottosv._rust_core`):**
  - Replaced all three Cython/C extensions (`_prefilter.pyx`, `_lead_extract.pyx`, `_consensus.pyx`, `_neon_kernels.h`) and `setup.py` with one Rust crate (`crates/lagottosv-core`, PyO3 `abi3-py311`, `maturin`), building `lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl` targeting `-C target-cpu=apple-m1`.
  - Eliminated all `libhts` and `pysam` C-struct ABI coupling: `_rust_core.abi3.so` links strictly `/usr/lib/libiconv.2.dylib` and `/usr/lib/libSystem.B.dylib`, allowing stock PyPI `pysam>=0.22.0` wheels to work out of the box across Python `3.11` through `3.14` with zero Homebrew `htslib` build requirements.
  - Audited all 57 transitive third-party crates locked in `Cargo.lock` (`0` GPL/LGPL/AGPL/SSPL/BSL dependencies; 100% permissive MIT / Apache-2.0 / Zlib / Unicode-3.0 / Unlicense).
- **Rust indexed BAM reader, NEON kernels, compact arenas, and 2-bit/4-bit `SeqSlab`:**
  - Implemented zero-copy BGZF + `.bai`/`.csi` indexed BAM reading (`noodles-bam`, `noodles-csi`, statically linked `libdeflater` `1.26.1`) with `4 MiB` buffered I/O, chunk coalescing, bounded `rayon` parallel BGZF inflate, `CG:B,I` long-CIGAR decoding, and signed `int64` `read_id` bounds guards.
  - Ported explicit `core::arch::aarch64` NEON kernels (`validate_acgt_u8`, `count_ident_u8`, `decode_seq_slice_append`, `cigar_scan_fast`), `U256` 0-ULP `float_sqrt_of_frac`, `RustCoverage` (`O(N)` two-pointer max-depth detection, `100 kb` tiled overflow fallback, `f64::round_ties_even()` SNF coverages), GIL-free `.fai` uppercase-`'N'` reference scanner, and `O(M)` two-stack cluster merge into Rust.
  - Stored passing leads in fixed-width `#[repr(C)]` `CompactLead` (`48` B) and `ReadMeta` (`32` B) arenas with CSR per-`svtype` bin indexes, 16 MiB paged 2-bit ACGT / 4-bit NT16 insertion sequence slabs (`SeqSlab`), phased `drop_ins_sequences()` / `drop_svtype()` / `drop_all_leads()` release, and in-place `update_ins_cluster_svlens()` sync preserving upstream `merge_inner` `DUP` genotyping parity.
- **Zero-`fork()` BAM concurrency and bounded-memory streaming SNF assembly:**
  - Switched indexed BAM multi-worker execution to `concurrent.futures.ThreadPoolExecutor` (zero `os.fork()` calls), releasing the GIL across Rust I/O, extraction, coverage, clustering, and consensus while preserving deterministic `task.id` result ordering, `--memory-budget` concurrency caps, and fatal exit `1` + partial-output cleanup.
  - Added bounded streaming SNF candidate spilling during `CallTask.execute` so high-depth contigs with `--output-rnames --snf` write candidate batches to per-task temporary spill files and assemble one `100 kb` SNF block at a time after freeing lead arenas, holding peak memory well below `1.0 GiB` on `NC_000067.7` (`chr1`, `1.07M` reads, `622k` SNF candidates).

## 0.1.0rc3 (Int64 Read-ID Bounds, Fatal Worker Error Handling, VCF END Invariant, and Opt-In Decoy-Split Bridging, 2026-11-28 UTC)

- **Branch / Tag:** `release/lagottosv-0.1.0rc3` (`v0.1.0rc3`, commit `6935954f916c317f3d6b4026a8446b7536ac91d3`), branched cleanly from frozen `v0.1.0rc2` (`3bc1f1cfd45ec1ed096939b2eebe8080ceb363cd`).
- **Base-10 `task_read_id_offset_mult` and signed `int64` read-ID guard:** Replaced natural-log scaling (which overflowed signed 64-bit integers above `24.15M` mapped reads) with base-10 scaling `10 ** max(9, len(str(int(total_mapped))))` plus explicit `INT64_MAX` headroom guards.
- **Fatal worker error and incomplete-task exit handling:** Closed and unlinked partial `.vcf`, `.vcf.gz`, `.tbi`, `.snf`, and `.tmp_*.snf` outputs on any worker `ErrorResult` or uncompleted task and exited with status `1`.
- **Contig-start VCF `END >= POS` invariant:** Enforced `end >= pos` for non-BND records in `vcf.py`, preventing invalid `POS=1, INFO/END=0` outputs on contig-start insertions.
- **Opt-in `--bridge-decoy-splits` (default `False`):** Added decoy-split bridging gated by `min(seg_i0.mapq, seg_i1.mapq) >= mapq` and per-read deduplication with exact native-vs-Python parity.

## 0.1.0rc2 (Fail-Closed ABI Contract, Portable Apple Silicon Default, and Sanitized Frozen Release, 2026-11-28 UTC)

- **Branch / Tag:** `release/lagottosv-0.1.0rc2` (`v0.1.0rc2`, commit `3bc1f1cfd45ec1ed096939b2eebe8080ceb363cd`), branched cleanly from `v0.1.0rc1`. Adopted build-freeze-before-qualification ([QUALIFICATION_POLICY.md](QUALIFICATION_POLICY.md)).
- **Fail-closed HTSlib and struct ABI contract:** Hardened import-time `dladdr` checks across four HTSlib symbols and compile-time `pysam` struct stamps.
- **Portable Apple Silicon ISA default and binary path sanitization:** Switched default target to `-mcpu=apple-m1` and added path-prefix remapping and repository sanitization.

## 0.1.0rc1 (LagottoSV Identity, Single-Package Layout, SNF Bridge, and Safety Hardening, 2026-11-28 UTC)

- **Branch / Tag:** `release/lagottosv-0.1.0rc1` (`v0.1.0rc1`, commit `bbd20453e2ee239dc7c2475ae0e26eecbe262026`), branched from `B7-final` (`a501f25`).
- **Identity and single-package layout:** Cleared `lagottosv` with `0` collisions across 20 live queries ([NAMING_CLEARANCE.md](NAMING_CLEARANCE.md), [MIGRATION_AUDIT.md](MIGRATION_AUDIT.md)); introduced the standalone `lagottosv` CLI and bidirectional `S2_rc4` SNF protocol-4 bridge.

## B7-final through B0-baseline (Prior Sniffles2 Apple Silicon Optimization Series, 2026-11-27 UTC)

- **`B7-final` (`a501f259d37d1b1e79ba65fc6e015c80a52d746a`):** Combined Apple Silicon optimization baseline (`7.03x` matched `-t 8` and `10.39x` `-t 15 --memory-budget 2G` on internal NVMe `JF1` WGS; `25.88x` to `32.52x` regional speedups; `0`-diff parity across `27,569` `JF1` and `53,050` `NC/Nga` SVs).
- **`B0-baseline` (`684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3`):** Unmodified upstream Sniffles2 `v2.8.1` scientific reference.
