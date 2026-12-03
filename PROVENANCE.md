# LagottoSV 0.2.0rc1 derives from Sniffles2 v2.8.1 with a portable Rust data plane and exact VCF/SNF parity

LagottoSV (`0.2.0rc1`) is an independent macOS Apple Silicon (`arm64`) structural variant caller derived from upstream Sniffles2 `v2.8.1`. It replaces the `0.1.0rc*` Cython/HTSlib extensions with one portable `cp311-abi3` Rust extension (`lagottosv._rust_core`), eliminating `libhts` ABI coupling and BAM-mode `fork()` processes while preserving exact structural variant calls, VCF wire headers, and bidirectional SNF `S2_rc4` compatibility with upstream Sniffles2 `v2.8.1` under default settings.

## Exact repository lineage anchors

| Artifact or branch | Repository or tag | Commit SHA | Role |
| :--- | :--- | :--- | :--- |
| Upstream baseline (`B0`) | `Sniffles2` tag `v2.8.1` | `684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3` | Unmodified Sniffles2 `v2.8.1` scientific reference |
| Apple Silicon engineering baseline (`B7-final`) | `B7-final` (`main`) | `a501f259d37d1b1e79ba65fc6e015c80a52d746a` | Frozen pre-rebrand Apple Silicon optimization baseline |
| Release candidate 1 (`0.1.0rc1`) | Tag `v0.1.0rc1` | `bbd20453e2ee239dc7c2475ae0e26eecbe262026` | Initial rebranded single-package `lagottosv` release candidate |
| Release candidate 2 (`0.1.0rc2`) | Tag `v0.1.0rc2` | `3bc1f1cfd45ec1ed096939b2eebe8080ceb363cd` | Fail-closed ABI contract, `-mcpu=apple-m1` default, sanitized frozen build |
| Release candidate 3 (`0.1.0rc3`) | Tag `v0.1.0rc3` | `6935954f916c317f3d6b4026a8446b7536ac91d3` | Base-10 `read_id` int64 fix, fatal worker errors, contig-start `END >= POS`, opt-in `--bridge-decoy-splits` |
| Release candidate `0.2.0rc1` | Branch `release/lagottosv-0.2.0rc1`, tag `v0.2.0rc1` | Branched from `v0.1.0rc3` | Portable `cp311-abi3` Rust data plane, zero `libhts` linkage, zero-`fork()` BAM workers, compact Rust arena + streaming SNF spill |

## What changed relative to upstream Sniffles2 v2.8.1

1. **Portable `cp311-abi3` Rust data plane (`lagottosv._rust_core`, internal codename Truffle Engine)**: One Rust extension (`crates/lagottosv-core`, built with PyO3 `abi3-py311` and `maturin`) replaces all three Cython extensions and `setup.py`. It reads indexed BAM/BAI/CSI files via `noodles-bam`, `noodles-csi`, and statically linked `libdeflate` with bounded `rayon` parallel BGZF decompression and `4 MiB` buffered disk reads, eliminating `libhts` and `pysam` C-struct ABI coupling so stock PyPI `pysam` wheels work directly across CPython `3.11` through `3.14`.
2. **Compact Rust arena storage, 2-bit/4-bit sequence slabs, and NEON kernels**: Passing reads and candidate leads live in Rust `#[repr(C)]` `CompactLead` (`48` B) and `ReadMeta` (`32` B) arenas instead of per-lead Python objects, with 16 MiB chunked 2-bit ACGT / 4-bit NT16 insertion sequence slabs (`SeqSlab`), CSR per-`svtype` bin indexes, explicit `core::arch::aarch64` NEON kernels for CIGAR walking, 4-bit sequence decoding, and insertion consensus, 0-ULP `U256` `float_sqrt_of_frac`, and GIL-free `O(M)` two-stack cluster merging.
3. **Sparse coverage and streaming reference masking (`RustCoverage` + `scan_fasta_n_runs_native`)**: Dense `uint16` per-contig arrays (`~364 MiB` on mouse `chr1`, `~475 MiB` on human `chr1`) are replaced by compact `int32` interval arrays (`~8` bytes per passing read) with modular `uint16` wraparound (`raw & 0xFFFF`), tiled `100 kb` exact overflow fallback above `65,535x`, `f64::round_ties_even()` SNF block rounding, and GIL-free `.fai`-guided streaming FASTA uppercase-`'N'` scanning. Contigs longer than `2,147,483,647 bp` (`INT32_MAX`) automatically fall back to dense `uint16` arrays and pure-Python extraction.
4. **Zero-`fork()` multithreaded BAM scheduling, streaming SNF spill, and `--memory-budget`**: Multi-contig BAM calling dispatches LPT-ordered `CallTask` jobs across a `ThreadPoolExecutor` (zero `os.fork()` calls), releasing the GIL across BGZF inflate, lead extraction, coverage indexing, cluster merging, and consensus. Per-`svtype` SNF candidates spill in bounded chunks to per-task temp files and assemble one `100 kb` block at a time after releasing lead arenas, keeping peak RAM bounded even with `--output-rnames --snf` on dense contigs. Worker errors close and remove partial outputs and exit with status `1`.
5. **Independent namespace and bidirectional SNF `S2_rc4` bridge**: Python modules live under `lagottosv`, the CLI executable is `lagottosv` (no `sniffles` binary is installed), and `snf.py` canonicalizes protocol-4 pickle `STACK_GLOBAL` opcodes for the 7 SNF data classes (`SVCall`, `SVCallBNDInfo`, `ForwardDifferenceWelford`, `SVCallPostprocessingInfo`, `Region`, `PopulationVariant`, `PopulationInfo`) to `sniffles.*` on write while reading both `sniffles.*` and `lagottosv.*` via a restricted `_SNFCompatUnpickler`.

## What remained unchanged from Sniffles2 v2.8.1

- **Variant calling science**: Under default settings, all lead extraction rules, clustering, genotyping, phase assignment, mosaic filtering, tandem-repeat handling, and multi-sample combine semantics match Sniffles2 `v2.8.1` (and `0.1.0rc3`, including opt-in `--bridge-decoy-splits` and contig-start `END >= POS`).
- **VCF wire compatibility**: Output VCF headers keep `##source=Sniffles2_2.8.1` and record IDs keep the `Sniffles2.` prefix so existing downstream parsers and benchmarking pipelines work without modification.
- **SNF `S2_rc4` wire compatibility**: SNF headers retain `config.version = "Sniffles2"`, `config.build = "2.8.1"` (preventing false `reqc = True` in upstream readers), and `snf_format_version = "S2_rc4"`, adding only an informational top-level `"producer"` JSON object identifying `LagottoSV 0.2.0rc1`.

## Independence and non-endorsement

LagottoSV is an independent derivative distributed under the MIT License. It does not claim affiliation with, approval by, or official maintenance from the Sniffles2 authors or Baylor College of Medicine.
