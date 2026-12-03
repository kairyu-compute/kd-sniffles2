# LagottoSV 0.2.0rc1 builds on Sniffles2, six Python runtime packages, and 57 permissive Rust crates

LagottoSV is distributed under the MIT License (`LICENSE`). It derives its core structural variant calling codebase from Sniffles2 `v2.8.1`, depends on six Python runtime packages, and compiles a portable `cp311-abi3` Rust extension (`crates/lagottosv-core`) linking 57 third-party crates under permissive open-source licenses (`0` GPL, LGPL, AGPL, SSPL, or BSL dependencies).

## Upstream derivative base

- **Sniffles2** (`v2.8.1`, commit `684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3`)
  - Copyright (c) 2021- Moritz Smolka; 2023- Hermann Romanek
  - License: MIT License
  - Source: `https://github.com/fritzsedlazeck/Sniffles`
  - Role: Upstream structural variant calling codebase from which `src/lagottosv/` is derived. The original MIT copyright notices are preserved verbatim in `LICENSE`.

## Python runtime and build dependencies

| Component | Tested version | License | Role in LagottoSV |
| :--- | :--- | :--- | :--- |
| pysam | `>=0.22.0` (tested `0.24.1`, stock PyPI or external HTSlib) | MIT | CRAM, SAM, FASTA, and VCF header I/O plus pure-Python fallback path |
| NumPy | `2.5.5` | BSD-3-Clause | Vectorized genotyping arrays and statistics |
| pyspoa / SPOA | `0.3.2` | MIT | SIMD partial-order alignment for long-read insertion consensus |
| edlib | `1.3.9.post1` | MIT | Edit-distance sequence alignment for tandem-repeat and population matching |
| psutil | `7.2.2` | BSD-3-Clause | Process memory telemetry for `--memory-budget` and memory accounting |
| maturin (build time) | `1.16.0` | MIT OR Apache-2.0 | PEP 517 build backend compiling `crates/lagottosv-core` into `cp311-abi3` wheels and sdists |

## Transitive Rust crates locked in Cargo.lock (57 crates, 100% permissive)

The compiled `lagottosv/_rust_core.abi3.so` binary statically links `libdeflate` (via `libdeflate-sys` / `libdeflater`, Apache-2.0) and pure-Rust crates for BGZF/BAM/BAI/CSI reading (`noodles`), bounded parallel inflate (`rayon`), and CPython Limited API bindings (`pyo3`). All 57 third-party crates locked in `Cargo.lock` carry permissive licenses:

| Crate | Locked version | SPDX License |
| :--- | :--- | :--- |
| `bit-vec` | `0.10.2` | `Apache-2.0 OR MIT` |
| `bitflags` | `2.13.2` | `MIT OR Apache-2.0` |
| `borsh` | `1.8.1` | `MIT OR Apache-2.0` |
| `borsh-derive` | `1.8.1` | `Apache-2.0` |
| `bstr` | `1.14.0` | `MIT OR Apache-2.0` |
| `bytes` | `1.12.2` | `MIT` |
| `cc` | `1.12.0` | `MIT OR Apache-2.0` |
| `cfg_aliases` | `0.2.2` | `MIT` |
| `crossbeam-channel` | `0.5.17` | `MIT OR Apache-2.0` |
| `crossbeam-deque` | `0.8.8` | `MIT OR Apache-2.0` |
| `crossbeam-epoch` | `0.9.21` | `MIT OR Apache-2.0` |
| `crossbeam-utils` | `0.8.23` | `MIT OR Apache-2.0` |
| `either` | `1.19.0` | `MIT OR Apache-2.0` |
| `equivalent` | `1.0.3` | `Apache-2.0 OR MIT` |
| `find-msvc-tools` | `0.1.16` | `MIT OR Apache-2.0` |
| `hashbrown` | `0.17.2` | `MIT OR Apache-2.0` |
| `heck` | `0.5.0` | `MIT OR Apache-2.0` |
| `indexmap` | `2.14.2` | `Apache-2.0 OR MIT` |
| `lexical-core` | `1.0.6` | `MIT/Apache-2.0` |
| `lexical-parse-float` | `1.0.6` | `MIT/Apache-2.0` |
| `lexical-parse-integer` | `1.0.6` | `MIT/Apache-2.0` |
| `lexical-util` | `1.0.7` | `MIT/Apache-2.0` |
| `lexical-write-float` | `1.0.6` | `MIT/Apache-2.0` |
| `lexical-write-integer` | `1.0.6` | `MIT/Apache-2.0` |
| `libc` | `0.2.191` | `MIT OR Apache-2.0` |
| `libdeflate-sys` | `1.26.1` | `Apache-2.0` |
| `libdeflater` | `1.26.1` | `Apache-2.0` |
| `memchr` | `2.8.3` | `Unlicense OR MIT` |
| `noodles-bam` | `0.99.0` | `MIT` |
| `noodles-bgzf` | `0.53.0` | `MIT` |
| `noodles-core` | `0.21.0` | `MIT` |
| `noodles-csi` | `0.63.0` | `MIT` |
| `noodles-sam` | `0.94.0` | `MIT` |
| `once_cell` | `1.21.4` | `MIT OR Apache-2.0` |
| `portable-atomic` | `1.15.0` | `Apache-2.0 OR MIT` |
| `proc-macro-crate` | `3.5.0` | `MIT OR Apache-2.0` |
| `proc-macro2` | `1.0.107` | `MIT OR Apache-2.0` |
| `pyo3` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-build-config` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-ffi` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-macros` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-macros-backend` | `0.30.1` | `MIT OR Apache-2.0` |
| `quote` | `1.0.47` | `MIT OR Apache-2.0` |
| `rayon` | `1.12.0` | `MIT OR Apache-2.0` |
| `rayon-core` | `1.13.0` | `MIT OR Apache-2.0` |
| `serde` | `1.0.229` | `MIT OR Apache-2.0` |
| `serde_core` | `1.0.229` | `MIT OR Apache-2.0` |
| `serde_derive` | `1.0.229` | `MIT OR Apache-2.0` |
| `shlex` | `2.0.1` | `MIT OR Apache-2.0` |
| `syn` | `3.0.10` | `MIT OR Apache-2.0` |
| `target-lexicon` | `0.13.6` | `Apache-2.0 WITH LLVM-exception` |
| `toml_datetime` | `1.1.3+spec-1.1.0` | `MIT OR Apache-2.0` |
| `toml_edit` | `0.25.21+spec-1.1.0` | `MIT OR Apache-2.0` |
| `toml_parser` | `1.1.7+spec-1.1.0` | `MIT OR Apache-2.0` |
| `unicode-ident` | `1.0.27` | `(MIT OR Apache-2.0) AND Unicode-3.0` |
| `winnow` | `1.0.5` | `MIT` |
| `zlib-rs` | `0.6.9` | `Zlib` |

## Non-endorsement notice

LagottoSV is an independent derivative project. Reference to Sniffles2 or any third-party library indicates technical lineage or software dependency only and does not imply endorsement, sponsorship, or affiliation by any upstream author or institution.
