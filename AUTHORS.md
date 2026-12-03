# Upstream Sniffles2 authors created the structural variant caller; LagottoSV contributors maintain the Apple Silicon derivative

LagottoSV is an independent, MIT-licensed derivative of Sniffles2 `v2.8.1`. Credit for the structural variant calling algorithms, clustering heuristics, genotyping models, mosaic calling logic, and `S2_rc4` SNF format belongs to the original Sniffles2 authors.

## Upstream Sniffles2 authors

- **Moritz Smolka**: Creator and original author of Sniffles2 (`2021-`).
- **Hermann Romanek**: Sniffles2 maintainer (`2023-`).
- **Fritz J. Sedlazeck**: Sniffles and Sniffles2 project lead and senior author.
- **Sniffles2 contributors**: Contributors to the upstream repository at `https://github.com/fritzsedlazeck/Sniffles` through release `v2.8.1` (commit `684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3`).

## LagottoSV contributors

- **LagottoSV Contributors (`2026`)**: Portable `cp311-abi3` Rust and ARM64 NEON data plane (`lagottosv._rust_core`, internal codename Truffle Engine), zero-`fork()` multithreaded BAM scheduling, compact Rust lead and 2-bit/4-bit sequence slab storage, bounded streaming SNF assembly, sparse interval coverage and streaming reference N-run masking, `--memory-budget`, bidirectional SNF `S2_rc4` wire canonicalization, and differential qualification harness.

## Independence notice

LagottoSV is maintained independently under the MIT License. It is not affiliated with, endorsed by, or officially supported by the Sniffles2 authors or their institutions.
