# LagottoSV freezes release artifacts before running independent qualification

LagottoSV follows a strict build-freeze-before-qualification policy so that every cryptographic digest, benchmark table, sanitizer receipt, and compatibility report refers to the exact final distribution archives without post-qualification edits or rebuilds.

## Why post-build qualification reports sit alongside frozen archives

A release qualification report records the exact SHA-256 checksums of the final `.whl` and `.tar.gz` artifacts. Including that report inside the `.tar.gz` archive creates a circular dependency: editing the report to insert final SHA-256 digests would alter the archive and invalidate the digests it certifies.

Therefore, for `LagottoSV 0.1.0rc2` and subsequent releases:

1. **Freeze phase:** All Python sources, Rust crate sources (`Cargo.toml`, `Cargo.lock`, `crates/`), packaging manifests, legal notices, visual assets, and static documentation inside the repository are finalized, sanitized of local filesystem paths, committed cleanly on the release branch, tagged (for example `v0.2.0rc1`), and built once into `dist/lagottosv-<version>.tar.gz` and `dist/lagottosv-<version>-*.whl`.
2. **Qualification phase:** Independent auditors verify those exact frozen artifacts across packaging, clean system-only linkage, same-environment coexistence and uninstall, scientific parity against `B0` upstream Sniffles2 `v2.8.1` and frozen prior release baselines, bidirectional `3x3` SNF interchange, Rust safety and zero-`fork()` concurrency tests, portable Apple Silicon wheel compatibility, and whole-genome HiFi and CLR benchmarks.
3. **Publication phase:** Post-build qualification documents (`RELEASE_QUALIFICATION.md`, `SNF_COMPATIBILITY_REPORT.md`, and checksum manifests) are published alongside the frozen archives rather than packed inside the frozen source tarball.

## Qualification gates required before sign-off

Every release candidate must pass all qualification gates with zero blocking defects:

1. Archive manifest, clean binary path sanitization, permissive third-party crate licenses, system-only Mach-O linkage (`otool -L`), and zero legacy `sniffles` or `sniffles_native` namespace overlap.
2. Same-environment coexistence and clean uninstall alongside upstream `sniffles==2.8.1`, plus stock PyPI `pysam` wheel compatibility.
3. Clean pure-Python fallback (`LAGOTTOSV_FORCE_PYTHON=1`) and verified `lagottosv._rust_core` struct layout metadata.
4. Reproducible `maturin` wheel (`cp311-abi3-macosx_11_0_arm64`) and sdist builds with locked `Cargo.lock`.
5. Automated Rust core unit, migration, identity, read-prefilter, and thread-safety pytest suites.
6. Exact VCF and SNF parity against upstream Sniffles2 `v2.8.1` and frozen `0.1.0rc3` across regional, extreme-depth (`~10,000x`), whole-genome HiFi, and multi-contig PacBio CLR workloads (plus opt-in `--bridge-decoy-splits` parity).
7. Complete `3x3` bidirectional SNF combine matrix across upstream, prior baseline, and release candidate with zero leaked `lagottosv.*` pickle globals and `reqc == False`.
8. Zero-`fork()` BAM worker verification (`ThreadPoolExecutor`), fatal worker exit `1` and partial-output cleanup checks, and live memory-ceiling verification (`< 1.0 GiB` RSS on high-depth `C02 chr1`).
9. Uninstrumented `N=3` performance and memory verification plus repeated concurrency stability runs.
