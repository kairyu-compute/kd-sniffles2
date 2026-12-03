# LagottoSV 0.2.0rc1 uses a portable cp311-abi3 Rust extension with zero HTSlib ABI coupling

`lagottosv._rust_core` (exposed through `lagottosv._native`, internal codename Truffle Engine) is a standalone Rust extension compiled with PyO3 `abi3-py311` (`cp311-abi3`) and static `libdeflate`. It does not link `libhts`, does not include `htslib` headers, and does not dereference `pysam` Cython extension structs. Any stock PyPI `pysam>=0.22.0` works directly with the prebuilt wheel across CPython `3.11` through `3.14` without compiling `pysam` from source.

## Supported ABI matrix for LagottoSV 0.2.0rc1

| Artifact or execution mode | Required Python | Required OS and CPU | Required `pysam` | Empirical test coverage |
| :--- | :--- | :--- | :--- | :--- |
| Prebuilt binary wheel (`lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl`) | CPython `>=3.11` (`cp311-abi3`) | macOS `11.0+` (`arm64`), compiled with `-C target-cpu=apple-m1` | Any stock PyPI `pysam>=0.22.0` (bundled or external `htslib`) | Verified on Apple M5 Pro, macOS `27.2`, Python `3.14.7`; M1 through M4, macOS 11 to 15, and Python 3.11 to 3.13 untested |
| Source distribution (`lagottosv-0.2.0rc1.tar.gz`) | Python `>=3.11` | macOS Apple Silicon (`arm64`) with Rust toolchain (`cargo` + `maturin`) | Any `pysam>=0.22.0` | Verified on Apple M5 Pro, macOS `27.2`, Python `3.14.7` |
| Pure-Python fallback (`LAGOTTOSV_FORCE_PYTHON=1` or `LAGOTTOSV_PURE_PYTHON=1`) | Python `>=3.11` | macOS `arm64` (portable Python path) | Any `pysam>=0.22.0` | Verified on Apple M5 Pro, macOS `27.2`, Python `3.14.7`; Linux and x86-64 untested |

## Dynamic library linkage contract

The compiled Mach-O extension `lagottosv/_rust_core.abi3.so` links strictly macOS system libraries:

- `/usr/lib/libiconv.2.dylib`
- `/usr/lib/libSystem.B.dylib`

It contains zero references to `libhts`, `/opt/homebrew`, build-host home paths, or `pysam` private C symbols.

## Compile-time layout invariants inside the Rust core

`crates/lagottosv-core` verifies compact struct layouts at compile time and exposes them through `lagottosv._native.backend_info()` and `lagottosv._rust_core.backend_metadata()`:

| Invariant | Verified value | Purpose |
| :--- | :---: | :--- |
| `compact_lead_size` | `48` bytes | `#[repr(C)]` fixed-width `CompactLead` record in Rust arena |
| `read_meta_size` | `32` bytes | `#[repr(C)]` fixed-width per-read metadata record |
| `abi` | `"cp311-abi3"` | Stable CPython Limited API (`>=3.11`) wheel tag |
| `cpu_target` | `"apple-m1"` | Portable Apple Silicon ISA baseline across M1 through M5 |
| `neon` | `True` (on `aarch64`) | Explicit `core::arch::aarch64` NEON kernels for CIGAR walk, 4-bit sequence decode, and consensus |
| `htslib_linkage` | `"none"` | Confirms zero dynamic or static `libhts` dependency |

## Runtime compatibility helpers

`lagottosv._native.verify_abi_contract()` remains available as a lightweight compatibility entry point returning `abi_verified: True` when `_rust_core` loads and `compact_lead_size == 48` and `read_meta_size == 32`. Because no shared `libhts` pointers cross between `pysam` and Rust, single-HTSlib `dladdr` checks from `0.1.0rc3` are no longer required.

Setting `LAGOTTOSV_FORCE_PYTHON=1` bypasses `lagottosv._rust_core` completely and executes the pure-Python calling path using `pysam`.
