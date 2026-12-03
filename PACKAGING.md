# LagottoSV packages one portable cp311-abi3 Apple Silicon wheel with zero HTSlib linkage

LagottoSV `0.2.0rc1` builds as a single self-contained Python distribution (`lagottosv`) bundling one Rust extension (`lagottosv/_rust_core.abi3.so`, internal codename Truffle Engine). It installs one console script (`lagottosv`) and zero `sniffles` or `sniffles_native` namespaces.

## Supported platforms, binary wheel scope, and untested environments

| Distribution artifact | Supported target | Empirical verification scope |
| :--- | :--- | :--- |
| Prebuilt binary wheel (`lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl`) | CPython `>=3.11` (`cp311-abi3`), macOS `11.0+` (`arm64`), any stock PyPI `pysam>=0.22.0`; compiled with `-C target-cpu=apple-m1` (portable Apple Silicon ISA baseline across M1 through M5) | Empirically tested only on Apple M5 Pro running macOS `27.2` and CPython `3.14.7` |
| Source distribution (`lagottosv-0.2.0rc1.tar.gz`) | macOS Apple Silicon (`arm64`) with Python `>=3.11`, Rust toolchain (`cargo` + `maturin`), and Apple Clang | Empirically tested on Apple M5 Pro, macOS `27.2`, CPython `3.14.7` |
| Untested platforms | Apple M1 through M4 hardware, macOS 11 to 15, Python 3.11 to 3.13, Linux, and x86-64 | Not built or tested in `0.2.0rc1` |

## Why stock PyPI pysam works directly without compiling HTSlib

In `0.1.0rc1` through `0.1.0rc3`, Cython extensions dereferenced `pysam` and `HTSlib` C structs directly, so `pysam` had to be compiled from source against one shared Homebrew `libhts.3.dylib`. In `0.2.0rc1`, `lagottosv._rust_core` implements indexed BAM reading (`noodles-bam` + `noodles-csi` + statically linked `libdeflate`), CIGAR/SA lead extraction, sparse coverage, cluster merge, and NEON consensus entirely inside Rust. Because no `HTSlib` or `pysam` C pointers cross the boundary, standard `pip install` works directly with stock PyPI `pysam` wheels (still used for CRAM, SAM, and VCF/FASTA header I/O).

## Clean local build and install procedure (macOS arm64)

### 1. Install from a prebuilt wheel (no Rust or Homebrew HTSlib required)

```zsh
python3 -m venv .venv-lagotto
source .venv-lagotto/bin/activate
pip install dist/lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl
lagottosv --version
```

### 2. Build wheel and sdist from source

Prerequisites: Apple Command Line Tools (`xcode-select --install`), Rust stable toolchain (`rustc`/`cargo`), and Python `>=3.11`.

```zsh
ROOT="$(pwd)"
python3 -m venv .venv-lagotto
source .venv-lagotto/bin/activate
pip install --upgrade pip maturin

export MACOSX_DEPLOYMENT_TARGET=11.0
export RUSTFLAGS="-C target-cpu=apple-m1 --remap-path-prefix=$ROOT=/src --remap-path-prefix=$HOME=/builder"
export CFLAGS="-ffile-prefix-map=$ROOT=/src -ffile-prefix-map=$HOME=/builder"

maturin build --release --interpreter "$(which python)" --out dist
maturin sdist --out dist
pip install --force-reinstall dist/lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl
lagottosv --version
```

## Runtime and build environment variables

| Variable | Phase | Effect |
| :--- | :--- | :--- |
| `MACOSX_DEPLOYMENT_TARGET` | Build | Sets minimum macOS deployment target (`11.0` for portable Apple Silicon wheel tag `macosx_11_0_arm64`) |
| `RUSTFLAGS` / `CFLAGS` | Build | Controls target CPU (`-C target-cpu=apple-m1` default) and path prefix remapping so zero build-host paths enter the Mach-O binary |
| `LAGOTTOSV_FORCE_PYTHON=1` | Runtime | Bypasses `lagottosv._rust_core` at runtime and runs the pure-Python calling path |
| `LAGOTTOSV_PURE_PYTHON=1` | Runtime | Alias for `LAGOTTOSV_FORCE_PYTHON=1` |

## Wheel and sdist contents checklist

A valid `0.2.0rc1` macOS `arm64` release satisfies all six checks:

1. Wheel contains `lagottosv/_rust_core.abi3.so` compiled for `arm64` with `cp311-abi3`, linking only `/usr/lib/libiconv.2.dylib` and `/usr/lib/libSystem.B.dylib`, with zero `libhts`, `/opt/homebrew`, or build-host paths in Mach-O strings.
2. Wheel contains zero files under `sniffles/`, `sniffles_native/`, `bin/sniffles`, `assets/`, or legacy `.pyx`/`.c`/`.h` sources.
3. Source tarball (`lagottosv-0.2.0rc1.tar.gz`) contains `pyproject.toml`, `Cargo.toml`, `Cargo.lock`, `crates/lagottosv-core/`, `src/lagottosv/`, `tests/`, `assets/`, and static docs, and excludes `dist/`, `target/`, `RELEASE_QUALIFICATION.md`, and `SNF_COMPATIBILITY_REPORT.md`.
4. `lagottosv --version` reports `Truffle Engine (Rust cp311-abi3, arm64 NEON, cpu=apple-m1)`.
5. `LAGOTTOSV_FORCE_PYTHON=1 lagottosv --version` reports `pure-Python fallback (forced via LAGOTTOSV_FORCE_PYTHON=1)`.
6. Post-build qualification digests are published alongside the frozen archives rather than embedded inside the sdist (see [QUALIFICATION_POLICY.md](QUALIFICATION_POLICY.md)).

## Release distribution status

`lagottosv 0.2.0rc1` is prepared as local release-candidate artifacts (`dist/lagottosv-0.2.0rc1.tar.gz` and `dist/lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl`). No public upload to PyPI, Bioconda, or external package registries has been performed.
