# Build LagottoSV 0.2.0rc1 on macOS Apple Silicon with Rust and maturin

This guide explains how to build `LagottoSV 0.2.0rc1` (branch `release/lagottosv-0.2.0rc1`, tag `v0.2.0rc1`) from source into a portable `cp311-abi3` macOS `arm64` wheel and source distribution.

## Verify Apple Silicon host toolchain

Verified macOS `arm64` build toolchain (Apple M5 Pro, macOS `27.2`, CPython `3.14.7`; Apple M1 through M4, macOS 11 to 15, Python 3.11 to 3.13, Linux, and x86-64 are untested in `0.2.0rc1`):

| Component | Verified identity | Version |
| :--- | :--- | :--- |
| Rust toolchain | `rustc` / `cargo` (`aarch64-apple-darwin`) | `1.100.1` |
| Python build frontend | `maturin` | `1.16.0` |
| C compiler (for `libdeflate-sys`) | Apple Clang (`xcode-select --install`) | Apple Clang `21.0.0` |
| Base interpreter | Homebrew `python@3.14` (`arm64` Mach-O) | CPython `3.14.7` |

No Homebrew `htslib`, `cmake`, or `Cython` installation is required. `libdeflate-sys` compiles its C sources directly with Apple Clang and links statically into `lagottosv/_rust_core.abi3.so`.

## Build LagottoSV 0.2.0rc1 wheel, sdist, and clean virtual environment

Run from the `lagottosv/` repository root (`ROOT="$(pwd)"`):

```zsh
ROOT="$(pwd)"
VENV="$ROOT/.venv-lagotto"

# 1. Create a clean Python >=3.11 arm64 virtual environment
python3 -m venv "$VENV"
"$VENV/bin/pip" install --upgrade pip maturin pytest

# 2. Install standard PyPI runtime dependencies (stock pysam wheel works directly)
"$VENV/bin/pip" install "pysam>=0.22.0" numpy pyspoa edlib psutil

# 3. Build portable cp311-abi3 macosx_11_0_arm64 wheel with sanitized binary paths
export MACOSX_DEPLOYMENT_TARGET=11.0
export RUSTFLAGS="-C target-cpu=apple-m1 --remap-path-prefix=$ROOT=/src --remap-path-prefix=$HOME=/builder"
export CFLAGS="-ffile-prefix-map=$ROOT=/src -ffile-prefix-map=$HOME=/builder"
"$VENV/bin/maturin" build --release --interpreter "$VENV/bin/python" --out dist

# 4. Build source distribution (includes Cargo.toml, Cargo.lock, and crates/)
"$VENV/bin/maturin" sdist --out dist

# 5. Install the built wheel
"$VENV/bin/pip" install --force-reinstall --no-deps dist/lagottosv-0.2.0rc1-cp311-abi3-macosx_11_0_arm64.whl
```

Build-time and runtime environment toggles:

- Default release compilation targets `-C target-cpu=apple-m1` (portable Apple Silicon ISA baseline across M1 through M5) and `MACOSX_DEPLOYMENT_TARGET=11.0`.
- `RUSTFLAGS="-C target-cpu=native"`: optional host-specific CPU tuning when building from source.
- `LAGOTTOSV_FORCE_PYTHON=1` (or `LAGOTTOSV_PURE_PYTHON=1`): runtime toggle bypassing `lagottosv._rust_core` and running the pure-Python calling path.

## Verify ARM64 binaries, linkage hygiene, and tests

```zsh
VENV="$(pwd)/.venv-lagotto"

# 1. Verify version, upstream lineage, Rust cp311-abi3 backend, and pure-Python toggle
"$VENV/bin/lagottosv" --version
LAGOTTOSV_FORCE_PYTHON=1 "$VENV/bin/lagottosv" --version

# 2. Verify Mach-O linkage contains macOS system libraries only (zero libhts)
SO_PATH="$("$VENV/bin/python" -c 'import lagottosv._rust_core as rc; print(rc.__file__)')"
otool -L "$SO_PATH"

# 3. Verify Rust core metadata and compile-time struct sizes
"$VENV/bin/python" -c '
import lagottosv._native as nat
info = nat.backend_info()
print(info)
assert info["engine"] == "rust"
assert info["abi"] == "cp311-abi3"
assert info["neon"] is True
assert info["cpu_target"] == "apple-m1"
assert info["compact_lead_size"] == 48
assert info["read_meta_size"] == 32
assert info["abi_verified"] is True
'

# 4. Run automated identity, compatibility, and Rust unit tests
"$VENV/bin/pytest" -v tests/migration/test_lagottosv_identity_and_compat.py
```

See [PACKAGING.md](PACKAGING.md) and [QUALIFICATION_POLICY.md](QUALIFICATION_POLICY.md) for archive verification and freeze rules.
