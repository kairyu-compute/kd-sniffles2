"""Truffle Engine: portable cp311-abi3 Rust data plane and ARM64 NEON kernels for LagottoSV."""

from __future__ import annotations

from typing import Any

from lagottosv._version import NATIVE_CODENAME

try:
    from lagottosv import _rust_core  # noqa: E402
    from lagottosv._rust_core import (  # noqa: E402
        RustCoverage,
        RustLeadStore,
        backend_metadata,
        cigar_analyze_native,
        compact_lead_size,
        cpu_target,
        float_sqrt_of_frac_native,
        have_neon,
        novel_from_reads_native,
        prefilter_region_native,
        read_meta_size,
        scan_fasta_n_runs_native,
    )
except ImportError as _exc:
    raise ImportError(
        "Truffle Engine Rust extension (lagottosv._rust_core) is not installed in this build"
    ) from _exc


def rust_core_available() -> bool:
    """Return True when the compiled cp311-abi3 Rust core extension is loaded."""
    return True


def backend_info() -> dict[str, Any]:
    """Return structured metadata describing the active Rust Truffle Engine backend."""
    meta = dict(backend_metadata())
    meta["codename"] = NATIVE_CODENAME
    meta["neon"] = bool(have_neon())
    meta["cpu_target"] = str(cpu_target())
    meta["abi"] = str(meta.get("abi", "cp311-abi3"))
    meta["engine"] = str(meta.get("engine", "rust-abi3"))
    meta["compact_lead_bytes"] = int(compact_lead_size())
    meta["read_meta_bytes"] = int(read_meta_size())
    meta["htslib_linked"] = False
    return meta


__all__ = [
    "_rust_core",
    "RustCoverage",
    "RustLeadStore",
    "rust_core_available",
    "have_neon",
    "cpu_target",
    "compact_lead_size",
    "read_meta_size",
    "backend_metadata",
    "backend_info",
    "cigar_analyze_native",
    "novel_from_reads_native",
    "float_sqrt_of_frac_native",
    "scan_fasta_n_runs_native",
    "prefilter_region_native",
]
