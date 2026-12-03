#!/usr/bin/env python3
"""Authoritative version, provenance, and runtime backend identity for LagottoSV."""

from __future__ import annotations

import os

PROJECT_NAME = "LagottoSV"
INFORMAL_NAME = "Lagotto"
PACKAGE_NAME = "lagottosv"
EXECUTABLE_NAME = "lagottosv"
RELEASE_VERSION = "0.2.0rc1"
TAGLINE = "Sniff out variation. Carry less."

# Upstream scientific lineage and compatibility constants
UPSTREAM_NAME = "Sniffles2"
UPSTREAM_VERSION = "2.8.1"
UPSTREAM_COMMIT = "684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3"
B7_REFERENCE_COMMIT = "a501f259d37d1b1e79ba65fc6e015c80a52d746a"
SNF_FORMAT_VERSION = "S2_rc4"
VCF_ID_PREFIX = "Sniffles2."

# Internal engineering codename for lagottosv._native (never a public package name)
NATIVE_CODENAME = "Truffle Engine"

_TRUTHY_ENV = frozenset({"1", "true", "yes", "on"})


def force_python_enabled() -> bool:
    """Return True when LAGOTTOSV_FORCE_PYTHON disables native acceleration."""
    val = os.environ.get("LAGOTTOSV_FORCE_PYTHON", "").strip().lower()
    return val in _TRUTHY_ENV


def detect_native_backend() -> str:
    """Return a concise description of the active native or fallback backend."""
    if force_python_enabled():
        return "pure-Python fallback (forced via LAGOTTOSV_FORCE_PYTHON=1)"
    try:
        from lagottosv import _native

        info = _native.backend_info()
        mode = "arm64 NEON" if info.get("neon") else "scalar Rust (NEON disabled)"
        cpu = info.get("cpu_target") or "unknown"
        abi = info.get("abi") or "cp311-abi3"
        return f"{NATIVE_CODENAME} (Rust {abi}, {mode}, cpu={cpu})"
    except ImportError as exc:
        return f"pure-Python fallback ({exc})"


def format_version_string() -> str:
    """Format the authoritative multi-line CLI --version output."""
    backend = detect_native_backend()
    return (
        f"{PROJECT_NAME} {RELEASE_VERSION}\n"
        f"Derived from {UPSTREAM_NAME} v{UPSTREAM_VERSION}\n"
        f"Upstream commit: {UPSTREAM_COMMIT}\n"
        f"Native backend: {backend}"
    )
