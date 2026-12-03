"""LagottoSV: Apple Silicon long-read structural variant caller derived from Sniffles2 v2.8.1."""

from lagottosv._version import (
    B7_REFERENCE_COMMIT,
    EXECUTABLE_NAME,
    INFORMAL_NAME,
    NATIVE_CODENAME,
    PACKAGE_NAME,
    PROJECT_NAME,
    RELEASE_VERSION,
    SNF_FORMAT_VERSION,
    TAGLINE,
    UPSTREAM_COMMIT,
    UPSTREAM_NAME,
    UPSTREAM_VERSION,
    VCF_ID_PREFIX,
    detect_native_backend,
    force_python_enabled,
    format_version_string,
)

__version__ = RELEASE_VERSION

__all__ = [
    "__version__",
    "PROJECT_NAME",
    "INFORMAL_NAME",
    "PACKAGE_NAME",
    "EXECUTABLE_NAME",
    "RELEASE_VERSION",
    "TAGLINE",
    "UPSTREAM_NAME",
    "UPSTREAM_VERSION",
    "UPSTREAM_COMMIT",
    "B7_REFERENCE_COMMIT",
    "SNF_FORMAT_VERSION",
    "VCF_ID_PREFIX",
    "NATIVE_CODENAME",
    "detect_native_backend",
    "force_python_enabled",
    "format_version_string",
]
