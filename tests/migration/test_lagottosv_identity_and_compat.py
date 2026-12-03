#!/usr/bin/env python3
"""Automated migration, identity, fail-closed ABI, hardening, and compatibility tests for LagottoSV."""

from __future__ import annotations

import os
import pickle
import pickletools
import platform
import re
import subprocess
import sys
import threading
from types import SimpleNamespace
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import pytest

import lagottosv
from lagottosv import _version
from lagottosv.coverage_engine import INT32_MAX, SparseIntervalCoverage
from lagottosv.region import Region
from lagottosv.snf import (
    SNFile,
    canonicalize_snf_pickle,
    unserialize_snf_pickle,
)
from lagottosv.snfp import PopulationInfo, PopulationVariant
from lagottosv.sv import (
    ForwardDifferenceWelford,
    SVCall,
    SVCallBNDInfo,
    SVCallPostprocessingInfo,
)
from lagottosv.utils.resmon import ResourceMonitor


_THIS_ROOT = Path(__file__).resolve().parents[2]
if (_THIS_ROOT / "pyproject.toml").exists() and (_THIS_ROOT / "src" / "lagottosv").exists():
    LAGOTTO_ROOT = _THIS_ROOT
    WORKSPACE_ROOT = _THIS_ROOT.parent
else:
    WORKSPACE_ROOT = _THIS_ROOT
    LAGOTTO_ROOT = _THIS_ROOT / "lagottosv"

UPSTREAM_PYTHON = WORKSPACE_ROOT / ".venv-upstream" / "bin" / "python"
T0_DIR = WORKSPACE_ROOT / "benchmarks" / "fixtures" / "t0_synthetic"
T0_BAM = T0_DIR / "t0_hifi_sampleA.bam"
T0_REF = T0_DIR / "t0_ref.fa"
ALLOWED_SVG_HEX = {"#202020", "#FAF9F6", "#A57B54", "#747474"}


def _make_sample_svcall(rnames: list[str], alt: str = "ACGT" * 20) -> SVCall:
    return SVCall(
        contig="chr1",
        pos=1000,
        id="Sniffles2.INS.0S0",
        ref="N",
        alt=alt,
        qual=60,
        filter="PASS",
        info={"PRECISE": True, "SVTYPE": "INS"},
        svtype="INS",
        svlen=len(alt),
        end=1000,
        genotypes={0: (0, 1, 60, 10, 12, (None, None))},
        precise=True,
        support=12,
        rnames=rnames,
        postprocess=SVCallPostprocessingInfo(cluster=None),
        qc=True,
        nm=0.01,
        fwd=6,
        rev=6,
        coverage_upstream=20,
        coverage_start=22,
        coverage_center=22,
        coverage_end=22,
        coverage_downstream=21,
        bnd_info=SVCallBNDInfo(mate_contig="chr2", mate_ref_start=5000, is_first=True, is_reverse=False),
    )


def test_version_constants_and_cli_identity():
    assert lagottosv.__version__ == "0.2.0rc1"
    assert _version.PROJECT_NAME == "LagottoSV"
    assert _version.PACKAGE_NAME == "lagottosv"
    assert _version.EXECUTABLE_NAME == "lagottosv"
    assert _version.RELEASE_VERSION == "0.2.0rc1"
    assert _version.UPSTREAM_NAME == "Sniffles2"
    assert _version.UPSTREAM_VERSION == "2.8.1"
    assert _version.UPSTREAM_COMMIT == "684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3"
    assert _version.SNF_FORMAT_VERSION == "S2_rc4"
    assert _version.VCF_ID_PREFIX == "Sniffles2."
    assert _version.NATIVE_CODENAME == "Truffle Engine"

    ver_out = _version.format_version_string()
    lines = ver_out.splitlines()
    assert lines[0] == "LagottoSV 0.2.0rc1"
    assert lines[1] == "Derived from Sniffles2 v2.8.1"
    assert lines[2] == "Upstream commit: 684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3"
    assert lines[3].startswith("Native backend: ")
    assert str(Path.home()) not in ver_out and "/opt/homebrew/" not in ver_out

    cli_bin = Path(sys.executable).parent / "lagottosv"
    assert cli_bin.exists(), f"Expected lagottosv console script at {cli_bin}"
    assert not (Path(sys.executable).parent / "sniffles").exists(), "Legacy bin/sniffles must not exist"

    p_cli = subprocess.run([str(cli_bin), "--version"], capture_output=True, text=True, check=True)
    p_mod = subprocess.run([sys.executable, "-m", "lagottosv", "--version"], capture_output=True, text=True, check=True)
    assert p_cli.stdout.strip() == ver_out
    assert p_mod.stdout.strip() == ver_out

    p_help = subprocess.run([str(cli_bin), "--help"], capture_output=True, text=True, check=True)
    assert "lagottosv --input" in p_help.stdout
    assert "usage: lagottosv" in p_help.stdout
    assert "sniffles --input" not in p_help.stdout


def test_force_python_env_toggle():
    env = os.environ.copy()
    env["LAGOTTOSV_FORCE_PYTHON"] = "1"
    code = (
        "from lagottosv import _version, consensus, leadprov; "
        "print(_version.format_version_string()); "
        "assert _version.force_python_enabled() is True; "
        "assert leadprov._RustLeadStore is None; "
        "assert leadprov._RustCoverage is None; "
        "assert consensus._native_novel_from_reads is None"
    )
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env, check=True)
    assert "pure-Python fallback (forced via LAGOTTOSV_FORCE_PYTHON=1)" in proc.stdout

    # Verify missing compiled Rust extension emits a clean fallback reason (no circular-import text)
    clean_missing_probe = (
        "import importlib.abc, sys\n"
        "class _BlockNativeSo(importlib.abc.MetaPathFinder):\n"
        "    def find_spec(self, fullname, path, target=None):\n"
        "        if fullname == 'lagottosv._rust_core':\n"
        "            raise ImportError(f'blocked {fullname}')\n"
        "        return None\n"
        "sys.meta_path.insert(0, _BlockNativeSo())\n"
        "from lagottosv import _version\n"
        "out = _version.format_version_string()\n"
        "print(out)\n"
        "assert 'Truffle Engine Rust extension (lagottosv._rust_core) is not installed in this build' in out\n"
        "assert 'circular import' not in out.lower()\n"
    )
    proc_missing = subprocess.run([sys.executable, "-c", clean_missing_probe], capture_output=True, text=True, check=True)
    assert "Truffle Engine Rust extension (lagottosv._rust_core) is not installed in this build" in proc_missing.stdout


def test_installed_env_and_wheel_namespace_isolation():
    pkg_dir = Path(lagottosv.__file__).resolve().parent
    site_packages = pkg_dir.parent
    assert not (site_packages / "sniffles").exists(), "Legacy sniffles package found in site-packages"
    assert not (site_packages / "sniffles_native").exists(), "Legacy sniffles_native package found in site-packages"
    assert not (pkg_dir / "assets").exists(), "Visual assets must not be bundled inside src/lagottosv runtime"

    wheels = sorted((LAGOTTO_ROOT / "dist").glob("lagottosv-0.2.0rc1-*.whl"))
    if wheels:
        with zipfile.ZipFile(wheels[-1], "r") as zf:
            names = zf.namelist()
        assert not any(n.startswith("sniffles/") for n in names)
        assert not any(n.startswith("sniffles_native/") for n in names)
        assert not any(n.startswith("assets/") or "/assets/" in n for n in names)
        assert any(n == "lagottosv/_rust_core.abi3.so" for n in names)
        assert not any(n.endswith(".pyx") or "_prefilter" in n or "_lead_extract" in n or "_consensus" in n for n in names)


def test_rust_abi3_backend_and_zero_htslib_linkage():
    native = pytest.importorskip("lagottosv._native")
    arch = platform.machine().lower()
    is_arm64 = arch in ("arm64", "aarch64")
    expected_target = "apple-m1" if (sys.platform == "darwin" and is_arm64) else "generic"
    assert native.have_neon() is is_arm64
    assert native.cpu_target() == expected_target
    assert native.compact_lead_size() == 48
    assert native.read_meta_size() == 32
    binfo = native.backend_info()
    assert binfo["cpu_target"] == expected_target
    assert binfo["abi"] == "cp311-abi3"
    assert binfo["engine"] == "rust-abi3"
    assert binfo["htslib_linked"] is False

    if sys.platform == "darwin":
        so_path = native._rust_core.__file__
        ot = subprocess.run(["otool", "-L", so_path], capture_output=True, text=True, check=True)
        assert "libhts" not in ot.stdout, f"Unexpected libhts linkage: {ot.stdout}"
        assert "/opt/homebrew" not in ot.stdout, f"Unexpected Homebrew linkage: {ot.stdout}"
    elif sys.platform.startswith("linux"):
        so_path = native._rust_core.__file__
        ld = subprocess.run(["ldd", so_path], capture_output=True, text=True, check=True)
        assert "libhts" not in ld.stdout, f"Unexpected libhts linkage: {ld.stdout}"

    # Verify cp311-abi3 Rust extension imports cleanly alongside stock PyPI pysam in .venv-upstream
    if UPSTREAM_PYTHON.exists():
        lagotto_site = str(Path(lagottosv.__file__).resolve().parent.parent)
        probe = (
            "import sys, pysam\n"
            f"sys.path.append({lagotto_site!r})\n"
            "import lagottosv._native as nat\n"
            "info = nat.backend_info()\n"
            "assert info['abi'] == 'cp311-abi3' and info['htslib_linked'] is False\n"
            "print('ABI3_PORTABLE_OK')\n"
        )
        proc = subprocess.run([str(UPSTREAM_PYTHON), "-c", probe], capture_output=True, text=True, check=True)
        assert "ABI3_PORTABLE_OK" in proc.stdout


def test_snf_protocol4_canonicalizer_adversarial_multiframe_and_security():
    adversarial_names = [
        "lagottosv.sv",
        "lagottosv.snfp",
        "lagottosv.region",
        "sniffles.sv",
        "SVCall",
        "read_normal_001",
    ]
    calls = [
        _make_sample_svcall(rnames=list(adversarial_names), alt=f"G{i:04d}" + ("ACGT" * 1024))
        for i in range(45)
    ]
    welford = ForwardDifferenceWelford()
    welford.push(1000)
    welford.push(1002)
    payload = {
        "leading_strings": list(adversarial_names),
        "calls": calls,
        "welford": welford,
        "region": Region(contig="chr1", start=0, end=10000),
        "pop_var": PopulationVariant(
            contig="chr1", pos=1000, id="Sniffles2.INS.0S0", alt="ACGT",
            svtype="INS", svlen=4, end=1000, af=0.5, genotyped_sample_count=2, variant_sample_count=1,
        ),
        "pop_info": PopulationInfo(version=1, name="pop", description="desc", size=2),
        "trailing_strings": list(adversarial_names),
    }

    raw_bytes = pickle.dumps(payload, protocol=4)
    assert len(raw_bytes) > 150_000, "Payload must span multiple protocol-4 frames (>150 KiB)"
    canon_bytes = canonicalize_snf_pickle(raw_bytes)

    ops = list(pickletools.genops(canon_bytes))
    frame_ops = [op for op, _arg, _pos in ops if op.name == "FRAME"]
    assert len(frame_ops) >= 3, f"Expected >=3 protocol-4 FRAME opcodes, got {len(frame_ops)}"

    for idx, (op, _arg, _pos) in enumerate(ops):
        if op.name == "STACK_GLOBAL":
            mod_name = ops[idx - 2][1]
            cls_name = ops[idx - 1][1]
            assert isinstance(mod_name, str) and mod_name.startswith("sniffles."), f"Uncanonicalized global {mod_name}.{cls_name}"

    restored = unserialize_snf_pickle(canon_bytes)
    assert restored["leading_strings"] == adversarial_names
    assert restored["trailing_strings"] == adversarial_names
    assert len(restored["calls"]) == 45
    assert isinstance(restored["calls"][0], SVCall)
    assert restored["calls"][0].rnames == adversarial_names
    assert isinstance(restored["welford"], ForwardDifferenceWelford)
    assert isinstance(restored["region"], Region)
    assert isinstance(restored["pop_var"], PopulationVariant)
    assert isinstance(restored["pop_info"], PopulationInfo)

    class _Evil:
        def __reduce__(self):
            return (os.system, ("echo should_not_execute",))

    evil_bytes = pickle.dumps(_Evil(), protocol=4)
    with pytest.raises(pickle.UnpicklingError):
        unserialize_snf_pickle(evil_bytes)

    if UPSTREAM_PYTHON.exists():
        probe = (
            "import pickle, sys; "
            "obj = pickle.loads(sys.stdin.buffer.read()); "
            "assert type(obj['calls'][0]).__module__ == 'sniffles.sv'; "
            "assert type(obj['welford']).__module__ == 'sniffles.sv'; "
            "assert type(obj['region']).__module__ == 'sniffles.region'; "
            "assert type(obj['pop_var']).__module__ == 'sniffles.snfp'; "
            "assert obj['calls'][0].rnames == ['lagottosv.sv', 'lagottosv.snfp', 'lagottosv.region', 'sniffles.sv', 'SVCall', 'read_normal_001']; "
            "assert obj['leading_strings'] == obj['calls'][0].rnames; "
            "print('UPSTREAM_UNPICKLE_OK')"
        )
        proc = subprocess.run(
            [str(UPSTREAM_PYTHON), "-c", probe],
            input=canon_bytes,
            capture_output=True,
            check=True,
        )
        assert b"UPSTREAM_UNPICKLE_OK" in proc.stdout


def test_hardening_int32_guard_and_rust_coverage():
    with pytest.raises(OverflowError, match="INT32_MAX"):
        SparseIntervalCoverage(INT32_MAX + 1)

    cov = SparseIntervalCoverage(1000)
    cov.add_interval(10, 50)
    assert int(cov[20]) == 1

    native = pytest.importorskip("lagottosv._native")
    with pytest.raises(OverflowError, match="INT32_MAX"):
        native.RustCoverage(INT32_MAX + 1)

    rc = native.RustCoverage(1000)
    rc.add_interval(10, 50)
    assert rc.point_query(20) == 1


def test_resmon_synchronous_poll_and_fork_pause_resume():
    cfg = SimpleNamespace(threads=2, dev_monitor_memory=0, dev_monitor_filename=None, run_id="test")
    mon = ResourceMonitor(config=cfg, start_thread=False)
    assert mon._update_thread is None
    assert threading.active_count() == 1
    mon.poll_if_due(0.0)
    assert mon._update_thread is None

    mon.start()
    assert mon._update_thread is not None and mon._update_thread.is_alive()
    paused = mon.pause_for_fork()
    assert paused is True
    assert mon._update_thread is None
    mon.resume_after_fork()
    assert mon._update_thread is not None and mon._update_thread.is_alive()
    mon.stop()
    assert mon._update_thread is None


def test_end_to_end_t0_vcf_and_snf_wire_compatibility(tmp_path: Path):
    if not T0_BAM.exists() or not T0_REF.exists():
        pytest.skip("T0 synthetic fixtures not present")

    cli_bin = Path(sys.executable).parent / "lagottosv"
    vcf_path = tmp_path / "t0_lagotto.vcf"
    snf_path = tmp_path / "t0_lagotto.snf"
    proc = subprocess.run(
        [
            str(cli_bin),
            "-i", str(T0_BAM),
            "-v", str(vcf_path),
            "--snf", str(snf_path),
            "--reference", str(T0_REF),
            "--all-contigs",
            "-t", "2",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "Running LagottoSV 0.2.0rc1" in proc.stdout

    vcf_lines = vcf_path.read_text(encoding="utf-8").splitlines()
    assert "##source=Sniffles2_2.8.1" in vcf_lines
    data_lines = [ln for ln in vcf_lines if ln and not ln.startswith("#")]
    assert len(data_lines) == 8
    for ln in data_lines:
        sv_id = ln.split("\t")[2]
        assert sv_id.startswith("Sniffles2."), f"Unexpected VCF ID prefix: {sv_id}"

    snf_cfg = SimpleNamespace(combine_close_handles=False, reqc="auto")
    with open(snf_path, "rb") as fh:
        snf_obj = SNFile(snf_cfg, fh, str(snf_path))
        snf_obj.read_header()
        header = snf_obj.header
        assert snf_obj.reqc is False
    assert header["config"]["snf_format_version"] == "S2_rc4"
    assert header["config"]["version"] == "Sniffles2"
    assert header["config"]["build"] == "2.8.1"
    assert header["producer"]["name"] == "LagottoSV"
    assert header["producer"]["version"] == "0.2.0rc1"
    assert header["producer"]["derived_from"] == "Sniffles2 v2.8.1"
    assert header["producer"]["upstream_commit"] == "684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3"

    if UPSTREAM_PYTHON.exists():
        probe = (
            "import sys; from types import SimpleNamespace; from sniffles.snf import SNFile; "
            "s = SNFile(SimpleNamespace(combine_close_handles=False, reqc='auto'), open(sys.argv[1], 'rb')); s.read_header(); "
            "assert s.reqc is False, f'Unexpected reqc={s.reqc}'; "
            "assert s.header['config']['snf_format_version'] == 'S2_rc4'; "
            "total = sum(len(v) for ctg in s.header['index'] for b_id in s.header['index'][ctg] for blk in s.read_blocks(ctg, int(b_id)) for k, v in blk.items() if k != '_COVERAGE'); "
            "assert total > 0; "
            "print(f'UPSTREAM_SNF_READ_OK total={total}')"
        )
        up_proc = subprocess.run(
            [str(UPSTREAM_PYTHON), "-c", probe, str(snf_path)],
            capture_output=True,
            text=True,
            check=True,
        )
        assert "UPSTREAM_SNF_READ_OK" in up_proc.stdout


def test_visual_assets_palette_and_attribution_docs():
    assets_dir = LAGOTTO_ROOT / "assets"
    expected_svgs = [
        "lagottosv-mark.svg",
        "lagottosv-mark-mono-dark.svg",
        "lagottosv-mark-mono-light.svg",
        "lagottosv-wordmark.svg",
    ]
    hex_re = re.compile(r"#[0-9A-Fa-f]{6}\b")
    for name in expected_svgs:
        path = assets_dir / name
        assert path.exists(), f"Missing visual asset: {path}"
        text = path.read_text(encoding="utf-8")
        assert "\u2014" not in text and "\u2013" not in text
        ET.fromstring(text)
        colors = {c.upper() for c in hex_re.findall(text)}
        assert colors and colors.issubset(ALLOWED_SVG_HEX), f"Disallowed SVG colors in {name}: {colors}"

    banner = (assets_dir / "lagottosv-banner.txt").read_text(encoding="utf-8")
    assert "LagottoSV 0.2.0rc1" in banner
    assert "Sniff out variation. Carry less." in banner
    assert "\u2014" not in banner and "\u2013" not in banner

    lic = (LAGOTTO_ROOT / "LICENSE").read_text(encoding="utf-8")
    assert "2021- Moritz Smolka" in lic
    assert "2023- Hermann Romanek" in lic
    assert "2026 LagottoSV Contributors" in lic

    cff = (LAGOTTO_ROOT / "CITATION.cff").read_text(encoding="utf-8")
    assert "0.2.0rc1" in cff
    assert "10.1038/s41587-023-02024-y" in cff
    assert "10.1038/s41592-018-0001-7" in cff
    assert "684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3" in cff
