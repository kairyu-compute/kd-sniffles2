#!/usr/bin/env python3
#
# LagottoSV (derived from Sniffles2 v2.8.1)
# Original Sniffles2 header:
# Created:     26.09.2021
# Author:      Moritz Smolka
# Maintainer:  Hermann Romanek
# Contact:     sniffles@romanek.at
#
"""SNF S2_rc4 reader and writer with bidirectional Sniffles2 v2.8.1 compatibility.

Security note: The legacy Sniffles2 .snf binary format stores per-block candidate
objects as gzip-compressed Python pickles. Only load .snf files from trusted sources.
_SNFCompatUnpickler restricts class resolution to the closed 7-class SNF wire
contract plus safe built-in and NumPy data types.
"""
import gzip
import io
import json
import logging
import math
import os
import pickle
import pickletools
import shutil
import struct
from functools import cached_property
from typing import Optional

import numpy as np

from lagottosv import _version
from lagottosv import sv
from lagottosv.config import SnifflesConfig


log = logging.getLogger(__name__)

# Closed 7-class bidirectional SNF wire contract between LagottoSV and Sniffles2 v2.8.1.
_LAGOTTOSV_TO_SNIFFLES_CLASSES: dict[tuple[str, str], tuple[str, str]] = {
    ("lagottosv.sv", "SVCall"): ("sniffles.sv", "SVCall"),
    ("lagottosv.sv", "SVCallBNDInfo"): ("sniffles.sv", "SVCallBNDInfo"),
    ("lagottosv.sv", "ForwardDifferenceWelford"): ("sniffles.sv", "ForwardDifferenceWelford"),
    ("lagottosv.sv", "SVCallPostprocessingInfo"): ("sniffles.sv", "SVCallPostprocessingInfo"),
    ("lagottosv.snfp", "PopulationVariant"): ("sniffles.snfp", "PopulationVariant"),
    ("lagottosv.snfp", "PopulationInfo"): ("sniffles.snfp", "PopulationInfo"),
    ("lagottosv.region", "Region"): ("sniffles.region", "Region"),
}

_SNIFFLES_TO_LAGOTTOSV_CLASSES: dict[tuple[str, str], tuple[str, str]] = {
    v: k for k, v in _LAGOTTOSV_TO_SNIFFLES_CLASSES.items()
}

_ALLOWED_LAGOTTOSV_CLASSES = frozenset(_LAGOTTOSV_TO_SNIFFLES_CLASSES.keys())

_ALLOWED_SAFE_MODULES = frozenset({
    "builtins",
    "collections",
    "array",
    "copyreg",
    "_codecs",
    "numpy",
    "numpy.core.multiarray",
    "numpy._core.multiarray",
    "numpy.core.numeric",
    "numpy._core.numeric",
})

_DISALLOWED_BUILTINS = frozenset({
    "eval",
    "exec",
    "compile",
    "__import__",
    "open",
    "getattr",
    "setattr",
    "delattr",
    "globals",
    "locals",
    "breakpoint",
    "input",
    "vars",
})

# Pre-encoded replacement byte sequences for each of the 7 closed SNF wire classes:
# POP (0x30), POP (0x30), SHORT_BINUNICODE canon_mod, SHORT_BINUNICODE canon_name, STACK_GLOBAL (0x93).
# Because no MEMOIZE opcode is emitted and no string literal is modified in place,
# all pickle memo indices remain invariant and payload strings (including read names
# equal to "lagottosv.sv") are never altered.
def _encode_short_binunicode(text: str) -> bytes:
    raw = text.encode("utf-8")
    if len(raw) > 255:
        raise ValueError(f"Canonical symbol exceeds SHORT_BINUNICODE limit: {text!r}")
    return b"\x8c" + bytes([len(raw)]) + raw


_CANONICAL_STACK_GLOBAL_REPL: dict[tuple[str, str], bytes] = {
    src: (
        b"00"
        + _encode_short_binunicode(dst[0])
        + _encode_short_binunicode(dst[1])
        + b"\x93"
    )
    for src, dst in _LAGOTTOSV_TO_SNIFFLES_CLASSES.items()
}

_STRING_PUSH_OPS = frozenset({"SHORT_BINUNICODE", "BINUNICODE", "BINUNICODE8", "UNICODE"})
_MEMO_GET_OPS = frozenset({"BINGET", "LONG_BINGET", "GET"})
_MEMO_PUT_OPS = frozenset({"BINPUT", "LONG_BINPUT", "PUT"})


def canonicalize_snf_pickle(data: bytes) -> bytes:
    """Rewrite closed-set lagottosv.* STACK_GLOBAL class headers to sniffles.* in protocol 4.

    Operates strictly on STACK_GLOBAL class-resolution opcodes using pickletools.genops,
    preserving every payload string (including read names containing 'lagottosv.sv'),
    preserving all memo indices, and recalculating exact 8-byte FRAME lengths across
    multi-frame blocks.
    """
    if b"lagottosv." not in data:
        return data

    memo: dict[int, object] = {}
    next_memo_id = 0
    last_val: object = None
    recent_vals: list[object] = []
    frames: list[tuple[int, int]] = []  # (frame_op_pos, orig_frame_len)
    edits: list[tuple[int, bytes]] = []  # (stack_global_pos, replacement_bytes)

    for op, arg, pos in pickletools.genops(data):
        name = op.name
        if name == "FRAME":
            frames.append((pos, int(arg)))
            continue
        if name in _STRING_PUSH_OPS:
            last_val = arg
            recent_vals.append(arg)
            if len(recent_vals) > 4:
                del recent_vals[:-4]
            continue
        if name in _MEMO_GET_OPS:
            val = memo.get(int(arg))
            last_val = val
            recent_vals.append(val)
            if len(recent_vals) > 4:
                del recent_vals[:-4]
            continue
        if name == "MEMOIZE":
            memo[next_memo_id] = last_val
            next_memo_id += 1
            continue
        if name in _MEMO_PUT_OPS:
            memo[int(arg)] = last_val
            continue
        if name == "STACK_GLOBAL":
            if len(recent_vals) >= 2:
                mod_name = recent_vals[-2]
                cls_name = recent_vals[-1]
                if isinstance(mod_name, str) and isinstance(cls_name, str):
                    repl = _CANONICAL_STACK_GLOBAL_REPL.get((mod_name, cls_name))
                    if repl is not None:
                        edits.append((pos, repl))
            last_val = None
            recent_vals.clear()
            continue

        last_val = None
        recent_vals.clear()

    if not edits:
        return data

    # Compute exact new 8-byte FRAME lengths before splicing
    frame_len_updates: dict[int, bytes] = {}
    for f_pos, orig_len in frames:
        body_start = f_pos + 9
        body_end = body_start + orig_len
        delta = 0
        for e_pos, repl in edits:
            if body_start <= e_pos < body_end:
                delta += len(repl) - 1
        if delta != 0:
            frame_len_updates[f_pos + 1] = struct.pack("<Q", orig_len + delta)

    # Assemble all disjoint byte patches sorted by original stream offset:
    # (start, end, replacement)
    patches: list[tuple[int, int, bytes]] = []
    for f_len_pos, new_len_bytes in frame_len_updates.items():
        patches.append((f_len_pos, f_len_pos + 8, new_len_bytes))
    for e_pos, repl in edits:
        patches.append((e_pos, e_pos + 1, repl))
    patches.sort(key=lambda item: item[0])

    out = bytearray()
    cursor = 0
    for start, end, repl in patches:
        out.extend(data[cursor:start])
        out.extend(repl)
        cursor = end
    out.extend(data[cursor:])
    return bytes(out)


class _SNFCompatUnpickler(pickle.Unpickler):
    """Restricted Unpickler mapping the closed 7-class sniffles.* SNF contract to lagottosv.*.

    Security note: legacy .snf blocks use Python pickle. Only load .snf files from trusted sources.
    """

    def find_class(self, module: str, name: str):
        key = (module, name)
        mapped = _SNIFFLES_TO_LAGOTTOSV_CLASSES.get(key)
        if mapped is not None:
            return super().find_class(mapped[0], mapped[1])
        if key in _ALLOWED_LAGOTTOSV_CLASSES:
            return super().find_class(module, name)
        if module in _ALLOWED_SAFE_MODULES:
            if module == "builtins" and name in _DISALLOWED_BUILTINS:
                raise pickle.UnpicklingError(f"Disallowed builtin in SNF block: {module}.{name}")
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"Disallowed class in SNF block: {module}.{name}")


def unserialize_snf_pickle(data: bytes):
    """Deserialize a legacy Sniffles2 or LagottoSV SNF pickle block safely."""
    return _SNFCompatUnpickler(io.BytesIO(data)).load()


class SNFileBase:
    """
    Base class for SNF-Files (S2_rc4 format, bidirectional with Sniffles2 v2.8.1).
    Only load legacy pickle-based .snf files from trusted sources.
    """
    header_length: int
    _header: Optional[dict]

    def __init__(self, config: SnifflesConfig, handle, filename=None):
        self.config = config
        self.handle = handle
        self.filename = filename
        self.blocks = {}
        self._header = None
        self._index = {}
        self.total_length = 0
        self._results = []

    @classmethod
    def open(cls, filename: str) -> 'SNFileBase':
        obj = cls(SnifflesConfig.GLOBAL, open(filename, 'rb'), filename)
        obj.read_header()
        return obj

    @property
    def index(self) -> dict:
        return self._index

    @property
    def header(self) -> dict:
        return self._header

    @cached_property
    def population(self) -> object | None:
        """
        Is this a population SNF?
        """
        return self.header.get('population', None)

    @cached_property
    def reqc(self) -> bool:
        """
        Was this file created by an old Version of Sniffles we want to redo qc?
        """
        if self.config.reqc == 'auto':
            try:
                build, _, _ = self.header['config']['build'].partition('-')
            except (KeyError, AttributeError):
                log.warning(f'Unable to determine version of SNF file {self.filename} for auto-reqc')
                return True
            else:
                return build < '2.5.3'
        else:
            return self.config.reqc

    def is_open(self) -> bool:
        return self.handle is not False

    def _open(self):
        if self.handle is not False:
            self.close()
        self.handle = open(self.filename, "rb")

    def store(self, svcand):
        block_index = int(svcand.pos / self.config.snf_block_size) * self.config.snf_block_size
        if block_index not in self.blocks:
            self.blocks[block_index] = {svtype: [] for svtype in sv.TYPES}
            self.blocks[block_index]["_COVERAGE"] = {}
        if not self.config.output_rnames:
            svcand.rnames = None
        if svcand.svtype in sv.TYPES:
            self.blocks[block_index][svcand.svtype].append(svcand)

    def serialize_block(self, block_id):
        raw = pickle.dumps(self.blocks[block_id], protocol=4)
        return canonicalize_snf_pickle(raw)

    def unserialize_block(self, data: bytes):
        return unserialize_snf_pickle(data)

    def write_and_index(self):
        if not self.is_open():
            self._open()
        offset = 0
        for block_id in sorted(self.blocks):
            data = gzip.compress(self.serialize_block(block_id), compresslevel=1)
            self.handle.write(data)
            data_len = len(data)
            self._index[block_id] = (offset, data_len)
            offset += data_len
            self.total_length += data_len
        if self.config.combine_close_handles:
            self.close()

    def read_header(self):
        if not self.is_open():
            self._open()
        try:
            header_text = self.handle.readline()
            self.header_length = len(header_text)
            self._header = json.loads(header_text.strip())
        except Exception as e:
            print(f"Error when reading SNF header from '{self.filename}': {e}. The file may not be a valid .snf file or could have been corrupted.")
            raise e
        self._index = self._header["index"]
        if self.config.combine_close_handles:
            self.close()

    def read_blocks(self, contig, block_index):
        if not self.is_open():
            self._open()
        block_index = str(block_index)
        if contig not in self.index:
            if self.config.combine_close_handles:
                self.close()
            return None

        if block_index not in self.index[contig]:
            if self.config.combine_close_handles:
                self.close()
            return None

        blocks = []
        for block_data_start, block_data_length in self.index[contig][block_index]:
            try:
                self.handle.seek(self.header_length + block_data_start)
                data = gzip.decompress(self.handle.read(block_data_length))
                blocks.append(self.unserialize_block(data))
            except Exception as e:
                print(f"Error when reading block '{contig}.{block_index}' from '{self.filename}': {e}. The file may not be a valid .snf file or could have been corrupted.")
                if self.config.combine_close_handles:
                    self.close()
                raise e
        if self.config.combine_close_handles:
            self.close()
        return blocks

    def get_index(self):
        return self.index

    def get_total_length(self):
        return self.total_length

    def add_result(self, result):
        if result.has_snf:
            self._results.append(result)

    def _calculate_contig_coverages(self, contigs: list[str]) -> dict[str, float]:
        contig_coverages: dict[str, list[float]] = {
            c: [] for c in contigs
        }

        for r in self._results:
            contig_coverages[r.contig].append(r.coverage_average_total)

        res = {}
        for contig in contig_coverages:
            res[contig] = sum(contig_coverages[contig]) / len(contig_coverages[contig]) if len(contig_coverages[contig]) > 0 else 0

        return res

    def _create_header(self, config: SnifflesConfig, main_index: dict, snf_candidate_count: int) -> dict:
        """
        Generate the header for this SNF file.

        Preserves exact Sniffles2 v2.8.1 compatibility metadata in header['config']
        (version='Sniffles2', build='2.8.1', snf_format_version='S2_rc4') so upstream
        Sniffles2 never triggers false auto-reqc, while recording LagottoSV provenance
        in the top-level 'producer' dictionary.
        """
        cfg_dict = dict(config.__dict__)
        cfg_dict.pop("memory_budget", None)
        if not cfg_dict.get("bridge_decoy_splits", False):
            cfg_dict.pop("bridge_decoy_splits", None)
        return {
            "config": cfg_dict,
            "index": main_index,
            "snf_candidate_count": snf_candidate_count,
            "producer": {
                "name": _version.PROJECT_NAME,
                "version": _version.RELEASE_VERSION,
                "derived_from": f"{_version.UPSTREAM_NAME} v{_version.UPSTREAM_VERSION}",
                "upstream_commit": _version.UPSTREAM_COMMIT,
            },
        }

    def write_results(self, config: SnifflesConfig, contigs: list[str]) -> int:
        """
        Writes all added results (regional temporary .snf files) to this file. Returns SNF candidate count
        """
        main_index = {}
        offset = 0
        snf_candidate_count = sum(r.snf_candidate_count for r in self._results)
        parts_sorted = sorted(self._results, key=lambda r: r.task_id)
        for part in parts_sorted:
            part_contig = part.contig
            if part_contig not in main_index:
                main_index[part_contig] = {}
            for block, (part_block_start, part_block_len) in part.snf_index.items():
                if block not in main_index[part_contig]:
                    main_index[part_contig][block] = []
                main_index[part_contig][block].append((part_block_start + offset, part_block_len))
            offset += part.snf_total_length

        config.contig_coverages = self._calculate_contig_coverages(contigs)
        header = self._create_header(config, main_index, snf_candidate_count)
        header_json = json.dumps(header, default=lambda obj: "<Unstored_Object>") + "\n"
        self.handle.write(header_json.encode())

        for part in parts_sorted:
            with open(part.snf_filename, "rb") as part_handle:
                shutil.copyfileobj(part_handle, self.handle, length=1024 * 1024)
            os.remove(part.snf_filename)

        return snf_candidate_count

    def close(self) -> None:
        if self.handle is not False:
            self.handle.close()
            self.handle = False

    def get_all_blocks(self, contig: str) -> dict[str, dict]:
        """
        Fetches all blocks for given contig.
        """
        blocks = {}
        if contig in self.index:
            for block_start in self.index[contig].keys():
                blocks[block_start] = self.read_blocks(contig, block_start)[0]
        return blocks

    def get_full_coverage(self, contig: str):
        coverage = {}
        for b in self.get_all_blocks(contig).values():
            coverage.update(b['_COVERAGE'])
        return coverage


class SNFile(SNFileBase):
    def annotate_block_coverages(self, lead_provider):
        """
        Add (downsampled) coverage information to all blocks.
        """
        coverage_binsize_combine = self.config.coverage_binsize_combine
        snf_block_size = self.config.snf_block_size
        cov = lead_provider.coverage

        if hasattr(cov, "compute_snf_block_coverages"):
            block_covs = cov.compute_snf_block_coverages(
                self.blocks.keys(), snf_block_size, coverage_binsize_combine
            )
            for block_offset, cov_dict in block_covs.items():
                self.blocks[block_offset]["_COVERAGE"] = cov_dict
            return

        samples_per_block = snf_block_size // coverage_binsize_combine

        padding_length = -len(cov) % coverage_binsize_combine
        downsampled_coverage = np.pad(cov, (0, padding_length), mode='constant').reshape(-1, coverage_binsize_combine).mean(axis=1)

        for block_offset in self.blocks.keys():
            block_index = block_offset // snf_block_size
            for i in range(samples_per_block):
                try:
                    self.blocks[block_offset]['_COVERAGE'][block_offset + i * coverage_binsize_combine] = round(downsampled_coverage[block_index * samples_per_block + i])
                except IndexError as ex:
                    # Handle contig length not being padded to a multiple of block size
                    log.debug(f"Index out of range: block_offset={block_offset} block_index={block_index} len(downsampled_coverage)={len(downsampled_coverage)} i={i} padding_length={padding_length} len(coverage)={len(cov)}: {ex}")


class RemoteIndexSNFile(SNFile):
    """
    An SNFile, but its header data will be provided by a remote source.
    """

    @property
    def index(self) -> dict:
        if self._header is None:
            self.read_header()

        return super().index

    @property
    def header(self) -> dict:
        if self._header is None:
            self.read_header()

        return super().header
