#!/usr/bin/env python3
"""
Exact low-memory coverage, streaming reference N-run scanner, and compact haplotype counter
for Sniffles2 v2.8.1 Apple Silicon optimization (Iteration B2).

Preserves exact upstream v2.8.1 semantics:
- Exact 1-bp point queries including NumPy negative-index wraparound (-L <= idx < 0)
- Exact uint16 modular overflow (count & 0xFFFF) on >65,535x loci
- Exact uppercase ASCII 'N' (78) masking within regions while preserving lowercase 'n' (110)
- Exact float64 contig mean coverage and exact 500 bp tail-padded SNF block means
- Transparent lazy dense fallback if tests directly mutate coverage via __setitem__
"""

from __future__ import annotations

import array
import logging
from typing import Iterable, Optional, Sequence

import numpy as np
import pysam

from lagottosv._version import force_python_enabled

if force_python_enabled():
    _native_scan_fasta_n_runs = None
else:
    try:
        from lagottosv._native import scan_fasta_n_runs_native as _native_scan_fasta_n_runs
    except ImportError:
        _native_scan_fasta_n_runs = None

log = logging.getLogger(__name__)

_DEFAULT_TILE_SIZE = 4 * 1024 * 1024  # 4 MiB L2-resident FASTA streaming tile
_SNF_TILE_SIZE = 100_000
INT32_MAX = 2_147_483_647


def _merge_sorted_intervals(intervals: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged = [ordered[0]]
    for s, e in ordered[1:]:
        if e <= s:
            continue
        ps, pe = merged[-1]
        if s <= pe:
            if e > pe:
                merged[-1] = (ps, e)
        else:
            merged.append((s, e))
    return merged


def clip_n_runs_to_regions(
    n_starts: np.ndarray,
    n_ends: np.ndarray,
    regions: Optional[Sequence],
    contig_len: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Intersect sorted disjoint N-runs with the union of Region intervals."""
    if len(n_starts) == 0:
        return n_starts, n_ends
    if regions is None:
        return n_starts, n_ends

    reg_spans = []
    for r in regions:
        rs = max(0, int(r.start))
        re_ = min(contig_len, int(r.end))
        if re_ > rs:
            reg_spans.append((rs, re_))
    if not reg_spans:
        empty = np.empty(0, dtype=np.int32)
        return empty, empty

    merged_regs = _merge_sorted_intervals(reg_spans)
    out_s = array.array("i")
    out_e = array.array("i")
    n_len = len(n_starts)
    for rs, re_ in merged_regs:
        # First N-run whose end > rs
        idx = int(np.searchsorted(n_ends, rs, side="right"))
        while idx < n_len:
            ns = int(n_starts[idx])
            if ns >= re_:
                break
            ne = int(n_ends[idx])
            cs = ns if ns > rs else rs
            ce = ne if ne < re_ else re_
            if ce > cs:
                out_s.append(cs)
                out_e.append(ce)
            idx += 1
    return np.frombuffer(out_s, dtype=np.int32).copy(), np.frombuffer(out_e, dtype=np.int32).copy()


def scan_reference_n_runs(
    fasta_path: str,
    contig: str,
    regions: Optional[Sequence] = None,
    tile_size: int = _DEFAULT_TILE_SIZE,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Stream a contig (or specified regions) from FASTA in L2-resident tiles and return
    sorted disjoint int32 arrays (n_starts, n_ends) of all uppercase ASCII 'N' (78) runs.
    """
    if _native_scan_fasta_n_runs is not None and not force_python_enabled():
        reg_tuples = (
            [(int(r.start), int(r.end)) for r in regions]
            if regions is not None
            else None
        )
        try:
            native_res = _native_scan_fasta_n_runs(str(fasta_path), str(contig), reg_tuples)
        except Exception:
            native_res = None
        if native_res is not None:
            ns, ne = native_res
            return np.asarray(ns, dtype=np.int32), np.asarray(ne, dtype=np.int32)

    with pysam.FastaFile(fasta_path) as fasta:
        contig_len = fasta.get_reference_length(contig)
        if regions is None:
            spans = [(0, contig_len)]
        else:
            raw_spans = []
            for r in regions:
                rs = max(0, int(r.start))
                re_ = min(contig_len, int(r.end))
                if re_ > rs:
                    raw_spans.append((rs, re_))
            spans = _merge_sorted_intervals(raw_spans)

        out_s = array.array("i")
        out_e = array.array("i")

        for span_s, span_e in spans:
            in_run = False
            run_start = 0
            pos = span_s
            while pos < span_e:
                chunk_end = min(pos + tile_size, span_e)
                seq_bytes = fasta.fetch(contig, pos, chunk_end).encode("ascii")
                arr = np.frombuffer(seq_bytes, dtype=np.uint8)
                if len(arr) == 0:
                    pos = chunk_end
                    continue
                is_n = arr == 78  # uppercase ASCII 'N' only, exact v2.8.1 parity
                if not is_n.any():
                    if in_run:
                        out_s.append(run_start)
                        out_e.append(pos)
                        in_run = False
                elif is_n.all():
                    if not in_run:
                        run_start = pos
                        in_run = True
                else:
                    # Find rising (0->1) and falling (1->0) edges inside tile
                    # diff[k] = is_n[k+1] - is_n[k]
                    edges = np.flatnonzero(is_n[1:] != is_n[:-1]) + 1
                    cur_val = bool(is_n[0])
                    cur_pos = pos
                    if cur_val:
                        if not in_run:
                            run_start = pos
                            in_run = True
                    else:
                        if in_run:
                            out_s.append(run_start)
                            out_e.append(pos)
                            in_run = False

                    for e_off in edges.tolist():
                        abs_p = pos + e_off
                        if in_run:
                            out_s.append(run_start)
                            out_e.append(abs_p)
                            in_run = False
                        else:
                            run_start = abs_p
                            in_run = True
                    _ = cur_pos
                pos = chunk_end

            if in_run:
                out_s.append(run_start)
                out_e.append(span_e)

    return np.frombuffer(out_s, dtype=np.int32).copy(), np.frombuffer(out_e, dtype=np.int32).copy()


class SparseIntervalCoverage:
    """
    Exact 1-bp coverage container backed by compact int32 (starts, ends) arrays plus optional
    disjoint reference N-run intervals.

    Uses ~8 bytes per passing read (e.g. ~2.2 MiB on chr1 vs 364-475 MiB dense uint16).
    Provides O(log N) exact point queries, vectorized batch queries, O(N) exact mean,
    and O(log N) prefix-sum SNF 500 bp block means with automatic tiled uint16 fallback
    whenever peak depth >= 65,536.
    """

    __slots__ = (
        "_length",
        "_starts_buf",
        "_ends_buf",
        "_starts_chunks",
        "_ends_chunks",
        "_s_sorted",
        "_e_sorted",
        "_ps",
        "_pe",
        "_n_starts",
        "_n_ends",
        "_has_overflow",
        "_dense",
    )

    def __init__(self, length: int):
        length_i = int(length)
        if length_i > INT32_MAX:
            raise OverflowError(
                f"Contig length {length_i} exceeds INT32_MAX ({INT32_MAX}); "
                f"SparseIntervalCoverage requires pure-Python fallback for >2.147 Gb contigs."
            )
        self._length = length_i
        self._starts_buf = array.array("i")
        self._ends_buf = array.array("i")
        self._starts_chunks: list[np.ndarray] = []
        self._ends_chunks: list[np.ndarray] = []
        self._s_sorted: Optional[np.ndarray] = None
        self._e_sorted: Optional[np.ndarray] = None
        self._ps: Optional[np.ndarray] = None
        self._pe: Optional[np.ndarray] = None
        self._n_starts = np.empty(0, dtype=np.int32)
        self._n_ends = np.empty(0, dtype=np.int32)
        self._has_overflow: Optional[bool] = None
        self._dense: Optional[np.ndarray] = None

    @property
    def dtype(self) -> np.dtype:
        return np.dtype(np.uint16)

    @property
    def shape(self) -> tuple[int]:
        return (self._length,)

    @property
    def ndim(self) -> int:
        return 1

    @property
    def size(self) -> int:
        return self._length

    @property
    def nbytes(self) -> int:
        if self._dense is not None:
            return int(self._dense.nbytes)
        base = (len(self._starts_buf) + len(self._ends_buf)) * 4
        for sc, ec in zip(self._starts_chunks, self._ends_chunks):
            base += int(sc.nbytes + ec.nbytes)
        if self._s_sorted is not None:
            base += int(self._s_sorted.nbytes + self._e_sorted.nbytes)
        base += int(self._n_starts.nbytes + self._n_ends.nbytes)
        return base

    def __len__(self) -> int:
        return self._length

    def add_interval(self, start: int, end: int) -> None:
        if start < 0:
            start = 0
        if end > self._length:
            end = self._length
        if end <= start:
            return
        if self._dense is not None:
            self._dense[start:end] += 1
            return
        self._starts_buf.append(start)
        self._ends_buf.append(end)
        self._ps = None
        self._pe = None
        self._has_overflow = None

    def add_intervals_bulk(self, starts: np.ndarray, ends: np.ndarray) -> None:
        if len(starts) == 0:
            return
        if self._dense is not None:
            for s, e in zip(starts.tolist(), ends.tolist()):
                if s < 0:
                    s = 0
                if e > self._length:
                    e = self._length
                if e > s:
                    self._dense[s:e] += 1
            return
        s_arr = np.asarray(starts, dtype=np.int32)
        e_arr = np.asarray(ends, dtype=np.int32)
        self._starts_chunks.append(s_arr)
        self._ends_chunks.append(e_arr)
        self._ps = None
        self._pe = None
        self._has_overflow = None

    def set_n_runs(self, n_starts: np.ndarray, n_ends: np.ndarray) -> None:
        if self._dense is not None:
            for ns, ne in zip(n_starts.tolist(), n_ends.tolist()):
                self._dense[ns:ne] = 0
            return
        self._n_starts = n_starts
        self._n_ends = n_ends

    def _ensure_sorted(self) -> None:
        n_buf = len(self._starts_buf)
        n_chunks = len(self._starts_chunks)
        if self._s_sorted is not None and n_buf == 0 and n_chunks == 0:
            return
        if n_buf == 0 and n_chunks == 0:
            self._s_sorted = np.empty(0, dtype=np.int32)
            self._e_sorted = np.empty(0, dtype=np.int32)
            self._has_overflow = False
            return
        s_parts: list[np.ndarray] = []
        e_parts: list[np.ndarray] = []
        if self._s_sorted is not None and len(self._s_sorted) > 0:
            s_parts.append(self._s_sorted)
            e_parts.append(self._e_sorted)
        if n_buf > 0:
            s_parts.append(np.frombuffer(self._starts_buf, dtype=np.int32).copy())
            e_parts.append(np.frombuffer(self._ends_buf, dtype=np.int32).copy())
            self._starts_buf = array.array("i")
            self._ends_buf = array.array("i")
        if n_chunks > 0:
            s_parts.extend(self._starts_chunks)
            e_parts.extend(self._ends_chunks)
            self._starts_chunks = []
            self._ends_chunks = []
        if len(s_parts) == 1:
            s = s_parts[0]
            e = e_parts[0]
        else:
            s = np.concatenate(s_parts)
            e = np.concatenate(e_parts)
        s.sort()
        e.sort()
        self._s_sorted = s
        self._e_sorted = e
        self._ps = None
        self._pe = None
        if len(s) < 65536:
            self._has_overflow = False
        else:
            # Peak depth can only occur at interval start positions
            depths = np.searchsorted(s, s, side="right") - np.searchsorted(e, s, side="right")
            self._has_overflow = bool(depths.max() >= 65536)

    def _ensure_prefix_sums(self) -> None:
        self._ensure_sorted()
        if self._ps is not None:
            return
        s = self._s_sorted
        e = self._e_sorted
        ps = np.empty(len(s) + 1, dtype=np.int64)
        ps[0] = 0
        if len(s):
            np.cumsum(s, dtype=np.int64, out=ps[1:])
        pe = np.empty(len(e) + 1, dtype=np.int64)
        pe[0] = 0
        if len(e):
            np.cumsum(e, dtype=np.int64, out=pe[1:])
        self._ps = ps
        self._pe = pe

    def _prefix_cov_sum(self, xs: np.ndarray) -> np.ndarray:
        """Exact sum_{x=0}^{X-1} raw_depth(x) for each X in xs (valid when max_depth < 65536)."""
        self._ensure_prefix_sums()
        xs64 = np.asarray(xs, dtype=np.int64)
        ks = np.searchsorted(self._s_sorted, xs64, side="left")
        ke = np.searchsorted(self._e_sorted, xs64, side="left")
        return (xs64 * ks - self._ps[ks]) - (xs64 * ke - self._pe[ke])

    def _is_in_n_mask(self, coords: np.ndarray) -> np.ndarray:
        if len(self._n_starts) == 0:
            return np.zeros(len(coords), dtype=np.bool_)
        idx = np.searchsorted(self._n_starts, coords, side="right") - 1
        valid = idx >= 0
        masked = np.zeros(len(coords), dtype=np.bool_)
        if valid.any():
            v_idx = idx[valid]
            masked[valid] = coords[valid] < self._n_ends[v_idx]
        return masked

    def batch_query(self, coords: np.ndarray) -> np.ndarray:
        """
        Vectorized exact 1-bp lookup for an array of normalized 0 <= q < contig_len coordinates.
        Returns int64 array of exact uint16 values (including N-masking and modular wraparound).
        """
        if self._dense is not None:
            return self._dense[coords].astype(np.int64)
        self._ensure_sorted()
        if len(coords) == 0:
            return np.empty(0, dtype=np.int64)
        if len(self._s_sorted) == 0:
            return np.zeros(len(coords), dtype=np.int64)
        raw = np.searchsorted(self._s_sorted, coords, side="right") - np.searchsorted(
            self._e_sorted, coords, side="right"
        )
        vals = raw & 0xFFFF
        if len(self._n_starts) > 0:
            masked = self._is_in_n_mask(coords)
            if masked.any():
                vals[masked] = 0
        return vals

    def materialize_slice(self, start: int, stop: int) -> np.ndarray:
        """Reconstruct exact uint16 coverage array for [start, stop) in O(stop - start + local_events)."""
        if start < 0:
            start = 0
        if stop > self._length:
            stop = self._length
        slen = stop - start
        if slen <= 0:
            return np.empty(0, dtype=np.uint16)
        if self._dense is not None:
            return self._dense[start:stop].copy()
        self._ensure_sorted()
        s = self._s_sorted
        e = self._e_sorted
        if len(s) == 0:
            return np.zeros(slen, dtype=np.uint16)

        init_d = int(np.searchsorted(s, start, side="right") - np.searchsorted(e, start, side="right"))
        diff = np.zeros(slen + 1, dtype=np.int32)
        diff[0] = init_d
        i0 = int(np.searchsorted(s, start, side="right"))
        i1 = int(np.searchsorted(s, stop, side="left"))
        if i1 > i0:
            np.add.at(diff, s[i0:i1] - start, 1)
        j0 = int(np.searchsorted(e, start, side="right"))
        j1 = int(np.searchsorted(e, stop, side="left"))
        if j1 > j0:
            np.add.at(diff, e[j0:j1] - start, -1)
        cov = np.cumsum(diff[:slen], dtype=np.int64).astype(np.uint16)

        if len(self._n_starts) > 0:
            n_idx = int(np.searchsorted(self._n_ends, start, side="right"))
            n_len = len(self._n_starts)
            while n_idx < n_len:
                ns = int(self._n_starts[n_idx])
                if ns >= stop:
                    break
                ne = int(self._n_ends[n_idx])
                cs = ns - start if ns > start else 0
                ce = ne - start if ne < stop else slen
                if ce > cs:
                    cov[cs:ce] = 0
                n_idx += 1
        return cov

    def to_dense_uint16(self) -> np.ndarray:
        if self._dense is not None:
            return self._dense
        return self.materialize_slice(0, self._length)

    def _materialize_dense_in_place(self) -> None:
        if self._dense is None:
            self._dense = self.to_dense_uint16()
            self._starts_buf = array.array("i")
            self._ends_buf = array.array("i")
            self._starts_chunks = []
            self._ends_chunks = []
            self._s_sorted = None
            self._e_sorted = None
            self._ps = None
            self._pe = None

    def __getitem__(self, key):
        if self._dense is not None:
            return self._dense[key]
        if isinstance(key, (int, np.integer)):
            idx = int(key)
            if idx < 0:
                idx += self._length
            if idx < 0 or idx >= self._length:
                raise IndexError(f"index {key} is out of bounds for axis 0 with size {self._length}")
            self._ensure_sorted()
            if len(self._s_sorted) == 0:
                return np.uint16(0)
            if len(self._n_starts) > 0:
                n_i = int(np.searchsorted(self._n_starts, idx, side="right")) - 1
                if n_i >= 0 and idx < int(self._n_ends[n_i]):
                    return np.uint16(0)
            raw = int(
                np.searchsorted(self._s_sorted, idx, side="right")
                - np.searchsorted(self._e_sorted, idx, side="right")
            )
            return np.uint16(raw & 0xFFFF)
        if isinstance(key, slice):
            start, stop, step = key.indices(self._length)
            if step == 1:
                return self.materialize_slice(start, stop)
            # General step slice
            if step > 0:
                return self.materialize_slice(start, stop)[::step]
            self._materialize_dense_in_place()
            return self._dense[key]
        # Fallback for fancy/boolean indexing
        self._materialize_dense_in_place()
        return self._dense[key]

    def __setitem__(self, key, value) -> None:
        # Only triggered by direct test mutations (e.g. test_09 / test_12)
        self._materialize_dense_in_place()
        self._dense[key] = value

    def sum(self, dtype=None) -> int | np.number:
        if self._dense is not None:
            return self._dense.sum(dtype=dtype) if dtype is not None else self._dense.sum()
        if self._length == 0:
            return np.uint64(0)
        self._ensure_sorted()
        if len(self._s_sorted) == 0:
            return np.uint64(0)
        if not self._has_overflow:
            total = int(self._e_sorted.sum(dtype=np.int64) - self._s_sorted.sum(dtype=np.int64))
            if len(self._n_starts) > 0:
                n_f_e = self._prefix_cov_sum(self._n_ends)
                n_f_s = self._prefix_cov_sum(self._n_starts)
                total -= int((n_f_e - n_f_s).sum(dtype=np.int64))
            return np.uint64(total)
        # Overflow path (>=65,536x): sum exact uint16 100kb tiles
        total = 0
        for pos in range(0, self._length, _SNF_TILE_SIZE):
            tile = self.materialize_slice(pos, min(pos + _SNF_TILE_SIZE, self._length))
            total += int(tile.sum(dtype=np.uint64))
        return np.uint64(total)

    def mean(self) -> float:
        if self._dense is not None:
            return float(self._dense.mean())
        if self._length == 0:
            return float("nan")
        return float(int(self.sum())) / float(self._length)

    def max(self) -> np.uint16:
        if self._dense is not None:
            return self._dense.max()
        if self._length == 0:
            raise ValueError("zero-size array to reduction operation maximum which has no identity")
        self._ensure_sorted()
        if len(self._s_sorted) == 0:
            return np.uint16(0)
        if not self._has_overflow and len(self._n_starts) == 0:
            depths = np.searchsorted(self._s_sorted, self._s_sorted, side="right") - np.searchsorted(
                self._e_sorted, self._s_sorted, side="right"
            )
            return np.uint16(int(depths.max()))
        best = 0
        for pos in range(0, self._length, _SNF_TILE_SIZE):
            tile = self.materialize_slice(pos, min(pos + _SNF_TILE_SIZE, self._length))
            m = int(tile.max())
            if m > best:
                best = m
        return np.uint16(best)

    def compute_snf_block_coverages(
        self,
        block_offsets: Iterable[int],
        snf_block_size: int,
        binsize: int,
    ) -> dict[int, dict[int, int]]:
        """
        Compute exact rounded 500 bp bin averages ONLY for occupied SNF block offsets,
        matching upstream `np.pad(cv, (0, -len(cv)%W)).reshape(-1, W).mean(axis=1)` bit-for-bit.
        """
        offsets = list(block_offsets)
        if not offsets:
            return {}
        samples_per_block = snf_block_size // binsize
        n_total_bins = (self._length + binsize - 1) // binsize
        result: dict[int, dict[int, int]] = {}

        if self._dense is not None:
            cov = self._dense
            for bo in offsets:
                blk_dict: dict[int, int] = {}
                bi = bo // snf_block_size
                for i in range(samples_per_block):
                    gbin = bi * samples_per_block + i
                    if gbin >= n_total_bins:
                        break
                    bs = gbin * binsize
                    be = min(bs + binsize, self._length)
                    blk_dict[bo + i * binsize] = round(int(cov[bs:be].sum(dtype=np.uint64)) / float(binsize))
                result[bo] = blk_dict
            return result

        self._ensure_sorted()
        if len(self._s_sorted) == 0:
            for bo in offsets:
                blk_dict = {}
                bi = bo // snf_block_size
                for i in range(samples_per_block):
                    if bi * samples_per_block + i >= n_total_bins:
                        break
                    blk_dict[bo + i * binsize] = 0
                result[bo] = blk_dict
            return result

        if self._has_overflow:
            # Exact L2-resident tiled uint16 path for >=65,536x depth
            for bo in offsets:
                be = min(bo + snf_block_size, self._length)
                if be <= bo:
                    result[bo] = {}
                    continue
                tile = self.materialize_slice(bo, be)
                pad = -len(tile) % binsize
                if pad:
                    tile = np.pad(tile, (0, pad), mode="constant")
                means = tile.reshape(-1, binsize).mean(axis=1)
                blk_dict = {}
                for i, mv in enumerate(means.tolist()):
                    blk_dict[bo + i * binsize] = round(mv)
                result[bo] = blk_dict
            return result

        # Fast exact prefix-sum path (max_depth < 65,536)
        self._ensure_prefix_sums()
        edge_chunks = []
        meta = []
        for bo in offsets:
            bi = bo // snf_block_size
            start_bin = bi * samples_per_block
            if start_bin >= n_total_bins:
                result[bo] = {}
                continue
            cnt = min(samples_per_block, n_total_bins - start_bin)
            edges = bo + np.arange(cnt + 1, dtype=np.int64) * binsize
            if edges[-1] > self._length:
                edges[-1] = self._length
            edge_chunks.append(edges)
            meta.append((bo, cnt, int(edges[0]), int(edges[-1])))

        if not edge_chunks:
            return result

        all_edges = np.concatenate(edge_chunks)
        all_f = self._prefix_cov_sum(all_edges)
        has_n = len(self._n_starts) > 0
        n_len = len(self._n_starts)

        cursor = 0
        inv_w = float(binsize)
        for bo, cnt, blk_s, blk_e in meta:
            blk_f = all_f[cursor : cursor + cnt + 1]
            cursor += cnt + 1
            bin_sums = blk_f[1:] - blk_f[:-1]

            if has_n:
                # Subtract exact overlap of N-runs inside [blk_s, blk_e)
                n_idx = int(np.searchsorted(self._n_ends, blk_s, side="right"))
                ov_s_list = []
                ov_e_list = []
                ov_b_list = []
                while n_idx < n_len:
                    ns = int(self._n_starts[n_idx])
                    if ns >= blk_e:
                        break
                    ne = int(self._n_ends[n_idx])
                    cs = ns if ns > blk_s else blk_s
                    ce = ne if ne < blk_e else blk_e
                    if ce > cs:
                        b0 = (cs - bo) // binsize
                        b1 = (ce - 1 - bo) // binsize
                        for b in range(b0, b1 + 1):
                            bs_b = bo + b * binsize
                            be_b = bs_b + binsize
                            if be_b > blk_e:
                                be_b = blk_e
                            os_ = cs if cs > bs_b else bs_b
                            oe_ = ce if ce < be_b else be_b
                            if oe_ > os_:
                                ov_s_list.append(os_)
                                ov_e_list.append(oe_)
                                ov_b_list.append(b)
                    n_idx += 1
                if ov_s_list:
                    os_arr = np.array(ov_s_list, dtype=np.int64)
                    oe_arr = np.array(ov_e_list, dtype=np.int64)
                    sub = self._prefix_cov_sum(oe_arr) - self._prefix_cov_sum(os_arr)
                    for b, sv in zip(ov_b_list, sub.tolist()):
                        bin_sums[b] -= sv

            blk_dict = {}
            for i, s_val in enumerate(bin_sums.tolist()):
                blk_dict[bo + i * binsize] = round(s_val / inv_w)
            result[bo] = blk_dict

        return result


class RustCoverageView:
    """NumPy-compatible coverage view backed by lagottosv._rust_core.RustCoverage."""

    __slots__ = ("_rc", "_length", "_dense")

    def __init__(self, rust_coverage):
        self._rc = rust_coverage
        self._length = len(rust_coverage)
        self._dense: Optional[np.ndarray] = None

    @property
    def dtype(self) -> np.dtype:
        return np.dtype(np.uint16)

    @property
    def shape(self) -> tuple[int]:
        return (self._length,)

    @property
    def ndim(self) -> int:
        return 1

    @property
    def size(self) -> int:
        return self._length

    @property
    def nbytes(self) -> int:
        if self._dense is not None:
            return int(self._dense.nbytes)
        return int(self._rc.nbytes)

    def __len__(self) -> int:
        return self._length

    def add_interval(self, start: int, end: int) -> None:
        if self._dense is not None:
            s = max(0, int(start))
            e = min(self._length, int(end))
            if e > s:
                self._dense[s:e] += 1
            return
        self._rc.add_interval(int(start), int(end))

    def add_intervals_bulk(self, starts: np.ndarray, ends: np.ndarray) -> None:
        if len(starts) == 0:
            return
        if self._dense is not None:
            for s, e in zip(starts.tolist(), ends.tolist()):
                self.add_interval(s, e)
            return
        self._rc.add_intervals_bulk(
            np.asarray(starts, dtype=np.int32).tolist(),
            np.asarray(ends, dtype=np.int32).tolist(),
        )

    def set_n_runs(self, n_starts: np.ndarray, n_ends: np.ndarray) -> None:
        if self._dense is not None:
            for ns, ne in zip(n_starts.tolist(), n_ends.tolist()):
                self._dense[ns:ne] = 0
            return
        self._rc.set_n_runs(
            np.asarray(n_starts, dtype=np.int32).tolist(),
            np.asarray(n_ends, dtype=np.int32).tolist(),
        )

    def batch_query(self, coords: np.ndarray) -> np.ndarray:
        if self._dense is not None:
            return self._dense[coords].astype(np.int64)
        if len(coords) == 0:
            return np.empty(0, dtype=np.int64)
        return np.asarray(self._rc.batch_query(coords.tolist()), dtype=np.int64)

    def materialize_slice(self, start: int, stop: int) -> np.ndarray:
        if self._dense is not None:
            s = max(0, int(start))
            e = min(self._length, int(stop))
            return self._dense[s:e].copy()
        return np.asarray(self._rc.materialize_slice(int(start), int(stop)), dtype=np.uint16)

    def to_dense_uint16(self) -> np.ndarray:
        if self._dense is not None:
            return self._dense
        return self.materialize_slice(0, self._length)

    def _materialize_dense_in_place(self) -> None:
        if self._dense is None:
            self._dense = self.to_dense_uint16()

    def __getitem__(self, key):
        if self._dense is not None:
            return self._dense[key]
        if isinstance(key, (int, np.integer)):
            return np.uint16(self._rc.point_query(int(key)))
        if isinstance(key, slice):
            start, stop, step = key.indices(self._length)
            if step == 1:
                return self.materialize_slice(start, stop)
            if step > 0:
                return self.materialize_slice(start, stop)[::step]
            self._materialize_dense_in_place()
            return self._dense[key]
        self._materialize_dense_in_place()
        return self._dense[key]

    def __setitem__(self, key, value) -> None:
        self._materialize_dense_in_place()
        self._dense[key] = value

    def sum(self, dtype=None) -> int | np.number:
        if self._dense is not None:
            return self._dense.sum(dtype=dtype) if dtype is not None else self._dense.sum()
        return np.uint64(self._rc.sum())

    def mean(self) -> float:
        if self._dense is not None:
            return float(self._dense.mean())
        return float(self._rc.mean())

    def max(self) -> np.uint16:
        if self._dense is not None:
            return self._dense.max()
        return np.uint16(self._rc.max())

    def compute_snf_block_coverages(
        self,
        block_offsets: Iterable[int],
        snf_block_size: int,
        binsize: int,
    ) -> dict[int, dict[int, int]]:
        offsets = [int(bo) for bo in block_offsets]
        if not offsets:
            return {}
        if self._dense is not None:
            cov = self._dense
            samples_per_block = snf_block_size // binsize
            n_total_bins = (self._length + binsize - 1) // binsize
            result: dict[int, dict[int, int]] = {}
            for bo in offsets:
                blk_dict: dict[int, int] = {}
                bi = bo // snf_block_size
                for i in range(samples_per_block):
                    gbin = bi * samples_per_block + i
                    if gbin >= n_total_bins:
                        break
                    bs = gbin * binsize
                    be = min(bs + binsize, self._length)
                    blk_dict[bo + i * binsize] = round(int(cov[bs:be].sum(dtype=np.uint64)) / float(binsize))
                result[bo] = blk_dict
            return result
        return self._rc.compute_snf_block_coverages(offsets, int(snf_block_size), int(binsize))
