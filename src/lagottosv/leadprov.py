#!/usr/bin/env python3
#
# Sniffles2
# A fast structural variant caller for long-read sequencing data
#
# Created:     28.05.2021
# Author:      Moritz Smolka
# Maintainer:  Hermann Romanek
# Contact:     sniffles@romanek.at
#
import logging
import time
from dataclasses import dataclass
from typing import Optional, Iterator

import numpy as np
import pysam
import array

# for: --dev-cache
import os
import sys
# end: for: --dev-cache

from lagottosv import util
from lagottosv import sv
from lagottosv._version import force_python_enabled
from lagottosv.coverage_engine import INT32_MAX
from lagottosv.region import Region
from lagottosv.sv import SVCallBNDInfo

if force_python_enabled():
    _RustLeadStore = None
    _RustCoverage = None
else:
    try:
        from lagottosv._native import (
            RustCoverage as _RustCoverage,
            RustLeadStore as _RustLeadStore,
        )
    except ImportError:
        _RustLeadStore = None
        _RustCoverage = None

log = logging.getLogger(__name__)
UNSIGEND_SHORT = 'H'


@dataclass(slots=True)
class Lead:
    read_id: int = None  # or tuple[int, str, str] for phased reads, with (read_id, HP, PS)
    read_qname: str = None
    contig: str = None
    ref_start: int = None
    ref_end: int = None
    qry_start: int = None
    qry_end: int = None
    strand: str = None
    mapq: int = None
    nm: float = None
    source: str = None
    svtype: str = None
    svlen: Optional[int] = None
    seq: Optional[str] = None
    svtypes_starts_lens: list = None
    bnd_info: Optional[SVCallBNDInfo] = None
    hap: str = "0"
    phase_set: str = None
    is_sa: bool = False
    read_len: int = 0

    @classmethod
    def for_bnd(cls, read_id: int, read: pysam.AlignedSegment) -> Optional['Lead']:
        """
        Generate a Lead based on the supplementary alignment (SA tag) of the given read.
        """
        # determine side of supplementary alignment
        # only works properly for a single SA
        left = 0
        right = 0
        if read.cigartuples[0][0] in (pysam.CSOFT_CLIP, pysam.CHARD_CLIP):
            left = read.cigartuples[0][1]
        if read.cigartuples[-1][0] in (pysam.CSOFT_CLIP, pysam.CHARD_CLIP):
            right = read.cigartuples[-1][1]

        if left > right:
            ref_start = read.reference_start + 1
            is_first = False
        else:
            ref_start = read.reference_end
            is_first = True

        read_strand = "-" if read.is_reverse else "+"

        for sa in read.get_tag("SA").split(";"):
            if len(sa) > 0:
                refname, pos, strand, cigar, mapq, nm = sa.split(",")
                if read_strand == strand:  # fall back to legacy break analysis
                    return None

                pos_org = pos
                pos = int(pos) - 1  # position in SA tag is 1-based, convert to 0-based
                # determine left/right on SA based on cigar string
                try:
                    left, right, refspan, readspan = CIGAR_analyze(cigar)
                except Exception as e:
                    util.error(f"Malformed CIGAR '{cigar}' with pos {pos_org} of read '{read.query_name}' ({e}). Skipping.")
                    return None
                is_reverse = right > left
                if is_reverse:
                    if is_first:
                        mate_ref_start = pos + refspan
                    else:
                        mate_ref_start = pos + refspan
                else:
                    if is_first:
                        mate_ref_start = pos + 1
                    else:
                        if strand == read_strand:
                            mate_ref_start = pos + refspan
                        else:
                            mate_ref_start = pos + 2

                return cls(
                    read_id=read_id,
                    read_qname=read.query_name,
                    contig=read.reference_name,
                    ref_start=ref_start,
                    ref_end=ref_start,
                    qry_start=read.query_alignment_start,
                    qry_end=read.query_alignment_end,
                    strand="-" if read.is_reverse else "+",
                    mapq=read.mapping_quality,
                    nm=int(nm) if read.has_tag("NM") else None,
                    source="BND_SA",
                    svtype="BND",
                    svlen=0,
                    seq=None,
                    bnd_info=SVCallBNDInfo(
                        mate_contig=refname,
                        mate_ref_start=mate_ref_start,
                        is_first=is_first,
                        is_reverse=is_reverse,
                    )
                )

        return None

    def classify(self):
        """
        Determine a potentially more descriptive classification of this BND lead (e.g. INV)
        """
        if self.svtype != 'BND' or self.bnd_info is None:
            return




def CIGAR_analyze(cigar) -> tuple[int, int, int, int]:
    """
    Analyze CIGAR string to determine clips on start/end
    :returns 4-tuple of (clipping at the start, clipping at the end, refspan, readspan)
    """
    buf = ""
    readspan = 0
    refspan = 0
    clip_start = None
    clip = 0
    for c in cigar:
        if c.isnumeric():
            buf += c
        else:
            oplen = int(buf)
            h = False
            if c in "MIX=":
                readspan += oplen
                h = True
            if c in "MDX=N":
                refspan += oplen
                h = True
            if not h:
                if c in "SH":
                    if clip_start is None and readspan + refspan > 0:
                        clip_start = clip
                    clip += oplen
                else:
                    raise f"Unknown CIGAR operation: '{c}'"
            buf = ""
    if clip_start is None:
        clip_start = clip
    return clip_start, clip - clip_start, refspan, readspan


# Tuples are (add_read, add_ref, event, Δ coverage)
OPTAB = {
    pysam.CMATCH:     (1, 1, 0, 1),
    pysam.CEQUAL:     (1, 1, 0, 1),
    pysam.CDIFF:      (1, 1, 0, 1),
    pysam.CINS:       (1, 0, 1, 0),
    pysam.CDEL:       (0, 1, 1, 0),
    pysam.CREF_SKIP:  (0, 1, 0, 0),
    pysam.CSOFT_CLIP: (1, 0, 1, 0),
    pysam.CHARD_CLIP: (0, 0, 0, 0),
    pysam.CPAD:       (0, 0, 0, 0),
}


OPLIST = [(0, 0, 0, 0) for i in range(max(int(k) for k in OPTAB.keys()) + 1)]
for k, v in OPTAB.items():
    OPLIST[int(k)] = v


def get_cigar_indels(read: pysam.AlignedSegment, minoplen: int = 10) -> tuple[int, int, int, int]:
    """
    Counts the number of inserted and deleted bases in a read.
    """
    cins = pysam.CINS
    cdel = pysam.CDEL

    ins_sum = 0
    del_sum = 0
    large_ins_sum = 0
    large_del_sum = 0

    pos_read = 0
    pos_ref = read.reference_start
    for op, oplength in read.cigartuples:
        add_read, add_ref, event, _ = OPLIST[op]
        if event:
            if op == cins:
                ins_sum += oplength
                large_ins_sum += oplength if oplength > minoplen else 0
            elif op == cdel:
                del_sum += oplength
                large_del_sum += oplength if oplength > minoplen else 0
        pos_read += add_read * oplength
        pos_ref += add_ref * oplength

    return ins_sum, del_sum, large_ins_sum, large_del_sum


def read_itersplits(read_id, read, contig, config, read_nm, read_hap, read_ps) -> Iterator[Lead]:
    """
    Iterate over supplementary alignments of a primary read
    """
    # SA:refname,pos,strand,CIGAR,MAPQ,NM
    all_leads = []
    supps = [part.split(",") for part in read.get_tag("SA").split(";") if len(part) > 0]
    trace_read = config.dev_trace_read and read.query_name in config.dev_trace_read

    bridge_decoy_splits = bool(getattr(config, "bridge_decoy_splits", False))
    max_splits_limit = config.max_splits_base + config.max_splits_kb * (read.query_length / 1000.0)
    if bridge_decoy_splits:
        if len(supps) > 64:
            return
        n_main_supps = sum(1 for part in supps if len(part) > 0 and part[0] == contig)
        if n_main_supps > max_splits_limit:
            return
    else:
        if len(supps) > max_splits_limit:
            return

    if trace_read:
        print(f"[DEV_TRACE_READ] [0c/4] [LeadProvider.read_itersplits] [{read.query_name}] passed max_splits check")

    if read.is_reverse:
        qry_start = read.query_length - read.query_alignment_end
    else:
        qry_start = read.query_alignment_start

    curr_lead = Lead(read_id,
                     read.query_name,
                     contig,
                     read.reference_start,
                     read.reference_start + read.reference_length,
                     qry_start,
                     qry_start + read.query_alignment_length,
                     "-" if read.is_reverse else "+",
                     read.mapping_quality,
                     read_nm,
                     "SPLIT_PRIM",
                     "?",
                     hap=str(read_hap), phase_set=str(read_ps), is_sa=read.is_supplementary)
    all_leads.append(curr_lead)

    # unterschied zu _bnd: alle supplementary alignments werden verarbeitet
    for refname, pos, strand, cigar, mapq, nm in supps:
        mapq = int(mapq)

        is_rev = (strand == "-")

        try:
            readstart_fwd, readstart_rev, refspan, readspan = CIGAR_analyze(cigar)
        except Exception as e:
            util.error(f"Malformed CIGAR '{cigar}' with pos {pos} of read '{read.query_name}' ({e}). Skipping.")
            return

        pos_zero = int(pos) - 1
        split_qry_start = readstart_rev if is_rev else readstart_fwd

        all_leads.append(Lead(read_id,
                              read.query_name,
                              refname,
                              pos_zero,
                              pos_zero + refspan,
                              split_qry_start,
                              split_qry_start + readspan,
                              strand,
                              mapq,
                              read_nm,
                              "SPLIT_SUP",
                              "?",
                              hap=str(read_hap), phase_set=str(read_ps), is_sa=read.is_supplementary))

    if trace_read:
        print(f"[DEV_TRACE_READ] [0c/4] [LeadProvider.read_itersplits] [{read.query_name}] all_leads: {all_leads}")

    all_leads = sv.classify_splits(read, all_leads, config, contig)

    if trace_read:
        print(f"[DEV_TRACE_READ] [0c/4] [LeadProvider.read_itersplits] [{read.query_name}] "
              f"classify_splits(all_leads): {all_leads}")

    """
    if config.dev_trace_read != False:
        print(read.query_name)
        if read.query_name in config.dev_trace_read:
            for lead_i, lead in enumerate(all_leads):
                for svtype, svstart, arg in lead.svtypes_starts_lens:
                    min_mapq=min(lead.mapq,all_leads[max(0,lead_i-1)].mapq)
                    keep=True
                    if not config.dev_keep_lowqual_splits and min_mapq < config.mapq:
                        keep=False
                    print(f"[DEV_TRACE_READ] [REPORT_LEAD_SPLIT] Splits identified from read {read.read_id}")
    """

    seen_split_events = set() if bridge_decoy_splits else None
    for lead_i, lead in enumerate(all_leads):
        for item in lead.svtypes_starts_lens:
            if len(item) == 4:
                svtype, svstart, arg, partner_mapq = item
                min_mapq = min(lead.mapq, partner_mapq)
            else:
                svtype, svstart, arg = item
                min_mapq = min(lead.mapq, all_leads[max(0, lead_i - 1)].mapq)
            if not config.dev_keep_lowqual_splits and min_mapq < config.mapq:
                continue

            if seen_split_events is not None:
                ev_key = (svtype, arg is None, lead.contig, svstart, None if svtype == "BND" else arg)
                if ev_key in seen_split_events:
                    continue
                seen_split_events.add(ev_key)

            if svtype == "BND":
                bnd = Lead(read_id=lead.read_id,
                           read_qname=lead.read_qname,
                           contig=lead.contig,
                           ref_start=svstart,
                           ref_end=svstart,
                           qry_start=lead.qry_start,
                           qry_end=lead.qry_end,
                           strand=lead.strand,
                           mapq=lead.mapq,
                           nm=lead.nm,
                           source=lead.source,
                           svtype=svtype,
                           svlen=config.bnd_cluster_length,
                           seq=None,
                           hap=str(read_hap), phase_set=str(read_ps), is_sa=read.is_supplementary)
                bnd.bnd_info = arg
                yield bnd

            elif svtype != "NOSV":
                svlen = arg

                yield Lead(read_id=lead.read_id,
                           read_qname=lead.read_qname,
                           contig=lead.contig,
                           ref_start=svstart,
                           ref_end=svstart + svlen if svlen is not None and svtype != "INS" else svstart,
                           qry_start=lead.qry_start,
                           qry_end=lead.qry_end,
                           strand=lead.strand,
                           mapq=lead.mapq,
                           nm=lead.nm,
                           source=lead.source,
                           svtype=svtype,
                           svlen=svlen,
                           seq=lead.seq if svtype == "INS" else None,
                           hap=str(read_hap), phase_set=str(read_ps), is_sa=read.is_supplementary)


class LeadProvider:
    coverage: np.ndarray

    def __init__(self, config, read_id_offset, contig: str):
        self.config = config

        self._leadtab = {}
        self._leadtab_materialized = False
        self.leadcounts: dict[str, int] = {}
        self.leadhapcount: dict[str, dict[int, array.array]] = {}

        for svtype in sv.ALL_TYPES:
            self._leadtab[svtype] = {}
            self.leadcounts[svtype] = 0
            self.leadhapcount[svtype] = {}
        self.leadhapcount["REF"] = {}  # we need to count the haps in ref too,
        self._hap_ref_starts = (array.array("i"), array.array("i"), array.array("i"))
        self._hap_ref_ends = (array.array("i"), array.array("i"), array.array("i"))
        self._hap_ref_start_chunks = ([], [], [])
        self._hap_ref_end_chunks = ([], [], [])
        self._hap_ref_sorted = None
        self._hap_ref_dirty = False
        self._cached_ref_n_runs = None
        self._rust_store = None

        self.covrtab_fwd = {}
        self.covrtab_rev = {}
        self.covrtab_min_bin = None

        self.read_id = read_id_offset
        self.read_count = 0

        self.contig = contig
        self.start = None
        self.end = None

        self.overflow = 0

    @property
    def leadtab(self):
        if self._rust_store is not None and not self._leadtab_materialized:
            self._leadtab = self._rust_store.materialize_leadtab(Lead, SVCallBNDInfo)
            self._leadtab_materialized = True
        return self._leadtab

    @leadtab.setter
    def leadtab(self, value):
        self._leadtab = value
        self._leadtab_materialized = True

    def _record_hap_ref_interval(self, hp_index, pos_leadtab, end_leadtab, step):
        if 0 <= hp_index <= 2 and end_leadtab <= INT32_MAX:
            if end_leadtab > pos_leadtab:
                self._hap_ref_starts[hp_index].append(pos_leadtab)
                self._hap_ref_ends[hp_index].append(end_leadtab)
                self._hap_ref_dirty = True
        else:
            self.record_hap_ref(hp_index, pos_leadtab, end_leadtab, step)

    def _record_hap_ref_bulk(self, hp_index: int, starts: np.ndarray, ends: np.ndarray) -> None:
        if len(starts) == 0:
            return
        if 0 <= hp_index <= 2:
            self._hap_ref_start_chunks[hp_index].append(np.asarray(starts, dtype=np.int32))
            self._hap_ref_end_chunks[hp_index].append(np.asarray(ends, dtype=np.int32))
            self._hap_ref_dirty = True

    def query_hap_ref_bins(self, seeds):
        if not seeds:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty, empty
        if self._rust_store is not None:
            r0, r1, r2 = self._rust_store.query_hap_ref_bins([int(s) for s in seeds])
            return (
                np.asarray(r0, dtype=np.int64),
                np.asarray(r1, dtype=np.int64),
                np.asarray(r2, dtype=np.int64),
            )
        if self._hap_ref_sorted is None or self._hap_ref_dirty:
            prev_sorted = self._hap_ref_sorted
            sorted_haps = []
            for h in range(3):
                sb = self._hap_ref_starts[h]
                eb = self._hap_ref_ends[h]
                sc = self._hap_ref_start_chunks[h]
                ec = self._hap_ref_end_chunks[h]
                prev_sa, prev_ea = prev_sorted[h] if prev_sorted is not None else (None, None)
                if len(sb) or sc:
                    s_parts = []
                    e_parts = []
                    if prev_sa is not None and len(prev_sa) > 0:
                        s_parts.append(prev_sa)
                        e_parts.append(prev_ea)
                    if len(sb):
                        s_parts.append(np.frombuffer(sb, dtype=np.int32).copy())
                        e_parts.append(np.frombuffer(eb, dtype=np.int32).copy())
                    if sc:
                        s_parts.extend(sc)
                        e_parts.extend(ec)
                    if len(s_parts) == 1:
                        sa = s_parts[0]
                        ea = e_parts[0]
                    else:
                        sa = np.concatenate(s_parts)
                        ea = np.concatenate(e_parts)
                    sa.sort()
                    ea.sort()
                    sorted_haps.append((sa, ea))
                elif prev_sa is not None:
                    sorted_haps.append((prev_sa, prev_ea))
                else:
                    empty32 = np.empty(0, dtype=np.int32)
                    sorted_haps.append((empty32, empty32))
            self._hap_ref_sorted = tuple(sorted_haps)
            self._hap_ref_starts = (array.array("i"), array.array("i"), array.array("i"))
            self._hap_ref_ends = (array.array("i"), array.array("i"), array.array("i"))
            self._hap_ref_start_chunks = ([], [], [])
            self._hap_ref_end_chunks = ([], [], [])
            self._hap_ref_dirty = False

        seeds_arr = np.asarray(seeds, dtype=np.int64)
        out = []
        for h in range(3):
            sa, ea = self._hap_ref_sorted[h]
            if len(sa):
                cnt = np.searchsorted(sa, seeds_arr, side="right") - np.searchsorted(ea, seeds_arr, side="right")
                np.minimum(cnt, 65535, out=cnt)
                out.append(cnt)
            else:
                out.append(np.zeros(len(seeds_arr), dtype=np.int64))

        manual_ref = self.leadhapcount["REF"]
        if manual_ref:
            for idx, seed in enumerate(seeds):
                if seed in manual_ref:
                    arr = manual_ref[seed]
                    for h in range(3):
                        v = int(out[h][idx]) + int(arr[h])
                        out[h][idx] = 65535 if v > 65535 else v
        return out[0], out[1], out[2]

    def record_hap_ref(self, hp_index, pos_leadtab, end_leadtab, step):
        leadtab_hapc = self.leadhapcount["REF"]
        for this_pos in range(pos_leadtab, end_leadtab, step):
            if this_pos in leadtab_hapc:
                try:
                    leadtab_hapc[this_pos][hp_index] += 1
                except OverflowError:
                    self.overflow += 1
                    log.debug(f'Overflow for haplotype ref count at position {this_pos} for {hp_index}')
            else:
                leadtab_hapc[this_pos] = array.array(UNSIGEND_SHORT, 3*[0])
                leadtab_hapc[this_pos][hp_index] = 1

    def record_lead(self, ld, pos_leadtab) -> None:
        leadtab_svtype = self._leadtab[ld.svtype]
        leadtab_hapc = self.leadhapcount[ld.svtype]
        hp_index = int(ld.hap)
        if pos_leadtab in leadtab_svtype:
            leadtab_svtype[pos_leadtab].append(ld)
            lead_count = len(leadtab_svtype[pos_leadtab])
            if lead_count > self.config.consensus_max_reads_bin:
                ld.seq = None
            try:
                leadtab_hapc[pos_leadtab][hp_index] += 1
            except OverflowError:
                self.overflow += 1
                log.debug(f'Overflow for haplotype lead count for lead svtype {ld.svtype} at position {pos_leadtab} for {hp_index}')
        else:
            leadtab_svtype[pos_leadtab] = [ld]
            leadtab_hapc[pos_leadtab] = array.array(UNSIGEND_SHORT, 3*[0])
            leadtab_hapc[pos_leadtab][hp_index] = 1
        self.leadcounts[ld.svtype] += 1

    def _mask_N_coverage(self, regions: list[Region] = None) -> None:
        """
        Mask coverage with 0 for regions with N in the reference
        """
        if self.config.reference:
            start = time.monotonic()
            from lagottosv.coverage_engine import clip_n_runs_to_regions, scan_reference_n_runs
            try:
                if self._cached_ref_n_runs is not None:
                    n_s, n_e = self._cached_ref_n_runs
                    n_s, n_e = clip_n_runs_to_regions(n_s, n_e, regions, len(self.coverage))
                else:
                    n_s, n_e = scan_reference_n_runs(self.config.reference, self.contig, regions=regions)
                if hasattr(self.coverage, "set_n_runs"):
                    self.coverage.set_n_runs(n_s, n_e)
                else:
                    for ns, ne in zip(n_s.tolist(), n_e.tolist()):
                        self.coverage[ns:ne] = 0
            except Exception as e:
                logging.warning(f'Unable to mask N regions in coverage vector, reference could not be fetched: {e}', exc_info=True)
            else:
                log.debug(f'Masking coverage with {self.config.reference} reference (elapsed: {time.monotonic() - start:.2f}s)')

    def build_leadtab(self, regions: list[Region], bam, contig_length: Optional[int] = None, bgzf_threads: int = 1):
        assert (self.start is None)
        assert (self.end is None)

        externals = []
        ld_binsize = self.config.cluster_binsize
        from lagottosv.coverage_engine import RustCoverageView, SparseIntervalCoverage

        is_bam_path = isinstance(bam, (str, os.PathLike))
        if contig_length is None:
            if is_bam_path:
                with pysam.AlignmentFile(os.fspath(bam), getattr(self.config, "input_mode", "rb")) as _af:
                    contig_length = _af.get_reference_length(self.contig)
            else:
                contig_length = bam.get_reference_length(self.contig)

        within_int32 = contig_length <= INT32_MAX

        bam_path_for_rust: Optional[str] = None
        if is_bam_path and not getattr(self.config, "input_is_cram", False):
            bam_path_for_rust = os.fspath(bam)
        elif (
            isinstance(bam, pysam.AlignmentFile)
            and getattr(bam, "is_bam", False)
            and not getattr(bam, "is_cram", False)
        ):
            raw_fn = getattr(bam, "filename", None)
            if raw_fn:
                bam_path_for_rust = (
                    raw_fn.decode("utf-8") if isinstance(raw_fn, (bytes, bytearray)) else str(raw_fn)
                )

        use_rust_extract = (
            within_int32
            and not force_python_enabled()
            and _RustLeadStore is not None
            and _RustCoverage is not None
            and not self.config.dev_trace_read
            and not getattr(self.config, "input_is_cram", False)
            and bam_path_for_rust is not None
        )

        if use_rust_extract:
            int64_max = (1 << 63) - 1
            if isinstance(self.read_id, bool) or not isinstance(self.read_id, int):
                raise TypeError(f"lead_provider.read_id must be an int, got {type(self.read_id).__name__}")
            if self.read_id < 0 or self.read_id >= int64_max:
                raise OverflowError(
                    f"lead_provider.read_id={self.read_id} is outside signed int64 headroom [0, {int64_max})"
                )
            if isinstance(self.read_count, bool) or not isinstance(self.read_count, int):
                raise TypeError(f"lead_provider.read_count must be an int, got {type(self.read_count).__name__}")
            if self.read_count < 0 or self.read_count >= int64_max:
                raise OverflowError(
                    f"lead_provider.read_count={self.read_count} is outside signed int64 headroom [0, {int64_max})"
                )

            rust_cov = _RustCoverage(int(contig_length))
            self.coverage = RustCoverageView(rust_cov)
            store = _RustLeadStore(self.contig, int(contig_length), int(self.read_id))
            skip_single_breaks = (
                self.config.snf is None
                and not self.config.dev_output_candidates
                and not self.config.dev_dump_clusters
                and not self.config.dev_trace_read
            )
            excl_flags = (
                int(self.config.exclude_flags)
                if self.config.exclude_flags is not None
                else None
            )

            for region in regions:
                if self.contig != region.contig:
                    raise Exception(
                        f"Region contig '{region.contig}' does not match LeadProvider contig '{self.contig}'"
                    )

                self.start = region.start if self.start is None else min(region.start, self.start)
                self.end = region.end if self.end is None else max(region.start, self.end)
                self.covrtab_min_bin = int(self.start / self.config.coverage_binsize) * self.config.coverage_binsize

                warnings = store.scan_region(
                    bam_path_for_rust,
                    region.contig,
                    int(region.start),
                    int(region.end),
                    rust_cov,
                    bool(self.config.qc_nm_measure),
                    bool(self.config.phase),
                    int(self.config.mapq),
                    int(self.config.min_alignment_length),
                    excl_flags,
                    int(ld_binsize),
                    int(self.config.minsvlen_screen),
                    float(self.config.long_ins_length),
                    int(self.config.dev_seq_cache_maxlen),
                    bool(self.config.detect_large_ins),
                    float(self.config.max_splits_base),
                    float(self.config.max_splits_kb),
                    bool(getattr(self.config, "bridge_decoy_splits", False)),
                    bool(self.config.dev_keep_lowqual_splits),
                    int(self.config.consensus_max_reads_bin),
                    bool(skip_single_breaks),
                    int(bgzf_threads) if bgzf_threads and bgzf_threads > 1 else 1,
                )
                for msg in warnings:
                    util.error(msg)

                self.read_id = store.read_id
                self.read_count = store.read_count
                self.overflow = store.overflow
                self.leadcounts.update(store.leadcounts())
                self.config.average_regional_nm = store.average_regional_nm
                self.config.qc_nm_threshold = store.average_regional_nm
                log.debug(f"Processed {self.read_count} reads in region {region.contig}:{region.start}-{region.end}")

            if self.overflow > 0:
                log.warning(f"Overflow for haplotype counts occurred {self.overflow} times in contig {self.contig}")

            self._rust_store = store
            externals.extend(store.materialize_externals(Lead, SVCallBNDInfo))
            self._mask_N_coverage(regions)
            return externals

        if within_int32:
            self.coverage = SparseIntervalCoverage(contig_length)
        else:
            log.warning(
                f"Contig '{self.contig}' length ({contig_length}) exceeds INT32_MAX ({INT32_MAX}); "
                f"using dense uint16 coverage and pure-Python lead extraction."
            )
            self.coverage = np.zeros(contig_length, dtype=np.uint16)

        opened_af = None
        if is_bam_path:
            open_kwargs = {"require_index": True}
            if getattr(self.config, "input_is_cram", False) and self.config.reference is not None:
                open_kwargs["reference_filename"] = self.config.reference
            if bgzf_threads and bgzf_threads > 1:
                open_kwargs["threads"] = int(bgzf_threads)
            opened_af = pysam.AlignmentFile(os.fspath(bam), getattr(self.config, "input_mode", "rb"), **open_kwargs)
            bam_handle = opened_af
        else:
            bam_handle = bam

        try:
            for region in regions:
                if self.contig != region.contig:
                    raise Exception(
                        f"Region contig '{region.contig}' does not match LeadProvider contig '{self.contig}'"
                    )

                self.start = region.start if self.start is None else min(region.start, self.start)
                self.end = region.end if self.end is None else max(region.start, self.end)
                self.covrtab_min_bin = int(self.start / self.config.coverage_binsize) * self.config.coverage_binsize

                for ld in self.iter_region(bam_handle, region):
                    ld_contig, ld_ref_start = ld.contig, ld.ref_start

                    if region.contig == ld_contig and region.start <= ld_ref_start < region.end:
                        pos_leadtab = int(ld_ref_start / ld_binsize) * ld_binsize
                        self.record_lead(ld, pos_leadtab)
                    else:
                        externals.append(ld)
        finally:
            if opened_af is not None:
                opened_af.close()

        self._mask_N_coverage(regions)

        return externals

    def iter_region(self, bam, region: Region):
        qc_nm = self.config.qc_nm_measure
        phase = self.config.phase
        advanced_tags = qc_nm or phase
        mapq_min = self.config.mapq
        alen_min = self.config.min_alignment_length
        exclude_flags = self.config.exclude_flags
        nm_sum = 0
        nm_count = 0
        trace_read = self.config.dev_trace_read
        ld_binsize = self.config.cluster_binsize
        skip_single_breaks = (
            self.config.snf is None
            and not self.config.dev_output_candidates
            and not self.config.dev_dump_clusters
            and not trace_read
        )
        cov_add = self.coverage.add_interval if hasattr(self.coverage, "add_interval") else None

        read_mq20 = 0
        read: pysam.AlignedSegment
        read_iter = bam.fetch(region.contig, region.start, region.end, until_eof=False)

        for read in read_iter:
            if trace_read:
                if read.query_name in trace_read:
                    print(f"[DEV_TRACE_READ] [0b/4] [LeadProvider.iter_region] [{region}] [{read.query_name}] "
                          f"has been fetched and is entering pre-filtering")

            alen = read.query_alignment_length
            if read.mapping_quality < mapq_min or read.is_secondary or alen < alen_min:
                continue

            if exclude_flags is not None:
                if read.flag & exclude_flags:
                    continue

            ref_start = read.reference_start
            if ref_start < region.start or ref_start >= region.end:
                continue

            hp = read.get_tag("HP") if read.has_tag("HP") else 0
            ps = read.get_tag("PS") if read.has_tag("PS") else "NULL"

            self.read_id += 1
            self.read_count += 1
            ref_end = read.reference_end
            if cov_add is not None:
                cov_add(ref_start, ref_end)
            else:
                self.coverage[ref_start:ref_end] += 1

            has_sa = read.has_tag("SA")
            use_clips = self.config.detect_large_ins and not read.is_supplementary and not has_sa

            nm = -1
            curr_read_id = self.read_id
            if advanced_tags:
                if qc_nm or True:  # always save
                    if read.has_tag("NM"):
                        nm_raw = read.get_tag("NM")
                        ins_sum, del_sum, *large_op = get_cigar_indels(read)
                        # NOTE: previously all INS/DEL events sizes were summed up and removed from NM (nm_adj)
                        #       now only those above a given threshold (default = 10 bases)
                        nm = (nm_raw - sum(large_op)) / float(alen + 1)
                        nm_sum += nm
                        nm_count += 1
                        # nm_adj = (nm_raw - (ins_sum + del_sum))
                        # nm_adj_ratio = nm_adj / float(read.query_alignment_length + 1)
                        # nm = nm_adj_ratio

            if trace_read:
                if read.query_name in trace_read:
                    print(f"[DEV_TRACE_READ] [0b/4] [LeadProvider.iter_region] [{region}] [{read.query_name}] "
                          f"passed pre-filtering (whole-read), begin to extract leads")

            # Extract small indels and record coverage for this read
            for lead in self.read_iterindels(
                curr_read_id, read, region.contig, use_clips, read_nm=nm, read_hap=hp, read_ps=ps,
                skip_single_breaks=skip_single_breaks, reg_start=region.start, reg_end=region.end,
            ):
                if trace_read:
                    if read.query_name in trace_read:
                        print(f"[DEV_TRACE_READ] [1/4] [leadprov.read_iterindels] [{region}] [{read.query_name}] "
                              f"new lead: {lead}")
                yield lead

            # Extract read splits
            if has_sa:
                # New version for BNDs:
                if lead := Lead.for_bnd(curr_read_id, read):
                    yield lead

                # Old version for everything else:
                # TODO: may yield duplicates of events called as generic BNDs on top
                if not read.is_supplementary:
                    if trace_read:
                        if trace_read == read.query_name:
                            print(f"[DEV_TRACE_READ] [1/4] [leadprov.read_itersplits] [{region}] [{read.query_name}] is entering read_itersplits")
                    for lead in read_itersplits(
                            curr_read_id, read, region.contig, self.config, read_nm=nm, read_hap=hp, read_ps=ps
                    ):
                        if trace_read:
                            if read.query_name in trace_read:
                                print(f"[DEV_TRACE_READ] [1/4] [leadprov.read_itersplits] [{region}] [{read.query_name}] new lead: {lead}")
                        yield lead
                read_mq20 += 1 if read.mapping_quality >= self.config.mapq else 0

            # we record counts for each lead-tab for all haplotype count appearances
            pos_leadtab = int(ref_start / ld_binsize) * ld_binsize
            end_leadtab = int(ref_end / ld_binsize) * ld_binsize
            if region.start <= ref_start < region.end:
                self._record_hap_ref_interval(hp, pos_leadtab, end_leadtab, ld_binsize)

        log.debug(f'Processed {self.read_count} reads in region {region.contig}:{region.start}-{region.end}')
        if self.overflow > 0:
            log.warning(f'Overflow for haplotype counts occurred {self.overflow} times in contig {region.contig}')

        self.config.average_regional_nm = nm_sum / float(max(1, nm_count))
        self.config.qc_nm_threshold = self.config.average_regional_nm

        # print(f"Contig {contig} avg. regional NM={self.config.average_regional_nm},
        # threshold={self.config.qc_nm_threshold}")

    def read_iterindels(self, read_id: int, read, contig, use_clips, read_nm, read_hap, read_ps,
                        skip_single_breaks: bool = False, reg_start: int = None, reg_end: int = None) -> Iterator[Lead]:
        """
        Extracts Leads from insertions/deletions.
        """
        config = self.config
        minsvlen = config.minsvlen_screen
        longinslen = config.long_ins_length / 2.0
        seq_cache_maxlen = config.dev_seq_cache_maxlen
        qname = read.query_name
        mapq = read.mapping_quality
        strand = "-" if read.is_reverse else "+"
        CINS = pysam.CINS  # noqa lowercase
        CDEL = pysam.CDEL  # noqa lowercase
        CSOFT_CLIP = pysam.CSOFT_CLIP  # noqa lowercase
        CHARD_CLIP = pysam.CHARD_CLIP

        pos_read = 0
        ref_start = read.reference_start
        pos_ref = ref_start
        read_len = read.query_alignment_length  # or read.infer_read_length()

        for op, oplength in read.cigartuples:
            add_read, add_ref, event, dcov = OPLIST[op]
            if event and oplength >= minsvlen:
                if op == CINS:
                    yield Lead(read_id,
                               qname,
                               contig,
                               pos_ref,
                               pos_ref,
                               pos_read,
                               pos_read + oplength,
                               strand,
                               mapq,
                               read_nm,
                               "INLINE",
                               "INS",
                               oplength,
                               seq=read.query_sequence[pos_read:pos_read + oplength] if oplength <= seq_cache_maxlen else None,
                               hap=str(read_hap), phase_set=str(read_ps), is_sa=read.is_supplementary, read_len=read_len)
                elif op == CDEL:
                    yield Lead(read_id,
                               qname,
                               contig,
                               pos_ref + oplength,
                               pos_ref,
                               pos_read,
                               pos_read,
                               strand,
                               mapq,
                               read_nm,
                               "INLINE",
                               "DEL",
                               -oplength,
                               hap=str(read_hap), phase_set=str(read_ps), is_sa=read.is_supplementary, read_len=read_len)
                elif use_clips and op == CSOFT_CLIP and oplength >= longinslen:
                    yield Lead(read_id,
                               qname,
                               contig,
                               pos_ref,
                               pos_ref,
                               pos_read,
                               pos_read + oplength,
                               strand,
                               mapq,
                               read_nm,
                               "INLINE",
                               "INS",
                               None,
                               seq=None,
                               hap=str(read_hap), phase_set=str(read_ps), is_sa=read.is_supplementary, read_len=read_len)
                elif op in (CSOFT_CLIP, CHARD_CLIP):
                    if skip_single_breaks:
                        if reg_start is None or (reg_start <= pos_ref < reg_end):
                            self.leadcounts["SINGLE_LEFT" if pos_ref == ref_start else "SINGLE_RIGHT"] += 1
                    else:
                        yield Lead(read_id,
                                   qname,
                                   contig,
                                   pos_ref,
                                   pos_ref,
                                   pos_read,
                                   pos_read + oplength,
                                   strand,
                                   mapq,
                                   read_nm,
                                   "INLINE",
                                   "SINGLE_LEFT" if pos_ref == ref_start else "SINGLE_RIGHT",
                                   0,
                                   seq=None,
                                   hap=str(read_hap), phase_set=str(read_ps), is_sa=read.is_supplementary, read_len=read_len)

            pos_read += add_read * oplength
            pos_ref += add_ref * oplength

    def dev_leadtab_filename(self, contig, start, end):
        scriptloc = os.path.dirname(os.path.realpath(sys.argv[0]))
        if self.config.dev_cache_dir is None:
            cache_dir = f"{scriptloc}/cache"
        else:
            cache_dir = self.config.dev_cache_dir
        return f"{cache_dir}/{os.path.basename(self.config.input)}_{contig}_{start}_{end}.pickle"
