#!/usr/bin/env python3
#
# Sniffles2
# A fast structural variant caller for long-read sequencing data
#
# Created:     27.08.2021
# Author:      Moritz Smolka
# Maintainer:  Hermann Romanek
# Contact:     sniffles@romanek.at
#
import copy
import gc
import gzip
import logging
import math
import multiprocessing
import os
import pickle
import threading
import time
from collections import deque
from dataclasses import dataclass
from typing import Optional, Union, Callable, TYPE_CHECKING

import pysam

from lagottosv import cluster
from lagottosv import leadprov
from lagottosv import postprocessing
from lagottosv import snf
from lagottosv import sv
from lagottosv._version import force_python_enabled
from lagottosv.region import Region
from lagottosv.result import Result, ErrorResult, CallResult, GenotypeResult, CombineResult
from lagottosv.snfp import PopulationSNF
from lagottosv.local_asm import LocalAsm

if TYPE_CHECKING:
    from lagottosv.config import SnifflesConfig
    from lagottosv.util import UnresolvedReferenceRegions


log = logging.getLogger(__name__)

# Read-only copy-on-write tandem repeat registry populated before fork()
_SHARED_TANDEM_REPEATS: dict[str, list] = {}


def estimate_memory_model(
    config: 'SnifflesConfig',
    contig_mapped: dict[str, int],
    contig_lengths: list[tuple[str, int]],
    requested_workers: int,
    use_thread_pool: bool = False,
) -> dict[str, float | int]:
    """
    Unified-memory footprint estimator calibrated on Apple Silicon M5 Pro.

    Predicts physical footprint (MiB):
      M_total(W) = M_parent + W * (M_worker_base + M_reads + M_cram + M_snf)
    """
    max_mapped = max((contig_mapped.get(c, 0) for c, _ in contig_lengths), default=0)
    max_len_mb = max((clen / 1_000_000.0 for _, clen in contig_lengths), default=0.0)

    if use_thread_pool and config.mode in ("call_sample", "genotype_vcf"):
        parent_mib = 56.0 + (8.0 if getattr(config, "reference", None) else 0.0)
        worker_base_mib = 12.0
        cram_cache_mib = 0.0
        snf_overhead_mib = 35.0 if getattr(config, "snf", None) is not None else 0.0
        if max_mapped > 0:
            # Compact 48-byte Rust leads + 32-byte ReadMeta + streamed 1024-call finalization
            reads_mib = min(220.0, 0.00022 * max_mapped)
        else:
            reads_mib = min(220.0, 0.20 * max_len_mb)
    else:
        parent_mib = 72.0 + (8.0 if getattr(config, "reference", None) else 0.0)
        worker_base_mib = 48.0
        cram_cache_mib = 320.0 if getattr(config, "input_is_cram", False) else 0.0
        snf_overhead_mib = 55.0 if getattr(config, "snf", None) is not None else 0.0
        if config.mode == "combine":
            n_samples = len(getattr(config, "snf_input_info", []) or [])
            reads_mib = min(300.0, 4.0 + 0.5 * n_samples)
        elif max_mapped > 0:
            # ~0.8 KiB/mapped read empirically calibrated on 30x HiFi JF1_chr1 (322,541 reads -> 258 MiB)
            reads_mib = min(300.0, 0.0008 * max_mapped)
        else:
            # CRAM fallback where bam_in.mapped == 0: ~0.6 MiB per Mb of largest contig
            reads_mib = min(300.0, 0.6 * max_len_mb)

    worker_est_mib = worker_base_mib + reads_mib + cram_cache_mib + snf_overhead_mib
    budget_bytes = getattr(config, "memory_budget", None)
    if budget_bytes is not None:
        budget_mib = budget_bytes / 1048576.0
        avail_for_workers = max(0.0, budget_mib - parent_mib)
        max_workers = max(1, int(avail_for_workers // worker_est_mib))
    else:
        budget_mib = 0.0
        max_workers = max(1, requested_workers)

    effective_workers = max(1, min(requested_workers, max_workers)) if requested_workers > 0 else 0
    predicted_peak_mib = parent_mib + effective_workers * worker_est_mib
    return {
        "parent_mib": round(parent_mib, 2),
        "worker_est_mib": round(worker_est_mib, 2),
        "budget_mib": round(budget_mib, 2),
        "max_workers_by_budget": max_workers,
        "effective_workers": effective_workers,
        "predicted_peak_mib": round(predicted_peak_mib, 2),
    }


@dataclass
class Task:
    """
    A task is a generic unit of work sent to a child process to be worked on in parallel. Must be pickleable.
    """
    id: int
    sv_id: int
    contig: str
    start: int
    end: int
    config: 'SnifflesConfig'
    assigned_process_id: Optional[int] = None
    lead_provider: leadprov.LeadProvider = None
    bam: object = None
    tandem_repeats: list = None
    genotype_svs: list = None
    regions: list[Region] = None
    bgzf_threads: int = 1
    use_shared_tr: bool = False
    contig_length: Optional[int] = None
    _logger = None
    result: Result = None

    def __str__(self):
        return f'Task #{self.id}'

    @property
    def logger(self) -> logging.Logger:
        if self._logger is None:
            self._logger = logging.getLogger(f'lagottosv.progress')

        return self._logger

    @property
    def done(self) -> bool:
        return self.result is not None

    @property
    def success(self) -> bool:
        return self.done and not self.result.error

    def add_result(self, result: Result) -> None:
        self.result = result

    def execute(self, worker: 'SnifflesWorker' = None) -> Optional[Result]:
        """
        Execute this Task, returning a Result object
        :param worker is the worker executing this task
        """
        raise NotImplemented

    def build_leadtab(self):
        assert (self.lead_provider is None)

        config = self.config
        bgzf_threads = self.bgzf_threads if self.bgzf_threads and self.bgzf_threads > 1 else 1
        regions = self.regions if self.regions else [Region(self.contig, self.start, self.end)]

        use_rust_bam = (
            not getattr(config, "input_is_cram", False)
            and not force_python_enabled()
            and leadprov._RustLeadStore is not None
            and not config.dev_trace_read
            and (self.contig_length is None or self.contig_length <= leadprov.INT32_MAX)
        )

        self.lead_provider = leadprov.LeadProvider(config, self.id * config.task_read_id_offset_mult, self.contig)
        self.lead_provider._cached_ref_n_runs = getattr(self, "_prefetched_ref_n_runs", None)

        if use_rust_bam:
            try:
                externals = self.lead_provider.build_leadtab(
                    regions,
                    config.input,
                    contig_length=self.contig_length,
                    bgzf_threads=bgzf_threads,
                )
            finally:
                self.lead_provider._cached_ref_n_runs = None
            return externals, self.lead_provider.read_count

        open_kwargs = {"require_index": True}
        if config.input_is_cram and config.reference is not None:
            open_kwargs["reference_filename"] = config.reference
        if bgzf_threads > 1:
            open_kwargs["threads"] = bgzf_threads

        self.bam = pysam.AlignmentFile(config.input, config.input_mode, **open_kwargs)
        try:
            externals = self.lead_provider.build_leadtab(
                regions,
                self.bam,
                contig_length=self.contig_length,
                bgzf_threads=bgzf_threads,
            )
        finally:
            self.lead_provider._cached_ref_n_runs = None
            self.bam.close()
            self.bam = None
        return externals, self.lead_provider.read_count

    def call_candidates(self, keep_qc_fails, config) -> list[sv.SVCall]:
        candidates = []
        tr = self.tandem_repeats
        if tr is None and self.use_shared_tr:
            tr = _SHARED_TANDEM_REPEATS.get(self.contig)
        release_non_ins = (config.snf is None and not config.dev_output_candidates and not config.dev_dump_clusters)
        rust_store = getattr(self.lead_provider, "_rust_store", None)
        for svtype in sv.ALL_TYPES:
            if release_non_ins and svtype in sv.SINGLE_TYPES:
                if rust_store is not None:
                    if not rust_store.has_leads(svtype):
                        continue
                elif not self.lead_provider.leadtab[svtype]:
                    continue
            for svcluster in cluster.resolve(svtype, self.lead_provider, config, tr):
                traced_reads = []
                svcluster.get_sa_count()
                for svcall in sv.call_from(svcluster, config, keep_qc_fails, self):
                    if config.dev_trace_read:
                        cluster_has_read = False
                        for ld in svcluster.leads:
                            if ld.read_qname in config.dev_trace_read:
                                cluster_has_read = True
                                traced_reads.append(ld.read_qname)
                        if cluster_has_read:
                            traced_reads_str = ",".join(traced_reads)
                            svcall_copy = copy.deepcopy(svcall)
                            svcall_copy.postprocess = None
                            print(f"[DEV_TRACE_READ] [3/4] [Task.call_candidates] Read {traced_reads_str} -> Cluster "
                                  f"{svcluster.id} -> preliminary SVCall {svcall_copy}")
                    candidates.append(svcall)
            if release_non_ins:
                if rust_store is not None:
                    if svtype == "INS":
                        rust_store.drop_ins_sequences()
                    elif svtype == "DUP":
                        rust_store.drop_svtype("DUP")
                        rust_store.drop_svtype("INS")
                    else:
                        rust_store.drop_svtype(svtype)
                elif svtype != "INS":
                    self.lead_provider.leadtab[svtype].clear()
                    self.lead_provider.leadhapcount[svtype].clear()

        self.coverage_average_total = postprocessing.coverage(candidates, self.lead_provider, config=config)
        return candidates

    def finalize_candidates(self, candidates: list['sv.SVCall'], keep_qc_fails, config):
        passed = []
        can_skip_dead = (
            not keep_qc_fails
            and not config.dev_locasm_do
            and not config.dev_output_candidates
            and not config.dev_trace_read
        )
        for svcall in candidates:

            svcall.qc = svcall.qc and postprocessing.qc_sv(svcall, config)
            if not svcall.qc and can_skip_dead:
                svcall.finalize()
                continue

            if not config.mosaic and svcall.qc:
                svcall.qc = svcall.qc and postprocessing.qc_sv_support(svcall, self.coverage_average_total, config)

            if not svcall.qc and can_skip_dead:
                svcall.finalize()
                continue

            postprocessing.annotate_sv(svcall, config, self)

            svcall.qc = svcall.qc and postprocessing.qc_sv_post_annotate(svcall, config, self.coverage_average_total)

            if config.dev_trace_read:
                cluster_has_read = False
                traced_reads = []
                for ld in svcall.postprocess.cluster.leads:
                    if ld.read_qname in config.dev_trace_read:
                        cluster_has_read = True
                        traced_reads.append(ld.read_qname)
                if cluster_has_read:
                    traced_reads_str = ",".join(traced_reads)
                    import copy
                    svcall_copy = copy.deepcopy(svcall)
                    svcall_copy.postprocess = None
                    print(f"[DEV_TRACE_READ] [4/4] [Task.finalize_candidates] Read {traced_reads_str} -> Cluster "
                          f"{svcall.postprocess.cluster.id} -> finalized SVCall, QC={svcall_copy.qc}: {svcall_copy}")

            if config.dev_output_candidates:
                try:
                    svcall.csv_line = svcall._to_csv_line(config=config)
                    svcall.csv_line_single = svcall._to_csv_line(single_break=True, config=config)
                except:
                    logging.getLogger('lagottosv.csv').exception(f'Error generating CSV line for {svcall}')

            if not keep_qc_fails and not svcall.qc:
                pass  # does nothing
                # continue

            # resque SVCandidates that have a filter (i.e. MOSAIC_VAF, SUPPORT) but are actually a HET based on phasing
            # and just have allelic imbalance or not all reads where phased
            # local assembly here
            phasing_rescue = (svcall.svtype not in ["BND"] and abs(svcall.svlen) <= config.dev_maxsvlen_extra and
                              svcall.support >= int(config.dev_minreads_extra*0.60))
            if self.config.phase and not svcall.qc and phasing_rescue:
                try:
                    self.rescue_phasing(svcall)
                except Exception:  # noqa
                    log.warning(f'Error while rescue phasing for {svcall}')

            skip_filters = ["PASS", "GT"] if not config.dev_locasm_skip_mosaic else ["PASS", "GT", "MOSAIC_VAF"]
            apply_to_svtypes = ["INS", "DEL"]
            do_local_asm = (svcall.filter not in skip_filters and svcall.svtype in apply_to_svtypes and
                            config.dev_locasm_do and not svcall.qc and abs(svcall.svlen) <= config.dev_maxsvlen_extra
                            and (svcall.support >= config.dev_minreads_extra or
                                 (svcall.rnames is not None and len(svcall.rnames) > config.dev_minreads_extra)))
            if do_local_asm:
                logging.getLogger('lagottosv.local_asm').debug(f'{svcall.id},{svcall.support},{svcall.svlen},'
                                                              f'{svcall.filter},{svcall.support >= config.dev_minreads_extra}')
                loc_asm = LocalAsm(svcall)
                _ = loc_asm.assembly(self.config)

            # Remove internal information (not written to output) before sending to mainthread for VCF writing
            svcall.finalize()
            passed.append(svcall)
        return passed

    def rescue_phasing(self, svcall: sv.SVCall, min_rnames_in_phase: float = 0.75, min_reads_cover: int = 3) -> bool:
        if "call_sample" == self.config.mode:
            """
            We need:
                1) the alignment
                2) the region where the SV is called (based on the Cluster/bin
                3) the SV phasing information, if HP-failed, break
            """
            import numpy as np
            nm_vals = [this_lead.nm for this_lead in svcall.postprocess.cluster.leads]
            n_leads = len(nm_vals)
            sv_nm = np.nanmean(nm_vals)
            if sv_nm > self.config.genotype_error or n_leads <= min_reads_cover:
                return False
            if "PHASE" in svcall.info:
                hp, _, hp_reads, _, hp_filter, _ = svcall.info["PHASE"].split(",")
                if "PASS" != hp_filter:
                    return False
                hp = int(hp)
            else:
                return False

            _, sv1, sv2, _, hap1, hap2 = svcall.postprocess.cluster.hap_counts
            if hp == 1:
                all_reads_phase, sv_reads_phase = hap1, sv1
            elif hp == 2:
                all_reads_phase, sv_reads_phase = hap2, sv2
            else:
                return False

            if 0 == all_reads_phase:
                return False

            if float(sv_reads_phase)/float(all_reads_phase) >= min_rnames_in_phase:
                if "MOSAIC_VAF" == svcall.filter:
                    svcall.filter = "PASS"
                    gt = svcall.genotypes[0]
                    a, b, gq, dr, dv, p = gt
                    svcall.genotypes[0] = (a, 1, gq, dr, dv, p)
                    svcall.qc = True
                    msg_debug = f'{svcall.contig}\t{svcall.pos}\t{svcall.end}\t{svcall.id}|{svcall.svlen}|'\
                                f'{sv_reads_phase}|{all_reads_phase}|{sv_nm:0.4f}'
                    logging.getLogger('lagottosv.rescue_phasing').debug(msg_debug)
                    return True
                return False
            return False
        return False


class CallTask(Task):
    """
    """
    urr: 'UnresolvedReferenceRegions' = None

    def execute(self, worker: 'SnifflesWorker' = None) -> CallResult:
        config = self.config

        if config.snf is not None or config.no_qc:
            qc = False
        else:
            qc = True

        self._prefetched_ref_n_runs = None
        if config.reference:
            try:
                from lagottosv.coverage_engine import scan_reference_n_runs
                self._prefetched_ref_n_runs = scan_reference_n_runs(config.reference, self.contig, regions=None)
                if config.max_unknown_pct < 1.0:
                    from lagottosv.util import UnresolvedReferenceRegions
                    self.urr = UnresolvedReferenceRegions(None, self.contig, precomputed_n_runs=self._prefetched_ref_n_runs)
            except Exception as e:
                if config.max_unknown_pct < 1.0:
                    logging.getLogger('lagottosv').error(f"Error occurred while initializing UnresolvedReferenceRegions: {e}")

        _, read_count = self.build_leadtab()
        self._prefetched_ref_n_runs = None

        use_streaming = (
            not config.dev_trace_read
            and not config.dev_output_candidates
        )
        rust_store = getattr(self.lead_provider, "_rust_store", None)

        if use_streaming:
            self.coverage_average_total = self.lead_provider.coverage.mean()
            tr = self.tandem_repeats
            if tr is None and self.use_shared_tr:
                tr = _SHARED_TANDEM_REPEATS.get(self.contig)

            svcalls: list[sv.SVCall] = []
            want_snf = config.snf is not None
            snf_candidate_count = 0
            snf_block_size = config.snf_block_size
            sv_types_set = set(sv.TYPES)
            keep_qc_fails_fin = not qc
            batch: list[sv.SVCall] = []
            batch_limit = 1024
            release_single_types = (not want_snf and not config.dev_dump_clusters)

            # Bounded-memory SNF candidate spill file so deep contigs (e.g. 600k+ CLR candidates
            # with --output-rnames --snf) never hold all SVCall objects in Python RAM simultaneously.
            spill_filename = f"{config.snf}.tmp_{self.id}.spill" if want_snf else None
            spill_handle = open(spill_filename, "w+b") if spill_filename is not None else None
            spill_index: dict[int, list[tuple[str, int, int]]] = {}
            spill_buf: dict[int, list[sv.SVCall]] = {}
            spill_buf_count = 0
            spill_flush_limit = 8192

            def _flush_spill(cur_svtype: str) -> None:
                nonlocal spill_buf_count
                if spill_handle is None or not spill_buf:
                    return
                for blk_idx, cands in spill_buf.items():
                    if not cands:
                        continue
                    blob = pickle.dumps(cands, protocol=4)
                    off = spill_handle.tell()
                    spill_handle.write(blob)
                    if blk_idx not in spill_index:
                        spill_index[blk_idx] = []
                    spill_index[blk_idx].append((cur_svtype, off, len(blob)))
                spill_buf.clear()
                spill_buf_count = 0

            def _flush_batch(cur_svtype: str) -> None:
                nonlocal snf_candidate_count, spill_buf_count
                if not batch:
                    return
                postprocessing.coverage(batch, self.lead_provider, config=config, compute_mean=False)
                finalized = self.finalize_candidates(batch, keep_qc_fails_fin, config)
                if self.urr is not None:
                    for call in finalized:
                        if call.svtype == 'DEL':
                            if self.urr.get_N_percentage(call) > config.max_unknown_pct:
                                if not config.dev_filter or call.filter == 'PASS':
                                    call.filter = 'UNRESOLVED'
                                else:
                                    call.filter += ';UNRESOLVED'
                                call.qc = False
                if want_snf:
                    for call in finalized:
                        snf_candidate_count += 1
                        blk_idx = int(call.pos / snf_block_size) * snf_block_size
                        if blk_idx not in spill_index:
                            spill_index[blk_idx] = []
                        if not config.output_rnames:
                            call.rnames = None
                        if call.svtype in sv_types_set:
                            if blk_idx not in spill_buf:
                                spill_buf[blk_idx] = [call]
                            else:
                                spill_buf[blk_idx].append(call)
                            spill_buf_count += 1
                    if spill_buf_count >= spill_flush_limit:
                        _flush_spill(cur_svtype)
                if config.no_qc:
                    svcalls.extend(finalized)
                else:
                    for call in finalized:
                        if call.qc:
                            svcalls.append(call)
                batch.clear()

            try:
                for svtype in sv.ALL_TYPES:
                    if release_single_types and svtype in sv.SINGLE_TYPES:
                        if rust_store is not None:
                            if not rust_store.has_leads(svtype):
                                continue
                        elif not self.lead_provider.leadtab[svtype]:
                            continue
                    for svcluster in cluster.resolve(svtype, self.lead_provider, config, tr):
                        svcluster.get_sa_count()
                        for svcall in sv.call_from(svcluster, config, qc, self):
                            batch.append(svcall)
                            if len(batch) >= batch_limit:
                                _flush_batch(svtype)
                    _flush_batch(svtype)
                    if want_snf:
                        _flush_spill(svtype)

                    # Release each svtype's slab immediately (INS stays until DUP genotyping completes,
                    # while INS SeqSlab is freed right after INS finishes).
                    if rust_store is not None:
                        if svtype == "INS":
                            rust_store.drop_ins_sequences()
                        elif svtype == "DUP":
                            rust_store.drop_svtype("DUP")
                            rust_store.drop_svtype("INS")
                        else:
                            rust_store.drop_svtype(svtype)
                    else:
                        if svtype == "DUP":
                            self.lead_provider.leadtab["DUP"].clear()
                            self.lead_provider.leadhapcount["DUP"].clear()
                            self.lead_provider.leadtab["INS"].clear()
                            self.lead_provider.leadhapcount["INS"].clear()
                        elif svtype != "INS":
                            self.lead_provider.leadtab[svtype].clear()
                            self.lead_provider.leadhapcount[svtype].clear()

                if rust_store is not None:
                    rust_store.drop_all_leads()

                if config.sort:
                    svcalls = sorted(svcalls, key=lambda svcall: svcall.pos)

                from lagottosv.result import CallResult
                result = CallResult(self, svcalls, read_count)

                if want_snf and spill_handle is not None:
                    snf_filename = f"{config.snf}.tmp_{self.id}.snf"
                    sorted_block_ids = sorted(spill_index.keys())
                    cov = self.lead_provider.coverage
                    if hasattr(cov, "compute_snf_block_coverages"):
                        block_covs = cov.compute_snf_block_coverages(
                            sorted_block_ids, snf_block_size, config.coverage_binsize_combine
                        )
                    else:
                        tmp_snf = snf.SNFile(config, False)
                        for b_id in sorted_block_ids:
                            tmp_snf.blocks[b_id] = {"_COVERAGE": {}}
                        tmp_snf.annotate_block_coverages(self.lead_provider)
                        block_covs = {b_id: tmp_snf.blocks[b_id]["_COVERAGE"] for b_id in sorted_block_ids}

                    snf_index: dict[int, tuple[int, int]] = {}
                    total_length = 0
                    offset = 0
                    with open(snf_filename, "wb") as handle:
                        for blk_id in sorted_block_ids:
                            blk_dict = {svt: [] for svt in sv.TYPES}
                            blk_dict["_COVERAGE"] = block_covs.get(blk_id, {})
                            for svt, f_off, f_len in spill_index[blk_id]:
                                spill_handle.seek(f_off)
                                blk_dict[svt].extend(pickle.loads(spill_handle.read(f_len)))
                            raw = pickle.dumps(blk_dict, protocol=4)
                            canon = snf.canonicalize_snf_pickle(raw)
                            data = gzip.compress(canon, compresslevel=1)
                            handle.write(data)
                            data_len = len(data)
                            snf_index[blk_id] = (offset, data_len)
                            offset += data_len
                            total_length += data_len

                    result.snf_filename = snf_filename
                    result.snf_index = snf_index
                    result.snf_total_length = total_length
                    result.snf_candidate_count = snf_candidate_count
                    result.has_snf = True

                self.lead_provider = None
                result.coverage_average_total = self.coverage_average_total
                return result
            finally:
                if spill_handle is not None:
                    try:
                        spill_handle.close()
                    except Exception:
                        pass
                if spill_filename is not None:
                    try:
                        os.unlink(spill_filename)
                    except FileNotFoundError:
                        pass

        svcandidates = self.call_candidates(qc, config)
        svcalls = self.finalize_candidates(svcandidates, not qc, config)
        if rust_store is not None:
            rust_store.drop_all_leads()
        if config.snf is None:
            self.lead_provider = None

        # pre 2.9 inclusion of DEL filter in gap regions
        if self.urr is not None:
            for call in svcalls:
                if call.svtype == 'DEL':
                    if self.urr.get_N_percentage(call) > config.max_unknown_pct:
                        if not config.dev_filter or call.filter == 'PASS':
                            call.filter = 'UNRESOLVED'
                        else:
                            call.filter += ';UNRESOLVED'
                        call.qc = False

        if not config.no_qc:
            svcalls = [s for s in svcalls if s.qc]

        if config.sort:
            svcalls = sorted(svcalls, key=lambda svcall: svcall.pos)

        from lagottosv.result import CallResult
        result = CallResult(self, svcalls, read_count)

        if config.dev_output_candidates:
            result.store_candidates(svcandidates, config=config)

        if config.snf is not None:  # and len(svcandidates):
            snf_filename = f"{config.snf}.tmp_{self.id}.snf"

            with open(snf_filename, "wb") as handle:
                snf_out = snf.SNFile(config, handle)
                for cand in svcandidates:
                    snf_out.store(cand)
                snf_out.annotate_block_coverages(self.lead_provider)
                snf_out.write_and_index()
                handle.close()
            result.snf_filename = snf_filename
            result.snf_index = snf_out.get_index()
            result.snf_total_length = snf_out.get_total_length()
            result.snf_candidate_count = len(svcandidates)
            result.has_snf = True

        self.lead_provider = None
        result.coverage_average_total = self.coverage_average_total

        return result


class GenotypeTask(Task):
    def execute(self, worker: 'SnifflesWorker' = None) -> Optional[GenotypeResult]:
        config = self.config

        qc = False
        _, read_count = self.build_leadtab()
        svcandidates = self.call_candidates(qc, config=config)
        svcalls = self.finalize_candidates(svcandidates, not qc, config=config)

        binsize = 5000
        binedge = int(binsize / 10)
        genotype_svs_svtypes_bins = {svtype: {} for svtype in sv.TYPES}
        for genotype_sv in self.genotype_svs:
            genotype_sv.genotype_match_sv = None
            genotype_sv.genotype_match_dist = math.inf

            if genotype_sv.svtype not in genotype_svs_svtypes_bins:
                logging.getLogger('lagottosv').warning(f'Unsupported SVTYPE: {genotype_sv.svtype}')
                continue

            bins = [int(genotype_sv.pos / binsize) * binsize]
            if genotype_sv.pos % binsize < binedge:
                bins.append((int(genotype_sv.pos / binsize) - 1) * binsize)
            if genotype_sv.pos % binsize > binsize - binedge:
                bins.append((int(genotype_sv.pos / binsize) + 1) * binsize)

            for bin in bins:
                if bin not in genotype_svs_svtypes_bins[genotype_sv.svtype]:
                    genotype_svs_svtypes_bins[genotype_sv.svtype][bin] = []
                genotype_svs_svtypes_bins[genotype_sv.svtype][bin].append(genotype_sv)

        for cand in svcandidates:
            if cand.svtype.startswith('SINGLE'):
                continue
            bin = int(cand.pos / binsize) * binsize
            if bin not in genotype_svs_svtypes_bins[cand.svtype]:
                continue
            if cand.svtype == "BND":
                for genotype_sv in genotype_svs_svtypes_bins[cand.svtype][bin]:
                    dist = abs(genotype_sv.pos - cand.pos)
                    # if minlen>0 and dist < genotype_sv.genotype_match_dist and dist <= config.cluster_merge_bnd * 2:
                    if dist < genotype_sv.genotype_match_dist and dist <= config.cluster_merge_bnd:
                        if cand.bnd_info.mate_contig == genotype_sv.bnd_info.mate_contig:
                            genotype_sv.genotype_match_sv = cand
                            genotype_sv.genotype_match_dist = dist
            else:
                for genotype_sv in genotype_svs_svtypes_bins[cand.svtype][bin]:
                    dist = abs(genotype_sv.pos - cand.pos) + abs(abs(genotype_sv.svlen) - abs(cand.svlen))
                    minlen = float(min(abs(genotype_sv.svlen), abs(cand.svlen)))
                    if minlen > 0 and dist < genotype_sv.genotype_match_dist and dist <= config.combine_match * math.sqrt(minlen) and dist <= config.combine_match_max:
                        genotype_sv.genotype_match_sv = cand
                        genotype_sv.genotype_match_dist = dist

        postprocessing.coverage(self.genotype_svs, self.lead_provider, config=config)

        rust_store = getattr(self.lead_provider, "_rust_store", None)
        if rust_store is not None:
            rust_store.drop_all_leads()
        self.lead_provider = None

        # Determine genotypes for unmatched input SVs
        for svcall in self.genotype_svs:
            coverage_list = [svcall.coverage_start, svcall.coverage_center, svcall.coverage_end]
            coverage_list = [c for c in coverage_list if c is not None]
            if len(coverage_list) == 0:
                return
            coverage = round(sum(coverage_list) / len(coverage_list))
            svcall.genotypes = {}
            if coverage > 0:
                svcall.genotypes[0] = (0, 0, 0, coverage, 0, (None, None))
            else:
                svcall.genotypes[0] = config.genotype_none

        from lagottosv.result import GenotypeResult
        return GenotypeResult(self, self.genotype_svs, read_count)


class CombineTask(Task):
    """
    Task to merge/combine multiple SNF files into one.
    """
    # target number of blocks to process in one task. this is the total number of blocks over all input files,
    # i.e. merging 100 files means 100 blocks wrt this value
    TARGET_WORK_PER_TASK = 10000

    result_class = CombineResult

    block_indices: list[int] = None  # List of block starts to process on this task

    def __init__(self, *args, **kwargs):
        self.result_class = kwargs.pop('result_class', None) or self.result_class
        super().__init__(*args, **kwargs)
        self.generate_blocks()

    def generate_blocks(self):
        """
        Generate a set of blocks
        """
        if self.regions:
            block_indices = set()
            for r in self.regions:
                start = r.start // self.config.snf_block_size * self.config.snf_block_size
                block_indices |= set(range(start, r.end + self.config.snf_block_size, self.config.snf_block_size))
            self.block_indices = list(sorted(block_indices))
        else:
            self.block_indices = list(range(self.start, self.end + self.config.snf_block_size,
                                            self.config.snf_block_size))

    def __str__(self):
        if len(self.block_indices) > 0:
            return (f'Task {self.id} Contig {self.contig} [{self.start} ({self.block_indices[0]}) .. '
                    f'{self.end} ({self.block_indices[-1]})]')
        else:
            return f'Task {self.id} [no blocks available]'

    def clone(self, first_block: int, block_count: int, new_id: int = None, emit_first: bool = True) -> 'CombineTask':
        """
        Clone this task with a subset of the blocks to be processed.
        """
        obj = copy.copy(self)
        if new_id is not None:
            obj.id = new_id
        obj.block_indices = self.block_indices[first_block:first_block + block_count]
        obj.start = obj.block_indices[0]
        obj.end = obj.block_indices[-1] + obj.config.snf_block_size
        return obj

    def scatter(self) -> list['CombineTask']:
        """
        Scatter this task to a number of tasks to be run in parallel, on block level:
        - Distribute blocks equally to tasks, each one working on consecutive blocks
        - First task gets any blocks that can not be evenly distributed
        - Tasks other than the first one have to process their first block for kept groups, and
          should not emit calls for this block (as these will be emitted by the previous task)
        """
        total_blocks = len(self.block_indices) * len(self.config.sample_ids_vcf)
        if total_blocks <= self.TARGET_WORK_PER_TASK or self.config.threads <= 1:
            return [self]

        blocks_per_task = (total_blocks // self.TARGET_WORK_PER_TASK)

        return [
            self.clone(
                fb,
                blocks_per_task,
                new_id=self.id + i + 1
            ) for i, fb in enumerate(range(0, len(self.block_indices), blocks_per_task))
        ]

    def execute(self, worker: 'SnifflesWorker' = None):
        samples_headers_snf = {}
        for snf_info in self.config.snf_input_info:
            snf_in = snf.SNFile(self.config, open(snf_info["filename"], "rb"), filename=snf_info["filename"])
            snf_in.read_header()
            samples_headers_snf[snf_info["internal_id"]] = snf_in

            if self.config.combine_close_handles:
                snf_in.close()

        if self.config.combine_population:
            self.config.combine_population = PopulationSNF.open(self.config.combine_population)

        result = self.result_class(self, [], 0)

        # block_groups_keep_threshold=5000
        # TODO: Parameterize
        bin_min_size = self.config.combine_min_size
        bin_max_candidates = max(25, int(len(self.config.snf_input_info) * 0.5))
        overlap_abs = self.config.combine_overlap_abs
        support_threshold = self.config.combine_support_threshold

        sample_internal_ids = set(samples_headers_snf.keys())

        #
        # Load candidate SVs from all samples for each block separately and cluster them based on start position
        #
        candidates_processed = 0
        groups_keep = {svtype: list() for svtype in sv.TYPES}
        calls = []

        for cur, block_index in enumerate(self.block_indices):  # iterate over all blocks
            self.logger.info(f'Processing block {cur + 1}/{len(self.block_indices)} (active calls: '
                             f'{sv.SVCall._counter} groups: {sv.SVGroup._counter})')
            samples_blocks = {}
            if calls:
                result.store_calls(calls)
                calls = []

            for sample_internal_id, sample_snf in samples_headers_snf.items():
                blocks = sample_snf.read_blocks(self.contig, block_index)
                samples_blocks[sample_internal_id] = blocks
                # sample_internal_id is the number of the processed file
                # blocks is a list[dict[str, list[SVCall]]] {'INS': [...], 'DEL': [...], ...}

            for svtype in sv.TYPES:
                bins = {}
                for sample_internal_id, sample_snf in samples_headers_snf.items():  # fetch current block for each file
                    blocks = samples_blocks[sample_internal_id]
                    reqc = sample_snf.reqc

                    if blocks is None:
                        continue
                    for block in blocks:  # usually only 1 block
                        for cand in block[svtype]:
                            # if config.combine_pass_only and (cand.qc==False or cand.filter!="PASS"):
                            #    continue
                            if cand.support < support_threshold:
                                continue

                            if reqc:
                                postprocessing.genotype_sv(cand, self.config)

                            cand.sample_internal_id = sample_internal_id

                            bin = int(cand.pos / bin_min_size) * bin_min_size
                            if bin not in bins:
                                bins[bin] = [cand]
                            else:
                                bins[bin].append(cand)
                        candidates_processed += len(block[svtype])

                if len(bins) == 0:
                    continue

                size = 0
                svcands = []
                keep = groups_keep[svtype]
                sorted_bins = sorted(bins)
                last_bin = sorted_bins[-1]
                for curr_bin in sorted_bins:
                    svcands.extend(bins[curr_bin])  # here SVCalls from bins are collected...
                    size += bin_min_size

                    if (not self.config.combine_exhaustive and len(svcands) >= bin_max_candidates) or curr_bin == last_bin:
                        if len(svcands) == 0:
                            size = 0
                            continue

                        svgroups = cluster.resolve_block_groups(svtype, svcands, keep, self.config)
                        groups_call = []
                        keep = []
                        for group in svgroups:
                            coverage_bin = int(
                                group.pos_mean / self.config.coverage_binsize_combine) * self.config.coverage_binsize_combine
                            # High Intensity loop
                            for non_included_sample in sample_internal_ids - group.included_samples:
                                if samples_blocks[non_included_sample] is not None and coverage_bin in samples_blocks[non_included_sample][0]["_COVERAGE"]:
                                    coverage = samples_blocks[non_included_sample][0]["_COVERAGE"][coverage_bin]
                                else:
                                    coverage = 0
                                if non_included_sample in group.coverages_nonincluded:
                                    group.coverages_nonincluded[non_included_sample] = max(
                                        coverage,
                                        group.coverages_nonincluded[non_included_sample]
                                    )
                                else:
                                    group.coverages_nonincluded[non_included_sample] = coverage

                            if abs(group.pos_mean - curr_bin) < max(size * 0.5, overlap_abs):
                                keep.append(group)
                            else:
                                groups_call.append(group)

                        calls.extend(sv.call_groups(groups_call, self.config, self))

                        size = 0
                        svcands = []

                groups_keep[svtype] = keep

        for svtype in groups_keep:
            calls.extend(sv.call_groups(groups_keep[svtype], self.config, self))

        if calls:
            result.store_calls(calls)

        result.finalize()
        return result


class ShutdownTask:
    id = None

    def __str__(self):
        return 'Shutdown Request'

    def execute(self, *args, **kwargs) -> Result:
        raise SnifflesWorker.Shutdown


class SnifflesWorker:
    """
    Handle for a worker process. Since we're forking, this class will be available in
    both the parent and the worker processes.
    """
    id: int  # sequential ID of this worker, starting with 0 for the first
    externals: list = None
    recycle: bool = False
    running = True
    pid: int = None
    # Event to shut down heartbeat threads
    _shutdown: threading.Event
    _heartbeat: float = 0  # last heartbeat received
    HEARTBEAT_INTERVAL = 3  # in seconds
    HEARTBEAT_TIMEOUT = 10  # in seconds

    class Shutdown(Exception):
        """
        Indicates this worker process should shut down
        """

    def __init__(
        self,
        process_id: int,
        config: 'SnifflesConfig',
        tasks: deque[Task],
        recycle_hint: Union[bool, Callable] = None,
        before_fork: Optional[Callable[[], None]] = None,
        after_fork: Optional[Callable[[], None]] = None,
    ):
        self.id = process_id
        self.config = config
        self.tasks = tasks
        self.task = None
        self.finished_tasks = []
        self.recycle = recycle_hint
        self._before_fork = before_fork
        self._after_fork = after_fork

        self.pipe_main, self.pipe_worker = multiprocessing.Pipe()
        self.heartbeat_main, self.heartbeat_worker = multiprocessing.Pipe()

        self.process = multiprocessing.Process(
            target=self.run_worker,
            daemon=True
        )

        self._logger = logging.getLogger('lagottosv.worker')

    def __str__(self):
        return f'Worker {self.id} @ process {self.pid}'

    def start(self) -> None:
        self._logger.info(f'Starting worker {self.id}')
        self.running = True
        self.process.start()
        self._heartbeat = time.monotonic()

    def maybe_recycle(self):
        """
        Recycle this worker if that has been requested.
        Pauses any active ResourceMonitor background thread around os.fork() on Darwin.
        """
        recycle = self.recycle(self.id, self.process.pid) if callable(self.recycle) else self.recycle

        if recycle:
            self._logger.info(f'Recycling worker {self.id}')
            # Shut down current worker process
            self.pipe_main.send(ShutdownTask())
            self.process.join(2)
            paused = False
            if hasattr(self.recycle, "pause_for_fork"):
                paused = bool(self.recycle.pause_for_fork())
            if self._before_fork is not None:
                self._before_fork()
            try:
                # Start new worker from a single-threaded parent with no open HTSlib FDs
                self.process = multiprocessing.Process(
                    target=self.run_worker,
                    daemon=True
                )
                self.process.start()
            finally:
                if self._after_fork is not None:
                    self._after_fork()
                if paused and hasattr(self.recycle, "resume_after_fork"):
                    self.recycle.resume_after_fork()
            self._heartbeat = time.monotonic()

    def dispatch_task(self, task: Task) -> None:
        self.maybe_recycle()
        self.task = task
        self.pipe_main.send(self.task)
        self._logger.info(f'Dispatched task #{self.task.id}|{self.task.contig} to worker {self.id} '
                          f'({len(self.tasks)}  tasks left)')

    def shutdown_worker(self) -> None:
        if self.running:
            self._logger.info(f'Worker {self.id} shutting down...')
            try:
                self.pipe_main.send(ShutdownTask())
            except Exception:
                pass
            self.running = False

    def recv_result(self) -> Optional[Task]:
        result: Result = self.pipe_main.recv()
        if result.error:
            self._logger.error(f'Worker {self.id} received error: {result}')
        else:
            self._logger.info(f'Worker {self.id} got result for task #{result.task_id}')
        completed = self.task
        completed.add_result(result)
        self.task = None
        return completed

    def recv_heartbeat(self) -> None:
        while self.heartbeat_main.poll():
            self.heartbeat_main.recv()
            self._heartbeat = time.monotonic()

    def check_liveness(self, now: float) -> Optional[Task]:
        if self._heartbeat < now - self.HEARTBEAT_TIMEOUT:
            self._logger.debug(f'Worker {self.id} missed heartbeat!')
            try:
                self.process.join(0.2)
            except Exception:
                pass
            if self.process.exitcode is not None:
                self._logger.warning(f'Worker {self.id}|{self.pid} found dead (code {self.process.exitcode})!')
                requeued = self.task
                self.task = None
                self.running = False
                return requeued
        return None

    def run_parent(self) -> bool:
        """
        Worker thread, running in parent process
        """
        try:
            if self.task is None:
                # we are not working on something...
                if len(self.tasks) > 0:
                    # ...but there is more work to be done
                    self.maybe_recycle()

                    try:
                        self.task = self.tasks.popleft()
                    except IndexError:
                        # another worker may have taken the last task
                        self._logger.debug(f'No more tasks to do for {self.id}')
                    else:
                        self.pipe_main.send(self.task)
                        self._logger.info(f'Dispatched task #{self.task.id}|{self.task.contig} to worker {self.id} '
                                          f'({len(self.tasks)}  tasks left)')
                else:
                    # ...and no more work available, so we shut down this worker
                    self._logger.info(f'Worker {self.id} shutting down...')
                    self.pipe_main.send(ShutdownTask())
                    self.running = False
            else:
                if self.pipe_main.poll(0.01):
                    self._logger.debug(f'Worker {self.id} got result for task {self.task.id}...')
                    result: Result = self.pipe_main.recv()

                    if result.error:
                        self._logger.error(f'Worker {self.id} received error: {result}')
                    else:
                        self._logger.info(f'Worker {self.id} got result for task #{result.task_id}')

                    self.task.add_result(result)
                    self.finished_tasks.append(self.task)
                    self.task = None

                if self.heartbeat_main.poll():
                    hb = self.heartbeat_main.recv()
                    self._heartbeat = time.monotonic()
                    # self._logger.debug(f'Worker {self.id} got heartbeat #{hb}')

                if self._heartbeat < time.monotonic() - self.HEARTBEAT_TIMEOUT:
                    self._logger.debug(f'Worker {self.id} missed heartbeat!')
                    try:
                        self.process.join(0.2)  # try collecting process remains...
                    except:  # noqa
                        ...
                    if self.process.exitcode is not None:
                        # if we got an exitcode, the process really was killed
                        self._logger.warning(f'Worker {self.id}|{self.pid} found dead (code {self.process.exitcode})!')
                        # if we were working on a task, requeue it to have it picked up by another worker...
                        if self.task:
                            self.tasks.appendleft(self.task)
                        self.running = False  # ...and shut down
        except:
            self._logger.exception(f'Unhandled error in worker {self.id}. '
                                   f'This may result in an orphaned worker process.')
            try:
                self.process.kill()
            except:
                ...

        return self.running

    def finalize(self):
        self.process.join(10)

        if self.process.exitcode is None:
            self._logger.warning(f'Worker {self.id} refused to shut down gracefully, killing it.')
            self.process.kill()
            self.process.join(2)
        self._logger.info(f'Worker {self.id} done (code {self.process.exitcode}).')

    def run_worker(self):
        """
        Entry point/main loop for the worker process
        """
        self.pid = os.getpid()
        self._shutdown = threading.Event()

        t = threading.Thread(target=self.run_worker_heartbeats, daemon=True)
        t.start()

        while self.running:
            self._logger.debug(f'Worker {self.id} ({self.pid}) waiting for tasks...')

            task = self.pipe_worker.recv()

            self._logger.debug(f'Worker {self.id} got task {task}')

            try:
                result = task.execute(self)
            except self.Shutdown:
                self.running = False
                self._shutdown.set()
            except Exception as e:
                msg = f'Error in worker process while executing {task}: {type(e).__name__}: {e}'
                self._logger.exception(msg)
                self.pipe_worker.send(ErrorResult(msg, task_id=getattr(task, "id", None)))
            else:
                self._logger.debug(f'Worker {self.id} finished executing {task}, sending back result...')

                if result is not None:
                    self.pipe_worker.send(result)

            del task
            gc.collect()

        t.join(1.0)

    def run_worker_heartbeats(self):
        hb = 0
        while self.running:
            hb += 1
            self.heartbeat_worker.send(hb)
            self._shutdown.wait(self.HEARTBEAT_INTERVAL)


def execute_task(task: Task):
    logging.getLogger('lagottosv.parallel').info(f'Working on {task}')
    return task.execute()


class SnifflesParentWorker(SnifflesWorker):
    """
    A worker class without multiprocessing, i.e. running in the main process. Used for profiling.
    """
    id: int = 0

    def __init__(self, config: 'SnifflesConfig', tasks: deque[Task], **kwargs):  # noqa
        self.tasks = tasks
        self.task = None
        self.config = config
        self.finished_tasks: list[Task] = []
        self._log = logging.getLogger('lagottosv.pworker')
        self._log.info(f'Using parent worker')

    def start(self) -> None:
        ...

    def run_parent(self) -> bool:
        count = len(self.tasks)
        idx = 0
        while self.tasks:
            task = self.tasks.popleft()
            idx += 1
            self._log.info(f'Executing {task} ({idx}/{count})')
            try:
                result = task.execute(self)
            except Exception as exc:
                msg = f'Error in parent worker while executing {task}: {type(exc).__name__}: {exc}'
                self._log.exception(msg)
                result = ErrorResult(msg, task_id=task.id)
            task.add_result(result)
            self.finished_tasks.append(task)
            if getattr(result, 'error', False):
                break
        if not self.tasks:
            self._log.info(f'All tasks done.')

        return False

    def finalize(self):
        ...
