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
import concurrent.futures
import copy
import logging
import logging.config
import multiprocessing
import multiprocessing.connection
from collections import deque
from typing import Optional

from lagottosv.utils.resmon import ResourceMonitor

import sys

if not sys.version_info >= (3, 10):
    print(f"Error: LagottoSV must be run with Python version 3.10 or above (detected Python version: "
          f"{sys.version_info.major}.{sys.version_info.minor}). Exiting")
    exit(1)

import math
import time
import os

import pysam

from lagottosv import _version
from lagottosv.config import SnifflesConfig
from lagottosv import vcf
from lagottosv import snf
from lagottosv import parallel
from lagottosv import util

DEV_MONITOR_MEM = False

if DEV_MONITOR_MEM:
    try:
        import psutil
    except ImportError:
        logging.getLogger('lagottosv.memory').warning('psutil not available.')
        psutil = None

        def dbg_get_total_memory_usage_MB():
            pass
    else:
        logging.getLogger('lagottosv.memory').info('Watching memory')


        def dbg_get_total_memory_usage_MB():
            total = 0
            n = 0
            proc = psutil.Process(os.getpid())
            for child in proc.children(recursive=True):
                total += child.memory_info().rss
                n += 1
            total += proc.memory_info().rss
            return total / (1000.0 * 1000.0)


_INT64_MAX = (1 << 63) - 1
_READ_ID_SAFE_LIMIT = 1 << 62


def compute_task_read_id_offset_mult(
    total_mapped: int,
    max_task_id: int = 0,
    max_contig_mapped: int = 0,
) -> int:
    """Compute a base-10 per-task read_id multiplier guaranteed to stay within signed int64 bounds."""
    total_mapped_int = int(total_mapped)
    if total_mapped_int <= 0:
        mult = 10 ** 9
    else:
        mult = 10 ** max(9, len(str(total_mapped_int)))

    max_tid = max(0, int(max_task_id))
    max_cm = max(0, int(max_contig_mapped))
    if (max_tid + 1) * mult + max_cm >= _READ_ID_SAFE_LIMIT:
        mult = max(1, max_cm + 1)
        if (max_tid + 1) * mult + max_cm >= _INT64_MAX:
            raise OverflowError(
                f"Cannot allocate non-overlapping signed int64 read_id ranges for "
                f"max_task_id={max_tid}, max_contig_mapped={max_cm} "
                f"(fallback multiplier {mult} exceeds INT64_MAX={_INT64_MAX})."
            )
    return mult


def _can_use_rust_thread_pool(config: SnifflesConfig) -> bool:
    """Return True when in-process zero-fork ThreadPoolExecutor + Rust BAM data plane can run."""
    if config.mode not in ("call_sample", "genotype_vcf"):
        return False
    if getattr(config, "input_is_cram", False):
        return False
    if _version.force_python_enabled():
        return False
    if config.dev_trace_read:
        return False
    try:
        from lagottosv import _native
        return bool(_native.rust_core_available())
    except ImportError:
        return False


def Sniffles2_Main(processes: list[parallel.SnifflesWorker]):
    #
    # Determine Sniffles2 run mode
    #
    config = SnifflesConfig()

    if config.dev_debug:
        try:
            import pydevd_pycharm  # noqa
        except ImportError:
            logging.getLogger('lagottosv.dev').info(f'pydevd not available!')
        else:
            try:
                pydevd_pycharm.settrace('localhost', port=config.dev_debug, stdoutToServer=True, stderrToServer=True)
            except:  # noqa
                logging.getLogger('lagottosv.dev').info(f'Failed to connect to PyCharm debugger.', exc_info=True)
            else:
                logging.getLogger('lagottosv.dev').info(f'Connected to PyCharm debugger.')

    if config.no_progress:
        logging.getLogger('lagottosv.progress').setLevel(logging.CRITICAL)
        logging.getLogger('lagottosv.worker').setLevel(logging.CRITICAL)

    input_ext = [f.split(".")[-1].lower() for f in config.input]

    if len(set(input_ext)) > 1:
        util.fatal_error_main(f"Please specify either: A single .bam/.cram file - OR - one or more .snf files - OR - "
                              f"a single .tsv file containing a list of .snf files and optional sample ids as input. "
                              f"(supplied were: {list(set(input_ext))})")

    if "bam" in input_ext or "cram" in input_ext:
        if input_ext.count("bam") + input_ext.count("cram") > 1:
            util.fatal_error_main(f"Please specify max 1 .bam//.cram file as input (got {input_ext.count('bam')})")
        config.input = config.input[0]

        if config.genotype_vcf is not None:
            config.mode = "genotype_vcf"
        else:
            config.mode = "call_sample"

        config.input_is_cram = False
        if "bam" in input_ext:
            config.input_mode = r"rb"
        elif "cram" in input_ext:
            config.input_mode = r"rc"
            config.input_is_cram = True

    elif "snf" in input_ext or "tsv" in input_ext:
        config.mode = "combine"
    else:
        util.fatal_error_main(f"Failed to determine run mode from input. Please specify either: A single .bam file "
                              f"- OR - one or more .snf files - OR - a single .tsv file containing a list of .snf "
                              f"files and optional sample ids as input. (supplied were: {list(set(input_ext))})")

    use_thread_pool = _can_use_rust_thread_pool(config)

    # Use fork start method on macOS ONLY when running multiprocessing worker modes
    # (combine, CRAM, or LAGOTTOSV_FORCE_PYTHON=1); Rust BAM mode runs zero-fork in-process.
    if sys.platform == "darwin" and not use_thread_pool:
        if multiprocessing.get_start_method(allow_none=True) != "fork":
            multiprocessing.set_start_method("fork")

    if config.mode != "call_sample" and config.snf is not None:
        util.fatal_error_main(f"--snf cannot be used with run mode {config.mode}")

    if config.vcf is None and config.snf is None:
        util.fatal_error_main("Please specify at least one of: --vcf or --snf for output "
                              "(both may be used at the same time)")

    log = logging.getLogger('lagottosv.main')
    if config.dev_debug_log:
        logging.getLogger().setLevel(logging.DEBUG)
    if config.dev_progress_log:
        logging.getLogger('lagottosv.progress').setLevel(logging.INFO)

    if config.mode == "call_sample":
        if config.sample_id is None:
            # config.sample_id,_=os.path.splitext(os.path.basename(config.input))
            config.sample_ids_vcf = [(0, "SAMPLE")]
        else:
            config.sample_ids_vcf = [(0, config.sample_id)]

    elif config.mode == "combine":
        config.sample_id = None

        if config.combine_consensus:
            config.sample_ids_vcf = [(0, "CONSENSUS")]
        else:
            config.sample_ids_vcf = []  # Determined from .snf headers

    log.info(f"Running {_version.PROJECT_NAME} {_version.RELEASE_VERSION} (derived from {config.version} v{config.build})")
    log.info(f"  Native backend: {_version.detect_native_backend()}")
    log.info(f"  Run Mode: {config.mode}")
    log.info(f"  Start on: {config.start_date}")
    log.info(f"  Working dir: {config.workdir}")
    log.info(f"  Used command: {config.command}")
    log.info("==============================")

    rkwargs = {}  # result kwargs
    bam_in = None

    # Defer ResourceMonitor background thread start until after worker fork() on Darwin
    monitor = ResourceMonitor(config, start_thread=False)
    if monitor and monitor.filename is not None:
        logging.getLogger('lagottosv.resources').info(f'Logging memory usage to {monitor.filename}')

    #
    # call_sample/genotype_vcf: Open .bam file for single calling / .snf creation
    #
    contig_tandem_repeats = {}
    if config.mode == "call_sample" or config.mode == "genotype_vcf":
        log.info(f"Opening for reading: {config.input}")
        bam_in = pysam.AlignmentFile(config.input, config.input_mode)
        try:
            has_index = bam_in.check_index()
            if not has_index:
                raise ValueError
        except ValueError:
            util.fatal_error_main(f"Unable to load index for input file '{config.input}'. Please verify that your "
                                  f"input file is sorted + indexed and that the index .bai file is valid and in the "
                                  f"right location.")

        #
        # Load tandem repeat annotations
        #
        if config.tandem_repeats is not None:
            contig_tandem_repeats = util.load_tandem_repeats(config.tandem_repeats, config.tandem_repeat_region_pad)
            log.info(f"Opening for reading: {config.tandem_repeats} (tandem repeat annotations for "
                     f"{len(contig_tandem_repeats)} contigs)")

    #
    # genotype_vcf: Read SVs from VCF to be genotyped
    #
    if config.mode == "genotype_vcf":
        path, ext = os.path.splitext(config.genotype_vcf)
        ext = ext.lower()
        vcf_in_handle = None
        if ext == ".gz":
            vcf_in_handle = pysam.VariantFile(config.genotype_vcf, "rb")
        elif ext == ".vcf":
            vcf_in_handle = open(config.genotype_vcf, "r")
        else:
            util.fatal_error_main("Expected a .vcf or .vcf.gz file for genotyping using --genotype-vcf")
        vcf_in = vcf.VCF(config, vcf_in_handle)

        genotype_lineindex_order = []
        genotype_lineindex_svs = {}
        genotype_contig_svs = {}
        for svcall in vcf_in.read_svs_iter():
            if svcall.contig not in genotype_contig_svs:
                genotype_contig_svs[svcall.contig] = []
            assert (svcall.raw_vcf_line_index not in genotype_lineindex_svs)
            genotype_lineindex_order.append(svcall.raw_vcf_line_index)
            genotype_lineindex_svs[svcall.raw_vcf_line_index] = svcall
            genotype_contig_svs[svcall.contig].append(svcall)
        # Close input VCF/VariantFile handle before worker fork() on Darwin
        if vcf_in_handle is not None:
            vcf_in_handle.close()
            vcf_in_handle = None
        rkwargs['genotype_lineindex_order'] = genotype_lineindex_order
        log.info(f"Opening for reading: {config.genotype_vcf} (read {len(genotype_lineindex_svs)} SVs to be genotyped)")

    #
    # Open output files
    #
    vcf_out = None
    if config.vcf is not None:

        vcf_output_info = []
        if config.mode == "combine":
            vcf_output_info.append("multi-sample")
        else:
            vcf_output_info.append("single-sample")
        if config.sort:
            vcf_output_info.append("sorted")
        if config.vcf_output_bgz:
            vcf_output_info.append("bgzipped")
            vcf_output_info.append("tabix-indexed")

        if len(vcf_output_info) == 0:
            vcf_output_info_str = ""
        else:
            vcf_output_info_str = f"({', '.join(vcf_output_info)})"

        if os.path.exists(config.vcf) and not config.allow_overwrite:
            util.fatal_error_main(f"Output file '{config.vcf}' already exists! Use --allow-overwrite to ignore "
                                  f"this check and overwrite.")

        if config.vcf_output_bgz:
            if not config.sort:
                util.fatal_error_main(".gz (bgzip) output is only supported with sorting enabled")

        parent_dir = os.path.dirname(os.path.abspath(config.uncompressed_vcf_name))
        if not os.path.exists(parent_dir):
            util.fatal_error_main(f"Directory {parent_dir} does not exists.")

        vcf_handle = open(config.uncompressed_vcf_name, "w")
        vcf_out = vcf.VCF(config, vcf_handle)

        # Ensure FASTA index exists before fork(), but defer opening FastaFile until after fork()
        # so worker processes never inherit an open parent htslib faidx_t file descriptor on Darwin.
        if config.mode == "call_sample" or config.mode == "combine":
            if config.reference is not None:
                log.info(f"Opening for reading: {config.reference}")
                if not os.path.exists(config.reference + ".fai") and not os.path.exists(config.reference + ".gzi"):
                    log.warning(
                        f"Fasta index for {config.reference} not found. Generating with pysam.faidx (this may take a while)"
                    )
                    pysam.faidx(config.reference)

        log.info(f"Opening for writing: {config.vcf} {vcf_output_info_str}")

    # SNF writing during single sample mode
    snf_out = None
    if config.snf is not None:
        log.info(f"Opening for writing: {config.snf}")

        if os.path.exists(config.snf) and not config.allow_overwrite:
            util.fatal_error_main(f"Output file '{config.snf}' already exists! Use --allow-overwrite to ignore "
                                  f"this check and overwrite.")
        else:
            snf_out = snf.SNFile(config, open(config.snf, "wb"))

    psnf_out = None
    if psnf_name := config.dev_population_snf:
        log.info(f'Creating population SNF: {psnf_name}')

        if os.path.exists(psnf_name) and not config.allow_overwrite:
            util.fatal_error_main(f'Population SNF {psnf_name} already exists!')
        from lagottosv.snfp import PopulationSNF
        psnf_out = PopulationSNF(config, open(psnf_name, 'wb'))
        rkwargs['psnf_out'] = psnf_out

    #
    # Plan multiprocessing tasks
    #
    task_id = 0
    tasks = deque()
    contigs = []
    contig_tasks_intervals = {}
    contig_mapped_map: dict[str, int] = {}
    task_work_estimate: dict[int, tuple[int, int]] = {}
    use_shared_tr = bool(config.threads) and bool(contig_tandem_repeats)
    if use_shared_tr:
        parallel._SHARED_TANDEM_REPEATS = contig_tandem_repeats
    else:
        parallel._SHARED_TANDEM_REPEATS = {}

    if config.mode == "call_sample" or config.mode == "genotype_vcf":
        #
        # Process .bam header
        #
        task_classes = {
            'call_sample': parallel.CallTask,
            'genotype_vcf': parallel.GenotypeTask,
        }

        total_mapped = bam_in.mapped
        if (config.threads == 1 and not config.low_memory) or config.task_count_multiplier == 0:
            task_max_reads = total_mapped
        else:
            task_max_reads = max(1, math.floor(total_mapped / (config.threads * config.task_count_multiplier)))

        if total_mapped <= 0:
            # Total mapped returns 0 for CRAM files
            config.task_read_id_offset_mult = 10 ** 9
        else:
            # Base-10 scaling floored at 10**9 avoids int64 overflow on BAMs >= 24.15M reads
            config.task_read_id_offset_mult = 10 ** max(9, len(str(int(total_mapped))))

        contig_lengths = []
        contigs_with_tr_annotations = 0
        for contig in bam_in.get_index_statistics():
            if task_max_reads == 0:
                task_count = 1
            else:
                task_count = max(1, math.ceil(contig.mapped / float(task_max_reads)))
            contig_str = str(contig.contig)

            contig_length = bam_in.get_reference_length(contig_str)
            if not util.should_process_contig(contig_str, contig_length, config):
                continue

            contigs.append(contig_str)
            contig_lengths.append((contig_str, contig_length))
            contig_mapped_map[contig_str] = int(contig.mapped)
            task_length = math.floor(contig_length / float(task_count))
            contigs_with_tr_annotations += int(contig_str in contig_tandem_repeats)
            startpos = 0

            while startpos < contig_length - 1:
                endpos = min(contig_length - 1, startpos + task_length)
                if config.genotype_vcf is not None:
                    if contig_str in genotype_contig_svs:
                        genotype_svs = [target_sv for target_sv in genotype_contig_svs[contig_str] if
                                        startpos <= target_sv.pos < endpos]
                    else:
                        genotype_svs = []
                else:
                    genotype_svs = None

                task = task_classes[config.mode](
                    id=task_id,
                    contig=contig_str,
                    start=startpos,
                    end=endpos,
                    assigned_process_id=None,
                    tandem_repeats=None if use_shared_tr else (contig_tandem_repeats[contig_str] if contig_str in contig_tandem_repeats else None),
                    genotype_svs=genotype_svs,
                    sv_id=0,
                    config=config,
                    regions=config.regions_by_contig.get(contig_str),
                    use_shared_tr=use_shared_tr,
                    contig_length=contig_length,
                )
                tasks.append(task)
                task_work_estimate[task_id] = (int(contig.mapped), int(endpos - startpos))
                if contig_str not in contig_tasks_intervals:
                    contig_tasks_intervals[contig_str] = []
                contig_tasks_intervals[contig_str].append((task.start, task.end, task))
                startpos += task_length
                task_id += 1
        config.contig_lengths = contig_lengths

        # Verify task_read_id_offset_mult keeps all per-task read_id ranges strictly inside signed int64 bounds
        max_task_id = max((t.id for t in tasks), default=0)
        max_contig_mapped = max(contig_mapped_map.values(), default=0)
        try:
            config.task_read_id_offset_mult = compute_task_read_id_offset_mult(
                total_mapped=total_mapped,
                max_task_id=max_task_id,
                max_contig_mapped=max_contig_mapped,
            )
        except OverflowError as exc:
            if bam_in is not None:
                bam_in.close()
                bam_in = None
            if vcf_out is not None:
                try:
                    vcf_out.close_reference()
                    vcf_out.close()
                except Exception:
                    pass
                for pth in (config.uncompressed_vcf_name, config.vcf, f"{config.vcf}.tbi"):
                    try:
                        os.unlink(pth)
                    except FileNotFoundError:
                        pass
            if snf_out is not None:
                try:
                    snf_out.close()
                except Exception:
                    pass
                try:
                    os.unlink(config.snf)
                except FileNotFoundError:
                    pass
            if psnf_out is not None:
                try:
                    psnf_out.close()
                except Exception:
                    pass
                try:
                    os.unlink(config.dev_population_snf)
                except FileNotFoundError:
                    pass
            if monitor:
                monitor.stop()
            util.fatal_error_main(str(exc))

        # Close parent BAM/CRAM handle before worker execution
        if bam_in is not None:
            bam_in.close()
            bam_in = None

        # Isolate per-task mutable config fields (average_regional_nm, qc_nm_threshold)
        # for concurrent thread-pool execution after contig_lengths and task_read_id_offset_mult are set.
        if use_thread_pool:
            for t in tasks:
                t.config = copy.copy(config)

        if contigs_with_tr_annotations < len(contig_lengths) and config.tandem_repeats != None:
            log.info(f"Info: {contigs_with_tr_annotations} of {len(contig_lengths)} contigs in the input sample have "
                     f"associated tandem repeat annotations.")

            if contigs_with_tr_annotations == 0:
                util.fatal_error_main("A tandem repeat annotations file was provided, but no matching "
                                      "annotations were found for any contig in the sample input file. "
                                      "Please check if the contig naming scheme in the tandem repeat "
                                      "annotations matches with the one in the input sample file.")

    elif config.mode == "combine":
        #
        # Process .snf headers
        #
        config.snf_input_info = []
        total_mapped = 0

        # List of filenames and optional sample label from tsv
        input_snfs_sample_ids: list[tuple[str, Optional[str]]] = []

        if len(config.input) == 1 and input_ext[0] == "tsv":
            log.info(f"Opening for reading: {config.input[0]} (loading list of .snf files and associated sample ids)")
            with open(config.input[0], "r") as tsv_handle:
                for line_index, line in enumerate(tsv_handle.readlines()):
                    line_strip = line.strip()
                    if len(line_strip) == 0 or line_strip[0] == "#":
                        continue
                    parts = line_strip.split("\t")
                    if len(parts) == 1:
                        snf_filename = parts[0]
                        sample_id = None
                    elif len(parts) == 2:
                        snf_filename = parts[0]
                        sample_id = parts[1]
                    else:
                        util.fatal_error_main(f"Invalid sample list .tsv : {config.input[0]} : "
                                              f"Line {line_index + 1} - expected either one or two columns "
                                              f"(first column: .snf filename, second column: optional sample id to "
                                              f"overrule the one specified in the .snf file)")
                    input_snfs_sample_ids.append((snf_filename, sample_id))
        elif input_ext[0] == "snf":
            input_snfs_sample_ids = [(item, None) for item in config.input]
        else:
            util.fatal_error_main("Failed to determine .snf files to be combined. Please specify either one or "
                                  "more .snf files OR a single .tsv file as input for multi-calling.")

        log.info("The following samples will be processed in multi-calling:")
        for snf_internal_id, (input_filename, sample_id) in enumerate(input_snfs_sample_ids):
            snf_in = snf.SNFile(config, open(input_filename, "rb"), filename=input_filename)
            snf_in.read_header()
            total_mapped += snf_in.header["snf_candidate_count"]
            contig_lengths = snf_in.header["config"]["contig_lengths"]
            if not config.dev_skip_snf_validation:
                if config.snf_block_size != snf_in.header["config"]["snf_block_size"]:
                    util.fatal_error_main(f"SNF block size differs for {input_filename}")
                if config.snf_format_version != snf_in.header["config"]["snf_format_version"]:
                    util.fatal_error_main(f"SNF format version for {input_filename} is not supported")
            if sample_id is None:
                if snf_in.header["config"]["sample_id"] is not None:
                    sample_id = snf_in.header["config"]["sample_id"]
                else:
                    sample_id, _ = os.path.splitext(os.path.basename(input_filename))
            config.snf_input_info.append({"internal_id": snf_internal_id, "sample_id": sample_id,
                                          "filename": input_filename})
            reqc_info = f' (Rerunning QC)' if snf_in.reqc else ''
            snf_in.close()
            log.info(f"    {input_filename} (sample ID in output VCF='{sample_id}'{reqc_info})")

        if not config.combine_consensus:
            for info in config.snf_input_info:
                config.sample_ids_vcf.append((info["internal_id"], info["sample_id"]))

        if snfp_filename := config.combine_population:
            from lagottosv.snfp import PopulationSNF
            snfp = PopulationSNF.open(snfp_filename)

        # TODO: Assure header consistency across multiple .snfs
        if to_process := (config.contig or config.regions_by_contig):
            contig_lengths = [(name, length) for name, length in contig_lengths if name in to_process]

        result_class = None
        if len(input_snfs_sample_ids) > config.combine_max_inmemory_results:
            log.info(f'Using tmp file aggregation for merge.')
            from lagottosv.result import CombineResultTmpFile
            result_class = CombineResultTmpFile

            if config.sort:
                log.warning(
                    f'Sniffles currently does not support sorting on a number of input files exceeding'
                    f'--combine-max-inmemory-results (currently set to {config.combine_max_inmemory_results}).' 
                    f'Unsorted calls will be written to result-{config.run_id}-*-unsorted.part.vcf. '
                    f'Result will be unsorted and uncompressed. To avoid this message please use either --no-sort ' 
                    f'or increase the number of in-memory results.'
                )
                if config.vcf_output_bgz:
                    config.vcf = config.uncompressed_vcf_name
                    config.no_sort = True
                    vcf_output_info_str += " WARN: unsorted and not indexed"
                    log.warning(f'Result will be unsorted and uncompressed')
                    # util.fatal_error_main('BGZ files require sorting, and thus are currently not
                    #                       supported for the given number of input files.')

        if config.dev_population_snf:
            from lagottosv.result import CombineResultTmpFilePopulationSNF
            result_class = CombineResultTmpFilePopulationSNF

        for contig_str, contig_length in contig_lengths:
            task = parallel.CombineTask(
                id=task_id,
                contig=contig_str,
                start=0,
                end=contig_length - 1,
                assigned_process_id=None,
                sv_id=0,
                config=config,
                result_class=result_class,
                regions=config.regions_by_contig.get(contig_str)
            )
            scattered = task.scatter()
            for st in scattered:
                task_work_estimate[st.id] = (len(st.block_indices), int(st.end - st.start))
            tasks.extend(scattered)
            if contig_str not in contig_tasks_intervals:
                contig_tasks_intervals[contig_str] = []
            contig_tasks_intervals[contig_str].append((task.start, task.end, task))
            task_id = tasks[-1].id + 1

        log.info(f"Verified headers for {len(input_snfs_sample_ids)} .snf files.")

    if config.mode != "genotype_vcf" and config.vcf is not None:
        vcf_out.write_header(contig_lengths)
    elif config.mode == "genotype_vcf":
        vcf_out.rewrite_header_genotype(vcf_in.header_str)

    #
    # Plan worker count, memory-budget cap, LPT task ordering, and adaptive BGZF threads
    #
    n_tasks = len(tasks)
    expected_emit_ids = sorted(t.id for t in tasks)

    if config.threads and n_tasks > 1:
        # LPT dispatch: largest mapped reads (or contig length / block count) first,
        # while task.id stays strictly in BAM/contig header order for exact VCF/SNF parity
        tasks = deque(
            sorted(
                tasks,
                key=lambda t: (
                    -task_work_estimate.get(t.id, (0, 0))[0],
                    -task_work_estimate.get(t.id, (0, 0))[1],
                    t.id,
                ),
            )
        )

    effective_workers = 0
    if config.threads:
        requested_workers = min(config.threads, max(1, n_tasks))
        mem_est = parallel.estimate_memory_model(
            config,
            contig_mapped_map,
            contig_lengths,
            requested_workers,
            use_thread_pool=use_thread_pool,
        )
        effective_workers = mem_est["effective_workers"]
        if config.memory_budget is not None:
            budget_mib = mem_est["budget_mib"]
            pred_mib = mem_est["predicted_peak_mib"]
            if effective_workers < requested_workers:
                log.info(
                    f"Memory budget {budget_mib:.0f} MiB (model: {mem_est['parent_mib']:.0f} MiB parent + "
                    f"{mem_est['worker_est_mib']:.0f} MiB/worker): capping parallel workers from "
                    f"{requested_workers} to {effective_workers} (predicted peak {pred_mib:.0f} MiB)."
                )
            elif pred_mib > budget_mib:
                log.warning(
                    f"Memory budget {budget_mib:.0f} MiB is below single-worker estimate "
                    f"({pred_mib:.0f} MiB); running with 1 worker while preserving exact SV calling."
                )
            else:
                log.info(
                    f"Memory budget {budget_mib:.0f} MiB allows all {effective_workers} requested workers "
                    f"(predicted peak {pred_mib:.0f} MiB)."
                )
            # Tighten per-worker recycle threshold proportionally when memory budget is active
            if monitor is not None and effective_workers > 0 and not use_thread_pool:
                per_w_kib = int(max(256.0, (budget_mib - mem_est["parent_mib"]) / effective_workers) * 1024.0)
                monitor.WORKER_MEMORY_LIMIT = min(monitor.WORKER_MEMORY_LIMIT, per_w_kib)

        if config.mode in ("call_sample", "genotype_vcf") and config.threads > 1 and 0 < effective_workers < config.threads:
            bgzf_threads = min(8, max(1, config.threads // effective_workers))
            for task in tasks:
                task.bgzf_threads = bgzf_threads

        if not use_thread_pool:
            before_fork_hook = None
            after_fork_hook = None
            if vcf_out is not None and config.reference is not None and config.mode in ("call_sample", "combine"):
                before_fork_hook = vcf_out.close_reference
                after_fork_hook = lambda: vcf_out.open_reference(generate_index=False)

            for pnum in range(effective_workers):
                processes.append(
                    parallel.SnifflesWorker(
                        process_id=pnum,
                        config=config,
                        tasks=tasks,
                        recycle_hint=monitor,
                        before_fork=before_fork_hook,
                        after_fork=after_fork_hook,
                    )
                )
    else:
        processes.append(parallel.SnifflesParentWorker(config=config, tasks=tasks))

    if config.vcf is not None and config.sort:
        task_id_calls = {}

    log.info("")
    if config.mode == "call_sample" or config.mode == "genotype_vcf":
        if config.input_is_cram:
            # CRAM file
            log.info(f"Analyzing alignments... (progress display disabled for CRAM input)")
        else:
            log.info(f"Analyzing {total_mapped} alignments total...")
    elif config.mode == "combine":
        log.info(f"Calling SVs across {len(config.snf_input_info)} samples ({total_mapped} candidates total)...")
    log.info("")

    #
    # Distribute analysis tasks to workers and collect results via event-driven wait
    #
    analysis_start_time = time.monotonic()

    for p in processes:
        p.start()

    # Open parent FASTA reference handle strictly after initial worker fork() on Darwin
    if vcf_out is not None and (config.mode == "call_sample" or config.mode == "combine"):
        vcf_out.open_reference(generate_index=False)

    # Refresh ResourceMonitor synchronously on MainThread inside the event loop below
    # rather than spawning a background thread, so SnifflesWorker.maybe_recycle() never
    # invokes os.fork() from a multithreaded parent process on macOS.
    if monitor:
        monitor.update()

    finished_tasks: list[parallel.Task] = []
    candidate_files: list[str] = []
    pending_results: dict[int, parallel.Task] = {}
    expected_task_ids: set[int] = set(expected_emit_ids)
    emitted_task_ids: set[int] = set()
    failed_task_ids: set[int] = set()
    worker_errors: list[str] = []
    task_crash_retries: dict[int, int] = {}
    max_task_crash_retries = 1
    emit_cursor = 0
    stream_emit = (config.mode in ("call_sample", "combine", "genotype_vcf"))
    max_buffered_results = max(4, effective_workers * 2)

    def _cleanup_partial_outputs() -> None:
        if vcf_out is not None:
            try:
                vcf_out.close_reference()
            except Exception:
                pass
            try:
                vcf_out.close()
            except Exception:
                pass
        if snf_out is not None:
            try:
                snf_out.close()
            except Exception:
                pass
        if psnf_out is not None:
            try:
                psnf_out.close()
            except Exception:
                pass

        for t_rem in list(pending_results.values()) + list(finished_tasks):
            res_obj = getattr(t_rem, "result", None)
            if res_obj is not None and hasattr(res_obj, "cleanup"):
                try:
                    res_obj.cleanup()
                except Exception:
                    pass
            cand_fn = getattr(res_obj, "candidate_filename", None)
            if cand_fn:
                try:
                    os.unlink(cand_fn)
                except FileNotFoundError:
                    pass

        for tmpfile in candidate_files:
            if tmpfile:
                try:
                    os.unlink(tmpfile)
                except FileNotFoundError:
                    pass

        paths_to_unlink: list[str] = []
        if config.vcf is not None:
            paths_to_unlink.extend([
                config.uncompressed_vcf_name,
                config.vcf,
                f"{config.vcf}.tbi",
                f"{config.uncompressed_vcf_name}.tbi",
            ])
        if config.snf is not None:
            paths_to_unlink.append(config.snf)
            if snf_out is not None:
                for res_item in getattr(snf_out, "_results", []):
                    part_fn = getattr(res_item, "snf_filename", None)
                    if part_fn:
                        paths_to_unlink.append(part_fn)
            for tid in expected_task_ids:
                paths_to_unlink.append(f"{config.snf}.tmp_{tid}.snf")
                paths_to_unlink.append(f"{config.snf}.tmp_{tid}.spill")
        if config.dev_population_snf:
            paths_to_unlink.append(config.dev_population_snf)

        seen_paths: set[str] = set()
        for pth in paths_to_unlink:
            if not pth or pth in seen_paths:
                continue
            seen_paths.add(pth)
            try:
                os.unlink(pth)
            except FileNotFoundError:
                pass

    def _record_task_error(t: parallel.Task) -> None:
        failed_task_ids.add(t.id)
        err_msg = str(t.result) if t.result is not None else "Task returned None result"
        worker_errors.append(f"Task #{t.id} ({t.contig}): {err_msg}")

    def _handle_crashed_task(crashed_task: Optional[parallel.Task], reason: str) -> None:
        if crashed_task is None:
            return
        retries = task_crash_retries.get(crashed_task.id, 0)
        if retries < max_task_crash_retries:
            task_crash_retries[crashed_task.id] = retries + 1
            log.warning(
                f"Requeuing crashed Task #{crashed_task.id} ({crashed_task.contig}) after unexpected worker exit "
                f"({reason}); retry {retries + 1}/{max_task_crash_retries}."
            )
            tasks.appendleft(crashed_task)
        else:
            failed_task_ids.add(crashed_task.id)
            msg = (
                f"Task #{crashed_task.id} ({crashed_task.contig}) exceeded crash retry limit "
                f"({retries}/{max_task_crash_retries}): {reason}"
            )
            worker_errors.append(msg)
            log.error(msg)

    def _drain_ready_results():
        nonlocal emit_cursor
        while emit_cursor < len(expected_emit_ids):
            next_id = expected_emit_ids[emit_cursor]
            if next_id not in pending_results:
                break
            t = pending_results.pop(next_id)
            if t.result is None or getattr(t.result, "error", False):
                _record_task_error(t)
                t.result = None
                emit_cursor += 1
                continue
            t.result.emit(vcf_out=vcf_out, snf_out=snf_out, **rkwargs)
            emitted_task_ids.add(t.id)
            if config.dev_output_candidates and config.mode == "call_sample":
                candidate_files.append(t.result.candidate_filename)
            # Release emitted SVCall objects immediately from parent RAM
            if hasattr(t.result, "svcalls") and config.mode == "call_sample":
                t.result.svcalls = []
            t.result = None
            emit_cursor += 1

    def _pop_next_task() -> Optional[parallel.Task]:
        if not tasks:
            return None
        # Bounded parent-memory backpressure: if pending out-of-order results reach cap,
        # prioritize the lowest task.id to unblock deterministic ordered emission
        if stream_emit and len(pending_results) >= max_buffered_results and emit_cursor < len(expected_emit_ids):
            min_idx = 0
            min_id = tasks[0].id
            for idx in range(1, len(tasks)):
                if tasks[idx].id < min_id:
                    min_id = tasks[idx].id
                    min_idx = idx
            t_sel = tasks[min_idx]
            del tasks[min_idx]
            return t_sel
        return tasks.popleft()

    if config.threads == 0:
        while any([p.run_parent() for p in processes if p.running]):
            time.sleep(0.01)
        for p in processes:
            p.finalize()
            for t in p.finished_tasks:
                if t.result is None or getattr(t.result, "error", False):
                    _record_task_error(t)
                else:
                    pending_results[t.id] = t
        if not worker_errors and not failed_task_ids:
            _drain_ready_results()
    elif use_thread_pool:
        def _run_task_in_thread(task_obj: parallel.Task) -> parallel.Task:
            try:
                res = task_obj.execute(None)
            except Exception as exc:
                msg = f"Error in worker thread while executing {task_obj}: {type(exc).__name__}: {exc}"
                logging.getLogger("lagottosv.worker").exception(msg)
                res = parallel.ErrorResult(msg, task_id=task_obj.id)
            task_obj.add_result(res)
            return task_obj

        in_flight: dict[concurrent.futures.Future, parallel.Task] = {}
        with concurrent.futures.ThreadPoolExecutor(
            max_workers=max(1, effective_workers),
            thread_name_prefix="lagottosv",
        ) as executor:
            for _ in range(max(1, effective_workers)):
                nxt = _pop_next_task()
                if nxt is None:
                    break
                in_flight[executor.submit(_run_task_in_thread, nxt)] = nxt

            while in_flight:
                done, _ = concurrent.futures.wait(
                    tuple(in_flight.keys()),
                    timeout=1.0,
                    return_when=concurrent.futures.FIRST_COMPLETED,
                )
                for fut in done:
                    orig_task = in_flight.pop(fut)
                    try:
                        completed = fut.result()
                    except Exception as exc:
                        orig_task.add_result(
                            parallel.ErrorResult(
                                f"Unhandled thread error for {orig_task}: {type(exc).__name__}: {exc}",
                                task_id=orig_task.id,
                            )
                        )
                        _record_task_error(orig_task)
                        continue

                    if completed.result is None or getattr(completed.result, "error", False):
                        _record_task_error(completed)
                        continue

                    if stream_emit:
                        pending_results[completed.id] = completed
                        _drain_ready_results()
                    else:
                        finished_tasks.append(completed)

                    if not worker_errors and not failed_task_ids:
                        nxt = _pop_next_task()
                        if nxt is not None:
                            in_flight[executor.submit(_run_task_in_thread, nxt)] = nxt

                if monitor:
                    monitor.poll_if_due(time.monotonic())
    else:
        # Initial dispatch to all workers immediately after start
        for p in processes:
            nxt = _pop_next_task()
            if nxt is not None:
                p.dispatch_task(nxt)
            else:
                p.shutdown_worker()

        last_liveness_check = time.monotonic()
        while any(p.running for p in processes):
            pipe_to_worker = {}
            hb_to_worker = {}
            wait_handles = []
            for p in processes:
                if p.running:
                    wait_handles.append(p.pipe_main)
                    pipe_to_worker[p.pipe_main] = p
                    wait_handles.append(p.heartbeat_main)
                    hb_to_worker[p.heartbeat_main] = p

            if not wait_handles:
                break

            ready_handles = multiprocessing.connection.wait(wait_handles, timeout=1.0)
            for h in ready_handles:
                if h in pipe_to_worker:
                    p = pipe_to_worker[h]
                    try:
                        completed = p.recv_result()
                    except Exception as exc:
                        log.exception(f'Unhandled error receiving result from worker {p.id}.')
                        try:
                            p.process.kill()
                        except Exception:
                            pass
                        crashed_task = p.task
                        p.task = None
                        p.running = False
                        _handle_crashed_task(crashed_task, f"worker {p.id} pipe failure: {type(exc).__name__}: {exc}")
                        continue

                    if completed is not None:
                        if completed.result is None or getattr(completed.result, "error", False):
                            _record_task_error(completed)
                            p.shutdown_worker()
                            continue
                        if stream_emit:
                            pending_results[completed.id] = completed
                            _drain_ready_results()
                        else:
                            finished_tasks.append(completed)

                    if worker_errors or failed_task_ids:
                        p.shutdown_worker()
                    else:
                        nxt = _pop_next_task()
                        if nxt is not None:
                            p.dispatch_task(nxt)
                        else:
                            p.shutdown_worker()
                elif h in hb_to_worker:
                    hb_to_worker[h].recv_heartbeat()

            now = time.monotonic()
            if now - last_liveness_check >= 1.0:
                last_liveness_check = now
                if monitor:
                    monitor.poll_if_due(now)
                for p in processes:
                    if p.running:
                        requeued = p.check_liveness(now)
                        if requeued is not None:
                            _handle_crashed_task(
                                requeued,
                                f"worker {p.id} exited unexpectedly (exitcode={p.process.exitcode})",
                            )

        for p in processes:
            p.finalize()

    log.info(f"Took {time.monotonic() - analysis_start_time:.2f}s.")
    log.info("")

    # Drain any remaining buffered results in deterministic task.id order if no errors occurred
    if not worker_errors and not failed_task_ids and len(tasks) == 0:
        if pending_results:
            for tid in sorted(pending_results):
                t = pending_results.pop(tid)
                if t.result is None or getattr(t.result, "error", False):
                    _record_task_error(t)
                    t.result = None
                    continue
                t.result.emit(vcf_out=vcf_out, snf_out=snf_out, **rkwargs)
                emitted_task_ids.add(t.id)
                if config.dev_output_candidates and config.mode == "call_sample":
                    candidate_files.append(t.result.candidate_filename)
                if hasattr(t.result, "svcalls") and config.mode == "call_sample":
                    t.result.svcalls = []
                t.result = None

        if finished_tasks:
            finished_tasks.sort(key=lambda task: task.id)
            for t in finished_tasks:
                if t.result is None or getattr(t.result, "error", False):
                    _record_task_error(t)
                    continue
                t.result.emit(vcf_out=vcf_out, snf_out=snf_out, **rkwargs)
                emitted_task_ids.add(t.id)
                if config.dev_output_candidates and config.mode == "call_sample":
                    candidate_files.append(t.result.candidate_filename)

    if worker_errors or failed_task_ids or len(tasks) > 0 or emitted_task_ids != expected_task_ids:
        missing_task_ids = sorted(expected_task_ids - emitted_task_ids)
        _cleanup_partial_outputs()
        err_detail = "; ".join(worker_errors) if worker_errors else "workers exited before completing all tasks"
        log.error(
            f"LagottoSV failed: worker errors or incomplete task set detected "
            f"(failed_task_ids={sorted(failed_task_ids)}, missing_task_ids={missing_task_ids}, "
            f"remaining_queued={len(tasks)}). Partial output files were removed. Details: {err_detail}"
        )
        if monitor:
            log.debug('Stopping resource monitoring.')
            monitor.stop()
        raise util.Sniffles2Exit(1)

    if config.dev_output_candidates and config.mode == "call_sample":
        from shutil import copyfileobj
        with open(config.dev_output_candidates, "w") as csv:
            csv.write('svtype,orientation_start,contig_start,pos_start,orientation_end,contig_end,pos_end,'
                      'filter,support_inline,support_split,support_ref\n')
            for tmpfile in candidate_files:
                with open(tmpfile, "r") as f:
                    copyfileobj(f, csv)
                os.unlink(tmpfile)

    if snf_out:
        snf_candidate_count = snf_out.write_results(config, contigs)
        snf_out.close()
        log.info(f"Wrote {snf_candidate_count} SV candidates to {config.snf} (for multi-sample calling).")

    if psnf_out:
        c = psnf_out.write_results(config, contigs)
        psnf_out.close()
        log.info(f'Wrote {c} SVs to population SNF.')

    if DEV_MONITOR_MEM:
        logging.debug(f"[DEV: Total memory usage={dbg_get_total_memory_usage_MB():.2f}MB]")

    if config.vcf is not None:
        vcf_out.close()
        if config.vcf_output_bgz:
            vcf_index_start_time = time.time()
            log.info(f"Generating index for {config.vcf}...")
            try:
                filename = pysam.tabix_index(config.uncompressed_vcf_name, preset="vcf", force=True)
            except:  # noqa
                log.exception(f'Error indexing VCF.')
            else:
                os.rename(filename, config.vcf)
                log.info(f"Indexing VCF output took {time.time() - vcf_index_start_time:.2f}s.")

    if (config.mode == "call_sample" or config.mode == "combine") and config.vcf is not None:
        log.info(f"Wrote {vcf_out.call_count} called SVs to {config.vcf} {vcf_output_info_str}")

    if monitor:
        log.debug(f'Stopping resource monitoring.')
        monitor.stop()


def main(argv: Optional[list[str]] = None) -> int:
    processes = []

    try:
        logging.config.dictConfig({
            'version': 1,
            'formatters': {
                'default': {
                    'format': '%(asctime)s %(levelname)s %(name)s (%(process)d): %(message)s'
                }
            },
            'handlers': {
                'console': {
                    'class': 'logging.StreamHandler',
                    'formatter': 'default',
                    'stream': 'ext://sys.stdout',
                }
            },
            'loggers': {
                'lagottosv.progress': {
                    'level': logging.WARNING,
                },
                'lagottosv.vcf': {
                    'level': logging.INFO,
                }
            },
            'root': {
                'level': logging.INFO,
                'handlers': ['console'],
            },
            'disable_existing_loggers': False,
        })
    except (ValueError, TypeError, AttributeError, ImportError):
        logging.exception('Error configuring loggers.')

    saved_argv = None
    if argv is not None:
        saved_argv = list(sys.argv)
        prog = saved_argv[0] if saved_argv else _version.EXECUTABLE_NAME
        sys.argv = [prog, *argv]

    try:
        Sniffles2_Main(processes)
        return 0
    except (util.Sniffles2Exit, SystemExit) as exit_code:
        alive_procs = [
            proc for proc in processes
            if getattr(proc, "process", None) is not None and proc.process.is_alive()
        ]
        if alive_procs:
            print("LagottoSV: Shutting down workers")
            for proc in alive_procs:
                try:
                    proc.process.terminate()
                except Exception:
                    pass
            for proc in alive_procs:
                try:
                    proc.process.join(2.0)
                except Exception:
                    pass
        code = exit_code.code
        if code is None:
            return 0
        if isinstance(code, int):
            return code
        return 1
    except Exception:
        logging.getLogger('lagottosv.main').exception('Unhandled error while running lagottosv.')
        return 1
    finally:
        if saved_argv is not None:
            sys.argv = saved_argv


if __name__ == "__main__":
    sys.exit(main())
