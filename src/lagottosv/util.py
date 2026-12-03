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
import bisect
import math
import re
import statistics
import sys
import time
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pysam import FastaFile

    from lagottosv.config import SnifflesConfig
    from lagottosv.sv import SVCall


class Sniffles2Exit(Exception):
    code: int = 1

    def __init__(self, code: int = 1):
        self.code = code
        super().__init__(code)


LagottoSVExit = Sniffles2Exit


_FLOAT_SQRT_OF_FRAC = getattr(statistics, "_float_sqrt_of_frac", None)


def stdev(nums):
    if not isinstance(nums, (list, tuple)):
        nums = list(nums)
    n = len(nums)
    if n <= 1:
        return 0
    x0 = nums[0]
    if type(x0) is int:
        s = 0
        ss = 0
        all_int = True
        for x in nums:
            if type(x) is not int:
                all_int = False
                break
            d = x - x0
            s += d
            ss += d * d
        if all_int:
            num = n * ss - s * s
            if num <= 0:
                return 0.0
            if _FLOAT_SQRT_OF_FRAC is not None:
                return _FLOAT_SQRT_OF_FRAC(num, n * (n - 1))
            return math.sqrt(num / (n * (n - 1)))
    return statistics.stdev(nums)


def median(nums):
    return int(statistics.median(nums))


def median_or_mode(nums):
    if not isinstance(nums, list):
        nums = list(nums)
    top = most_common(nums)
    if len(top) > 1 and (top[0][0] - top[1][0] < 2):
        return median_noavg(nums)
    else:
        return median_modes(nums)


def median_noavg(nums):
    s = sorted(nums)
    return s[len(s) >> 1]


def median_modes(nums):
    counts = {}
    for n in nums:
        counts[n] = counts.get(n, 0) + 1
    if len(counts) == 1:
        return next(iter(counts))
    threshold = max(counts.values()) - 3
    s = sorted(k for k, c in counts.items() if c > threshold)
    return s[len(s) >> 1]


def mean(nums):
    if not isinstance(nums, (list, tuple)):
        nums = list(nums)
    return sum(nums) / len(nums)


def mean_or_none(nums):
    if not isinstance(nums, (list, tuple)):
        nums = list(nums)
    if len(nums) == 0:
        return None
    else:
        return sum(nums) / len(nums)


def mean_or_none_round(nums):
    r = mean_or_none(nums)
    if r is None:
        return r
    else:
        return round(r)


def trim(nums, pct=25):
    s = sorted(nums)
    trim_n = int(len(s) / 100.0 * pct)
    if trim_n > 0:
        return s[trim_n:-trim_n]
    else:
        return s


def most_common(nums):
    counts = {}
    for n in nums:
        counts[n] = counts.get(n, 0) + 1
    return sorted(((c, k) for k, c in counts.items()), reverse=True)


def most_common_top(nums):
    counts = {}
    for n in nums:
        counts[n] = counts.get(n, 0) + 1
    max_c = max(counts.values())
    return min(k for k, c in counts.items() if c == max_c)


def error(msg):
    sys.stderr.write("LagottoSV Error: " + msg + "\n")
    sys.stderr.flush()


def fatal_error(msg):
    error(msg + " (Fatal error, exiting.)")
    exit(1)


def fatal_error_main(msg):
    error(msg + " (Fatal error, exiting.)")
    raise Sniffles2Exit


def load_tandem_repeats(filename, padding):
    contigs_tr = {}
    unsorted = False
    with open(filename, "r") as handle:
        for line in handle:
            parts = line.split("\t")
            if len(parts) >= 3:
                contig, start, end = parts[:3]
                start = int(start)
                end = int(end)
                if contig not in contigs_tr:
                    contigs_tr[contig] = []
                if len(contigs_tr[contig]) > 0:
                    last_start, last_end = contigs_tr[contig][-1]
                    if start < last_start:
                        unsorted = True
                contigs_tr[contig].append((max(0, int(start) - padding), int(end) + padding))

    if unsorted:
        print("Info: The tandem repeat annotations file was not sorted. Sorting it in-memory after loading... "
              "(please sort the .bed file once before to save time when running multiple samples)")
        sort_start = time.time()
        for contig in contigs_tr:
            contigs_tr[contig].sort()
        print(f"Info: Optional sorting of input tandem repeat annotations took {time.time() - sort_start:.2f}s.")

    return contigs_tr


def should_process_contig(contig: str, length: int, config: 'SnifflesConfig') -> bool:
    """
    Check if the given contig should be processed based on the configuration.
    """
    if config.contig and contig not in config.contig:
        return False

    if config.regions_by_contig and contig not in config.regions_by_contig:
        return False

    # Exclude contigs shorter than 1Mbp if not explicitly requested by: -c or by being included in the region bed file
    if not config.all_contigs and length < 1_000_000:
        return (config.contig and contig in config.contig) or (contig in config.regions_by_contig)

    return True


center = median_modes

ambiguous_iupac_symbols = 'RYSWKMBDHV'
ambiguity_cleanup_table = str.maketrans(ambiguous_iupac_symbols, 'N'*len(ambiguous_iupac_symbols))


class UnresolvedReferenceRegions:
    def __init__(self, reference_file: 'FastaFile', contig: str, precomputed_n_runs=None):
        self.contig = contig
        if precomputed_n_runs is not None:
            n_starts, n_ends = precomputed_n_runs
            self.regions: list[tuple[int, int]] = [
                (int(s), int(e))
                for s, e in zip(n_starts.tolist(), n_ends.tolist())
                if (e - s) >= 100
            ]
        else:
            from lagottosv.coverage_engine import scan_reference_n_runs
            fname = getattr(reference_file, "filename", None)
            if fname is not None:
                path_str = fname.decode("utf-8") if isinstance(fname, (bytes, bytearray)) else str(fname)
                n_starts, n_ends = scan_reference_n_runs(path_str, contig, regions=None)
                self.regions = [
                    (int(s), int(e))
                    for s, e in zip(n_starts.tolist(), n_ends.tolist())
                    if (e - s) >= 100
                ]
            else:
                ref = reference_file.fetch(contig)
                self.regions = sorted(m.span() for m in re.finditer('N{100,}', ref))

    def get_N_percentage(self, call: 'SVCall') -> float:
        """
        Calculate the percentage of bases of the given call being inside unresolved reference regions.
        """
        if not self.regions or call.end <= call.pos:
            return 0.0

        unresolved_bases = 0
        idx = bisect.bisect_left(self.regions, (call.pos, call.end))

        if idx > 0:
            s, e = self.regions[idx - 1]
            if e > call.pos:
                unresolved_bases += min(call.end, e) - call.pos

        for s, e in self.regions[idx:]:
            if s >= call.end:
                break
            unresolved_bases += min(call.end, e) - max(call.pos, s)

        return unresolved_bases / (call.end - call.pos) * 100
