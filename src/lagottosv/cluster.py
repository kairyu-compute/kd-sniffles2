#!/usr/bin/env python3
#
# Sniffles2
# A fast structural variant caller for long-read sequencing data
#
# Created:     29.08.2021
# Author:      Moritz Smolka
# Maintainer:  Hermann Romanek
# Contact:     sniffles@romanek.at
#
import logging
from collections import defaultdict
from dataclasses import dataclass, field
import statistics
import math
from typing import Optional, Any, Generator, Iterator, TYPE_CHECKING

from lagottosv import sv

if TYPE_CHECKING:
    from lagottosv import leadprov


log = logging.getLogger(__name__)
_FLOAT_SQRT_OF_FRAC = getattr(statistics, "_float_sqrt_of_frac", None)


@dataclass(slots=True)
class Cluster:
    id: str
    svtype: str
    contig: str
    start: int
    end: int
    seed: int
    leads: list['leadprov.Lead']
    repeat: bool
    leads_long: Optional[list]
    hap_counts: tuple
    sa_counts: tuple = (0, 0.0)  # count and proportion compared to all leads (including long)
    mean_svlen: float = field(default=0.0, init=False, repr=False, compare=False)
    stdev_start: float = field(default=0.0, init=False, repr=False, compare=False)

    @property
    def span(self) -> Optional[int]:
        if self.end is None or self.start is None:
            return None

        return self.end - self.start

    def compute_metrics(self, max_n=100):
        leads = self.leads
        n_leads = len(leads)
        n = n_leads if n_leads < max_n else max_n
        if n == 0:
            self.mean_svlen = 0
            self.stdev_start = 0
            return

        if n > 1:
            step = n_leads // n
            # Preserve exact upstream range(0, len(leads), step) sampling and float(n) denominator
            x0 = leads[0].ref_start
            svlen_sum = 0
            s_ref = 0
            ss_ref = 0
            cnt = 0
            for i in range(0, n_leads, step):
                ld = leads[i]
                svlen_sum += ld.svlen
                d = ld.ref_start - x0
                s_ref += d
                ss_ref += d * d
                cnt += 1
            self.mean_svlen = svlen_sum / float(n)
            num = cnt * ss_ref - s_ref * s_ref
            if num <= 0:
                self.stdev_start = 0.0
            elif _FLOAT_SQRT_OF_FRAC is not None:
                self.stdev_start = _FLOAT_SQRT_OF_FRAC(num, cnt * (cnt - 1))
            else:
                self.stdev_start = math.sqrt(num / (cnt * (cnt - 1)))
        else:
            self.mean_svlen = leads[0].svlen
            self.stdev_start = 0

    def get_break(self, config=None):
        """
        Returns this cluster's single end breaks
        """
        if config is None:
            from lagottosv.config import SnifflesConfig
            config = SnifflesConfig.GLOBAL

        if self.leads_long and len(self.leads_long) >= config.dev_single_break_count:
            loc = int(statistics.median(lead.ref_start for lead in self.leads_long))
            mean_start = int(statistics.mean(lead.ref_start for lead in self.leads_long))
            if abs(loc - mean_start) < config.dev_single_break_dist:
                return loc
            else:
                return None
        else:
            return None

    def get_sa_count(self):
        all_leads = self.leads + self.leads_long if self.leads_long is not None else self.leads
        sa_count = sum([1 for lead in all_leads if lead.is_sa])
        self.sa_counts = (sa_count, sa_count/float(len(all_leads)))


def merge_inner(cluster, threshold):
    read_seq = {}
    for ld in cluster.leads:
        if ld.read_qname not in read_seq:
            read_seq[ld.read_qname] = []
        read_seq[ld.read_qname].append(ld)

    cluster.leads = []
    for qname in read_seq:
        read_seq[qname].sort(key=lambda k: k.ref_start)
        to_merge = read_seq[qname][0]

        curr_lead = to_merge

        last_ref_end = to_merge.ref_end
        last_qry_end = to_merge.qry_end
        last_ref_start = to_merge.ref_start
        last_qry_start = to_merge.qry_start

        for to_merge in read_seq[qname][1:]:
            merge = (threshold == -1) or ((abs(to_merge.ref_start - last_ref_end) < threshold or abs(to_merge.ref_start - last_ref_start) < threshold) and (
                        abs(to_merge.qry_start - last_qry_end) < threshold or abs(to_merge.qry_start - last_qry_start) < threshold)) and (curr_lead.strand == to_merge.strand)
            if merge:
                curr_lead.svlen += to_merge.svlen
                if to_merge.seq is None or curr_lead.seq is None:
                    curr_lead.seq = None
                else:
                    curr_lead.seq += to_merge.seq
            else:
                cluster.leads.append(curr_lead)
                curr_lead = to_merge
            last_ref_end = to_merge.ref_end
            last_qry_end = to_merge.qry_end
            last_ref_start = to_merge.ref_start
            last_qry_start = to_merge.qry_start

        cluster.leads.append(curr_lead)
    return cluster


def resplit(cluster, prop, binsize, merge_threshold_min, merge_threshold_frac):
    bins_leads = {}
    for lead in cluster.leads:
        bin = int(abs(prop(lead)) / binsize) * binsize
        if not bin in bins_leads:
            bins_leads[bin] = [lead]
        else:
            bins_leads[bin].append(lead)

    initial_clust = f'{len(bins_leads)}'
    new_clusters = list(sorted(bins_leads.keys()))
    i = 1
    while len(new_clusters) > 1 and i < len(new_clusters):
        last_cluster = new_clusters[i - 1]
        curr_cluster = new_clusters[i]
        merge_threshold = max(merge_threshold_min, min(curr_cluster, last_cluster) * merge_threshold_frac)
        merge = abs(curr_cluster - last_cluster) <= merge_threshold
        if merge:
            bins_leads[new_clusters[i]].extend(bins_leads[new_clusters[i - 1]])
            new_clusters.pop(i - 1)
            i = max(0, i - 2)
        else:
            i += 1

    # log.debug(f"resplit: {cluster.id}|{len(cluster.leads)}|{initial_clust}|{len(new_clusters)}")
    for cluster_index in new_clusters:
        new_cluster = Cluster(id=cluster.id + f".{cluster_index}",
                              svtype=cluster.svtype,
                              contig=cluster.contig,
                              start=cluster.start,
                              end=cluster.end,
                              seed=cluster.seed,
                              leads=bins_leads[cluster_index],
                              repeat=cluster.repeat,
                              leads_long=cluster.leads_long,
                              hap_counts=cluster.hap_counts)
        yield new_cluster


def resplit_bnd(cluster: 'Cluster', merge_threshold: int) -> Iterator['Cluster']:
    """
    Takes an unrefined cluster (all events within a region) and groups them by mate contig and mate ref start, then merges groups that are close to each other.
    """
    if len(cluster.leads) <= 1:  # Short-circuit if only one lead, yielding cluster as-is
        yield cluster
        return

    contigs_leads = defaultdict(lambda: defaultdict(list))

    # Split by mate contig and mate ref start
    for lead in cluster.leads:
        ld_ident = (lead.bnd_info.mate_contig, lead.bnd_info.is_first)
        pos_bin = int(lead.bnd_info.mate_ref_start / merge_threshold) * merge_threshold if merge_threshold > 0 else 0
        contigs_leads[ld_ident][pos_bin].append(lead)

    for ld_ident in contigs_leads:
        contig, _ = ld_ident
        bins = sorted(contigs_leads[ld_ident])
        curr_leads = [] + contigs_leads[ld_ident][bins[0]]
        last_bin = bins[0]
        position_bin = 0
        for position_bin in bins[1:]:
            if position_bin - last_bin <= merge_threshold:
                curr_leads.extend(contigs_leads[ld_ident][position_bin])
            else:
                if len(curr_leads):
                    new_cluster = Cluster(id=cluster.id + f".CHR2.{contig}.POS2.{position_bin}",
                                          svtype=cluster.svtype,
                                          contig=cluster.contig,
                                          start=cluster.start,
                                          end=cluster.end,
                                          seed=cluster.seed,
                                          leads=[k for k in curr_leads],
                                          repeat=cluster.repeat,
                                          leads_long=None,
                                          hap_counts=cluster.hap_counts)
                    yield new_cluster
                curr_leads = [] + contigs_leads[ld_ident][position_bin]
            last_bin = position_bin
        if len(curr_leads):
            new_cluster = Cluster(id=cluster.id + f".CHR2.{contig}.POS2.{position_bin}",
                                  svtype=cluster.svtype,
                                  contig=cluster.contig,
                                  start=cluster.start,
                                  end=cluster.end,
                                  seed=cluster.seed,
                                  leads=[k for k in curr_leads],
                                  repeat=cluster.repeat,
                                  leads_long=None,
                                  hap_counts=cluster.hap_counts)
            curr_leads = []
            yield new_cluster


def _yield_refined_cluster(svtype, cl, config, rust_store=None, cluster_idx=None):
    if len(cl.leads) == 0:
        return

    if svtype == "BND":
        if config.dev_no_resplit:
            yield cl
        else:
            for new_cluster in resplit_bnd(cl, merge_threshold=config.cluster_merge_bnd):
                yield new_cluster
    else:
        if svtype == "INS" or svtype == "DEL":
            if cl.repeat:
                merge_inner_threshold = -1
            else:
                merge_inner_threshold = config.cluster_merge_pos

            if svtype == "INS" and rust_store is not None and cluster_idx is not None:
                orig_leads = list(cl.leads)
                orig_svlens = [ld.svlen for ld in orig_leads]
                merge_inner(cl, merge_inner_threshold)
                updates = [
                    (idx, int(ld.svlen))
                    for idx, (ld, old_svlen) in enumerate(zip(orig_leads, orig_svlens))
                    if ld.svlen != old_svlen and ld.svlen is not None
                ]
                if updates:
                    rust_store.update_ins_cluster_svlens(cluster_idx, updates)
            else:
                merge_inner(cl, merge_inner_threshold)

        if not config.dev_no_resplit_repeat and not config.dev_no_resplit:
            for new_cluster in resplit(cl,
                                       prop=lambda lead: lead.svlen,
                                       binsize=config.cluster_resplit_binsize,
                                       merge_threshold_min=config.minsvlen,
                                       merge_threshold_frac=config.cluster_merge_len):
                yield new_cluster
        else:
            yield cl


def resolve(svtype, leadtab_provider, config, tr) -> Generator[Cluster | Any, None, list[Any] | None]:
    rust_store = getattr(leadtab_provider, "_rust_store", None)
    py_leadtab = getattr(leadtab_provider, "_leadtab", None)
    if rust_store is not None and (py_leadtab is None or not py_leadtab[svtype]):
        from lagottosv.leadprov import Lead
        from lagottosv.sv import SVCallBNDInfo

        n_clusters = rust_store.resolve_clusters(
            svtype,
            tr,
            int(config.dev_min_leads_cluster),
            int(config.cluster_binsize),
            bool(config.repeat),
            float(config.cluster_r),
            float(config.cluster_repeat_h),
            float(config.cluster_repeat_h_max),
            int(config.cluster_merge_bnd),
        )
        if n_clusters == 0:
            return []

        task_start = 0 if leadtab_provider.start is None else int(leadtab_provider.start)
        dump_handle = None
        if config.dev_dump_clusters:
            filename = f"{config.vcf}.clusters.{svtype}.{leadtab_provider.contig}.{leadtab_provider.start}.{leadtab_provider.end}.bed"
            print(f"Dumping clusters to {filename}")
            dump_handle = open(filename, "w")

        try:
            for c_idx in range(n_clusters):
                cl = rust_store.materialize_cluster(
                    svtype,
                    c_idx,
                    task_start,
                    Lead,
                    SVCallBNDInfo,
                    Cluster,
                )
                if config.dev_trace_read:
                    for ld in cl.leads:
                        if ld.read_qname in config.dev_trace_read:
                            print(
                                f"[DEV_TRACE_READ] [2/4] [cluster.resolve] Read lead {ld} is in cluster {cl.id}, "
                                f"containing a total of {len(cl.leads)} leads. {cl.leads}"
                            )
                if dump_handle is not None:
                    info = f"ID={cl.id}, #LEADS={len(cl.leads)}; "
                    for ld in cl.leads:
                        info += f"(ref_start={ld.ref_start},svlen={ld.svlen},source={ld.source}); "
                    dump_handle.write(f"{cl.contig}\t{cl.start}\t{cl.end}\t\"{info}\"\n")
                yield from _yield_refined_cluster(
                    svtype,
                    cl,
                    config,
                    rust_store=rust_store if svtype == "INS" else None,
                    cluster_idx=c_idx if svtype == "INS" else None,
                )
        finally:
            if dump_handle is not None:
                dump_handle.close()
        return []

    leadtab = leadtab_provider.leadtab[svtype]
    seeds = sorted(leadtab_provider.leadtab[svtype])
    hap_counts = leadtab_provider.leadhapcount[svtype]
    hap_ref = leadtab_provider.leadhapcount["REF"]

    if len(seeds) == 0:
        return []

    if hasattr(leadtab_provider, "query_hap_ref_bins"):
        ref_hp0, ref_hp1, ref_hp2 = leadtab_provider.query_hap_ref_bins(seeds)
    else:
        ref_hp0 = ref_hp1 = ref_hp2 = None

    # Initialize tandem repeat region handling
    tr_index = 0
    if tr is not None:
        tr_index = 0
        if len(tr) == 0:
            tr = None
        else:
            tr_start, tr_end = tr[tr_index]

    clusters = []
    for seed_index, seed in enumerate(seeds):

        within_tr = False
        if tr is not None and tr_index < len(tr):
            while tr_end < seed and tr_index + 1 < len(tr):
                tr_index += 1
                tr_start, tr_end = tr[tr_index]
            if tr_start < seed < tr_end:
                within_tr = True

        if svtype == "INS":
            leads = [lead for lead in leadtab[seed] if lead.svlen is not  None]
            leads_long = [lead for lead in leadtab[seed] if lead.svlen is None]
        else:
            leads = leadtab[seed]
            leads_long = None

        sv0, sv1, sv2 = hap_counts[seed]
        if ref_hp0 is not None:
            hapl_count_full = (sv0, sv1, sv2, int(ref_hp0[seed_index]), int(ref_hp1[seed_index]), int(ref_hp2[seed_index]))
        elif seed in hap_ref:
            hp0, hp1, hp2 = hap_ref[seed]
            hapl_count_full = (sv0, sv1, sv2, hp0, hp1, hp2)
        else:
            hapl_count_full = (sv0, sv1, sv2, 0, 0, 0)

        if len(leads) >= config.dev_min_leads_cluster:
            cluster = Cluster(id=f"CL.{svtype}.{leadtab_provider.contig}.{leadtab_provider.start}.{seed_index}",
                              svtype=svtype,
                              contig=leadtab_provider.contig,
                              start=seed,
                              end=seed + config.cluster_binsize,
                              seed=seed,
                              leads=leads,
                              repeat=within_tr or config.repeat,
                              leads_long=leads_long,
                              hap_counts=hapl_count_full)

            cluster.compute_metrics()
            clusters.append(cluster)

    # Merge clusters in O(M) using two stacks preserving exact i = max(0, i - 2) backtracking order
    cluster_count_initial = len(clusters)
    if len(clusters) > 1:
        cluster_r = config.cluster_r
        cfg_repeat = config.repeat
        repeat_h_max = config.cluster_repeat_h_max
        repeat_h = config.cluster_repeat_h
        is_bnd = (svtype == "BND")
        is_ins = (svtype == "INS")
        merge_bnd = config.cluster_merge_bnd

        left = [clusters[0]]
        right = clusters[:0:-1]
        while right:
            curr_cluster = left[-1]
            next_cluster = right[-1]

            inner_dist = next_cluster.start - curr_cluster.end
            outer_dist = next_cluster.end - curr_cluster.start
            s_curr = curr_cluster.stdev_start
            s_next = next_cluster.stdev_start
            min_stdev = s_curr if s_curr < s_next else s_next
            merge = inner_dist <= min_stdev * cluster_r
            if not merge and (cfg_repeat or curr_cluster.repeat or next_cluster.repeat):
                h_lim = (abs(curr_cluster.mean_svlen) + abs(next_cluster.mean_svlen)) * repeat_h
                if h_lim > repeat_h_max:
                    h_lim = repeat_h_max
                merge = outer_dist <= h_lim
            if not merge and is_bnd:
                merge = inner_dist <= merge_bnd

            if merge:
                right.pop()
                curr_cluster.leads += next_cluster.leads
                if is_ins:
                    curr_cluster.leads_long += next_cluster.leads_long
                curr_cluster.end = next_cluster.end
                curr_cluster.repeat = curr_cluster.repeat or next_cluster.repeat
                curr_cluster.compute_metrics()
                n_left = len(left)
                if n_left == 1:
                    if right:
                        left.append(right.pop())
                elif n_left >= 3:
                    right.append(left.pop())
                # n_left == 2 (old i == 1): max(0, 1 - 2) + 1 == 1 -> stay at index 1
            else:
                left.append(right.pop())
        clusters = left

    if config.dev_trace_read:
        for c in clusters:
            for ld in c.leads:
                if ld.read_qname in config.dev_trace_read:
                    print(f"[DEV_TRACE_READ] [2/4] [cluster.resolve] Read lead {ld} is in cluster {c.id}, containing a total of {len(c.leads)} leads. {c.leads}")

    if config.dev_dump_clusters:
        filename = f"{config.vcf}.clusters.{svtype}.{leadtab_provider.contig}.{leadtab_provider.start}.{leadtab_provider.end}.bed"
        print(f"Dumping clusters to {filename}")
        with open(filename, "w") as h:
            for c in clusters:
                info = f"ID={c.id}, #LEADS={len(c.leads)}; "
                for ld in c.leads:
                    info += f"(ref_start={ld.ref_start},svlen={ld.svlen},source={ld.source}); "
                h.write(f"{c.contig}\t{c.start}\t{c.end}\t\"{info}\"\n")

    for cluster in clusters:
        if len(cluster.leads) == 0:
            continue

        if svtype == "BND":
            if config.dev_no_resplit:
                yield cluster
            else:
                for new_cluster in resplit_bnd(cluster, merge_threshold=config.cluster_merge_bnd):
                    yield new_cluster
        else:
            if svtype == "INS" or svtype == "DEL":
                if cluster.repeat:
                    merge_inner_threshold = -1
                else:
                    merge_inner_threshold = config.cluster_merge_pos

                merge_inner(cluster, merge_inner_threshold)

            if not config.dev_no_resplit_repeat and not config.dev_no_resplit:
                for new_cluster in resplit(cluster,
                                           prop=lambda lead: lead.svlen,
                                           binsize=config.cluster_resplit_binsize,
                                           merge_threshold_min=config.minsvlen,
                                           merge_threshold_frac=config.cluster_merge_len):
                    yield new_cluster
            else:
                yield cluster


def resolve_block_groups(svtype, svcands, groups_initial, config):
    """For clustering groups of SVs for combining .snfs (multi-call)"""

    # TODO: Remove sorting
    groups = groups_initial
    for svcand in sorted(svcands, key=lambda cand: cand.support, reverse=True):
        best_group = None
        best_dist = math.inf

        if svtype == "BND":
            mate_contig, mate_ref_start = svcand.bnd_info.mate_contig, svcand.bnd_info.mate_ref_start
            for group in groups:
                # TODO: Favor bigger groups in placement
                dist = abs(group.pos_mean - svcand.pos) + abs(group.bnd_mate_ref_start_mean - mate_ref_start)
                if dist < best_dist and dist <= config.cluster_merge_bnd * 2 and group.bnd_mate_contig == mate_contig:
                    if not config.combine_separate_intra or svcand.sample_internal_id not in group.included_samples:
                        best_group = group
                        best_dist = dist
        else:
            for group in groups:
                # TODO: Favor bigger groups in placement
                dist = abs(group.pos_mean - svcand.pos) + abs(abs(group.len_mean) - abs(svcand.svlen))  # check if group.pos_mean is updated or stays the same for the first SV starting the group
                minlen = float(min(abs(group.len_mean), abs(svcand.svlen)))
                if minlen > 0 and dist < best_dist and dist <= config.combine_match * math.sqrt(minlen) and dist <= config.combine_match_max:
                    if (not config.combine_separate_intra or svcand.sample_internal_id not in group.included_samples) and group.align_call(svcand, config.combine_pctseq):
                        best_group = group
                        best_dist = dist

        if best_group is None:
            groups.append(
                sv.SVGroup.from_candidate(svcand)
            )
        else:
            best_group.add_candidate(svcand)
    return groups
