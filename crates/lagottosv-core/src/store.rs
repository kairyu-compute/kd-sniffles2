//! Compact Rust storage for leads, read metadata, interned read names, insertion sequences,
//! breakend payloads, and CSR per-svtype bin indexing.

use std::collections::HashMap;
use std::mem::size_of;

use pyo3::exceptions::{PyIndexError, PyMemoryError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyString, PyTuple};

use crate::coverage::{CoverageData, HapRefStore, PyRustCoverage};

pub const SV_INS: u8 = 0;
pub const SV_DEL: u8 = 1;
pub const SV_DUP: u8 = 2;
pub const SV_INV: u8 = 3;
pub const SV_BND: u8 = 4;
pub const SV_SINGLE_LEFT: u8 = 5;
pub const SV_SINGLE_RIGHT: u8 = 6;
pub const NUM_SVTYPES: usize = 7;

pub const SVLEN_NONE: i32 = i32::MIN;
pub const PAYLOAD_NONE: u32 = u32::MAX;

// CompactLead.flags bit masks
pub const FLAG_IS_REV: u8 = 1 << 0;
pub const FLAG_IS_SA: u8 = 1 << 1;
pub const FLAG_SOURCE_SHIFT: u8 = 2;
pub const FLAG_SOURCE_MASK: u8 = 0b11 << FLAG_SOURCE_SHIFT;
pub const FLAG_READ_LEN_ZERO: u8 = 1 << 4;
pub const FLAG_BND_SA_META: u8 = 1 << 5;

pub const SOURCE_INLINE: u8 = 0;
pub const SOURCE_BND_SA: u8 = 1;
pub const SOURCE_SPLIT_PRIM: u8 = 2;
pub const SOURCE_SPLIT_SUP: u8 = 3;

// ReadMeta.flags bit masks
pub const RM_FLAG_HAS_NM: u8 = 1 << 0;

// BndEntry.flags bit masks
pub const BND_FLAG_IS_FIRST: u8 = 1 << 0;
pub const BND_FLAG_IS_REVERSE: u8 = 1 << 1;
pub const BND_FLAG_HAS_SA_NM: u8 = 1 << 2;

pub const SVTYPE_NAMES: [&str; NUM_SVTYPES] = [
    "INS",
    "DEL",
    "DUP",
    "INV",
    "BND",
    "SINGLE_LEFT",
    "SINGLE_RIGHT",
];

pub const SOURCE_NAMES: [&str; 4] = ["INLINE", "BND_SA", "SPLIT_PRIM", "SPLIT_SUP"];

#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CompactLead {
    pub read_id: i64,      // 0..8
    pub ref_start: i32,    // 8..12
    pub ref_end: i32,      // 12..16
    pub qry_start: i32,    // 16..20
    pub qry_end: i32,      // 20..24
    pub svlen: i32,        // 24..28 (i32::MIN == None)
    pub read_meta_id: u32, // 28..32
    pub payload_id: u32,   // 32..36 (u32::MAX == None)
    pub contig_id: u32,    // 36..40
    pub bin_pos: i32,      // 40..44
    pub mapq: u8,          // 44
    pub svtype: u8,        // 45
    pub flags: u8,         // 46
    pub hap_hint: u8,      // 47
}

const _: () = assert!(size_of::<CompactLead>() == 48);

#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ReadMeta {
    pub nm: f64,           // 0..8
    pub read_id: i64,      // 8..16
    pub qname_offset: u32, // 16..20
    pub read_len: u32,     // 20..24
    pub phase_set_id: u32, // 24..28 (0 == "NULL")
    pub qname_len: u16,    // 28..30
    pub hap: u8,           // 30 (0, 1, 2, or 255 -> overflow map)
    pub flags: u8,         // 31
}

const _: () = assert!(size_of::<ReadMeta>() == 32);

#[derive(Clone, Copy, Debug)]
pub struct SeqEntry {
    pub offset: u32,
    pub len: u32,
    pub page_idx: u16,
    pub encoding: u8, // 0 = empty, 1 = 2-bit ACGT (4 bases/byte), 2 = 4-bit NT16 (2 bases/byte)
    pub _pad: u8,
}

const SEQ_PAGE_BYTES: usize = 16 * 1024 * 1024;
const SEQ_ENC_EMPTY: u8 = 0;
const SEQ_ENC_2BIT: u8 = 1;
const SEQ_ENC_4BIT: u8 = 2;

const TWO_BIT_TO_ASCII: [u8; 4] = *b"ACGT";

pub struct SeqSlab {
    pub pages: Vec<Vec<u8>>,
    pub entries: Vec<SeqEntry>,
}

impl Default for SeqSlab {
    fn default() -> Self {
        Self {
            pages: Vec::new(),
            entries: Vec::new(),
        }
    }
}

impl SeqSlab {
    pub fn nbytes(&self) -> usize {
        let p_bytes: usize = self.pages.iter().map(|p| p.capacity()).sum();
        p_bytes + self.entries.capacity() * size_of::<SeqEntry>()
    }

    pub fn clear(&mut self) {
        self.pages = Vec::new();
        self.entries = Vec::new();
    }

    fn alloc_slice(&mut self, n_bytes: usize) -> (u16, u32) {
        let need_new = match self.pages.last() {
            None => true,
            Some(p) => p.len() + n_bytes > p.capacity(),
        };
        if need_new {
            let cap = SEQ_PAGE_BYTES.max(n_bytes);
            self.pages.push(Vec::with_capacity(cap));
        }
        let page_idx = (self.pages.len() - 1) as u16;
        let page = self.pages.last_mut().unwrap();
        let off = page.len() as u32;
        page.resize(page.len() + n_bytes, 0);
        (page_idx, off)
    }

    /// Encode BAM 4-bit packed sequence slice `[start, end)` directly into 2-bit ACGT (4 bases/byte)
    /// when all bases are in {A,C,G,T}, or lossless 4-bit NT16 (2 bases/byte) otherwise.
    pub fn push_bam_slice(&mut self, packed: &[u8], start: usize, end: usize) -> u32 {
        let id = self.entries.len() as u32;
        if end <= start {
            self.entries.push(SeqEntry {
                offset: 0,
                len: 0,
                page_idx: 0,
                encoding: SEQ_ENC_EMPTY,
                _pad: 0,
            });
            return id;
        }

        let slen = end - start;
        // Check if every 4-bit BAM nibble is pure ACGT (1=A, 2=C, 4=G, 8=T)
        let mut pure_acgt = true;
        for k in start..end {
            let nib = (packed[k >> 1] >> (((!k) & 1) << 2)) & 0x0F;
            if nib != 1 && nib != 2 && nib != 4 && nib != 8 {
                pure_acgt = false;
                break;
            }
        }

        if pure_acgt {
            let n_bytes = (slen + 3) / 4;
            let (page_idx, off) = self.alloc_slice(n_bytes);
            let dst = &mut self.pages[page_idx as usize][off as usize..off as usize + n_bytes];
            let mut dst_i = 0usize;
            let mut k = start;
            while k + 4 <= end {
                let n0 = (packed[k >> 1] >> (((!k) & 1) << 2)) & 0x0F;
                let n1 = (packed[(k + 1) >> 1] >> (((!(k + 1)) & 1) << 2)) & 0x0F;
                let n2 = (packed[(k + 2) >> 1] >> (((!(k + 2)) & 1) << 2)) & 0x0F;
                let n3 = (packed[(k + 3) >> 1] >> (((!(k + 3)) & 1) << 2)) & 0x0F;
                let b0 = match n0 { 1 => 0u8, 2 => 1, 4 => 2, _ => 3 };
                let b1 = match n1 { 1 => 0u8, 2 => 1, 4 => 2, _ => 3 };
                let b2 = match n2 { 1 => 0u8, 2 => 1, 4 => 2, _ => 3 };
                let b3 = match n3 { 1 => 0u8, 2 => 1, 4 => 2, _ => 3 };
                dst[dst_i] = b0 | (b1 << 2) | (b2 << 4) | (b3 << 6);
                dst_i += 1;
                k += 4;
            }
            if k < end {
                let mut byte = 0u8;
                let mut shift = 0u32;
                while k < end {
                    let n = (packed[k >> 1] >> (((!k) & 1) << 2)) & 0x0F;
                    let b = match n { 1 => 0u8, 2 => 1, 4 => 2, _ => 3 };
                    byte |= b << shift;
                    shift += 2;
                    k += 1;
                }
                dst[dst_i] = byte;
            }
            self.entries.push(SeqEntry {
                offset: off,
                len: slen as u32,
                page_idx,
                encoding: SEQ_ENC_2BIT,
                _pad: 0,
            });
        } else {
            let n_bytes = (slen + 1) / 2;
            let (page_idx, off) = self.alloc_slice(n_bytes);
            let dst = &mut self.pages[page_idx as usize][off as usize..off as usize + n_bytes];
            if (start & 1) == 0 {
                // Fast aligned copy of packed 4-bit bytes
                dst.copy_from_slice(&packed[start >> 1..(start >> 1) + n_bytes]);
            } else {
                let mut out_i = 0usize;
                let mut k = start;
                while k < end {
                    let hi = (packed[k >> 1] >> (((!k) & 1) << 2)) & 0x0F;
                    let lo = if k + 1 < end {
                        (packed[(k + 1) >> 1] >> (((!(k + 1)) & 1) << 2)) & 0x0F
                    } else {
                        0
                    };
                    dst[out_i] = (hi << 4) | lo;
                    out_i += 1;
                    k += 2;
                }
            }
            self.entries.push(SeqEntry {
                offset: off,
                len: slen as u32,
                page_idx,
                encoding: SEQ_ENC_4BIT,
                _pad: 0,
            });
        }
        id
    }

    pub fn decode_into(&self, id: u32, out: &mut Vec<u8>) {
        out.clear();
        let entry = self.entries[id as usize];
        let slen = entry.len as usize;
        if slen == 0 || entry.encoding == SEQ_ENC_EMPTY {
            return;
        }
        out.reserve(slen);
        let page = &self.pages[entry.page_idx as usize];
        let off = entry.offset as usize;
        if entry.encoding == SEQ_ENC_2BIT {
            let n_full = slen / 4;
            let src = &page[off..off + (slen + 3) / 4];
            for &byte in &src[..n_full] {
                out.push(TWO_BIT_TO_ASCII[(byte & 0x03) as usize]);
                out.push(TWO_BIT_TO_ASCII[((byte >> 2) & 0x03) as usize]);
                out.push(TWO_BIT_TO_ASCII[((byte >> 4) & 0x03) as usize]);
                out.push(TWO_BIT_TO_ASCII[((byte >> 6) & 0x03) as usize]);
            }
            let rem = slen & 3;
            if rem > 0 {
                let byte = src[n_full];
                for r in 0..rem {
                    out.push(TWO_BIT_TO_ASCII[((byte >> (r * 2)) & 0x03) as usize]);
                }
            }
        } else {
            let n_bytes = (slen + 1) / 2;
            crate::neon::decode_seq_slice_append(&page[off..off + n_bytes], 0, slen, out);
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct BndEntry {
    pub mate_contig_id: u32,
    pub mate_ref_start: i32,
    pub sa_nm: i64,
    pub flags: u8,
}

#[derive(Clone, Copy, Debug)]
pub struct BinSlice {
    pub bin_pos: i32,
    pub start: u32,
    pub normal_end: u32,
    pub end: u32,
    pub hap: [u16; 3],
}

#[derive(Clone, Copy, Debug)]
pub struct MergedClusterDesc {
    pub seed_index: u32,
    pub start: i64,
    pub end: i64,
    pub seed: i64,
    pub normal_start: u32,
    pub normal_end: u32,
    pub long_start: u32,
    pub long_end: u32,
    pub repeat: bool,
    pub hap_counts: [i64; 6],
    pub mean_svlen: f64,
    pub stdev_start: f64,
}

pub fn svtype_str_to_idx(name: &str) -> Option<u8> {
    match name {
        "INS" => Some(SV_INS),
        "DEL" => Some(SV_DEL),
        "DUP" => Some(SV_DUP),
        "INV" => Some(SV_INV),
        "BND" => Some(SV_BND),
        "SINGLE_LEFT" => Some(SV_SINGLE_LEFT),
        "SINGLE_RIGHT" => Some(SV_SINGLE_RIGHT),
        _ => None,
    }
}

pub struct LeadStoreInner {
    pub main_contig: String,
    pub contig_length: i64,
    pub read_id: i64,
    pub read_count: i64,
    pub average_regional_nm: f64,
    pub overflow: u64,

    // Interned strings
    pub contigs: Vec<String>,
    pub contig_map: HashMap<Vec<u8>, u32>,
    pub phase_sets: Vec<String>,
    pub phase_set_map: HashMap<Vec<u8>, u32>,

    // Compact read metadata & arenas
    pub read_metas: Vec<ReadMeta>,
    pub qname_arena: Vec<u8>,
    pub rare_hp_map: HashMap<u32, i64>,

    // Payloads
    pub seq_slab: SeqSlab,
    pub bnd_entries: Vec<BndEntry>,

    // Per-svtype storage
    pub raw_leads: [Vec<CompactLead>; NUM_SVTYPES],
    pub bin_counts: [HashMap<i32, (u32, [u16; 3])>; NUM_SVTYPES],
    pub bins_built: [bool; NUM_SVTYPES],
    pub bins: [Vec<BinSlice>; NUM_SVTYPES],
    pub leadcounts: [u64; NUM_SVTYPES],

    // Resolved clusters per svtype (populated by resolve_clusters, cleared by drop_svtype)
    pub resolved_clusters: [Vec<MergedClusterDesc>; NUM_SVTYPES],
    pub active_normal: [Vec<u32>; NUM_SVTYPES],
    pub active_long: [Vec<u32>; NUM_SVTYPES],

    // External leads (out of region or on another contig)
    pub externals: Vec<CompactLead>,

    // Haplotype reference interval counts
    pub hap_ref: HapRefStore,
}

impl LeadStoreInner {
    pub fn new(contig: &str, contig_length: i64, read_id_offset: i64) -> Self {
        let mut contig_map = HashMap::new();
        contig_map.insert(contig.as_bytes().to_vec(), 0u32);
        let mut phase_set_map = HashMap::new();
        phase_set_map.insert(b"NULL".to_vec(), 0u32);

        Self {
            main_contig: contig.to_string(),
            contig_length,
            read_id: read_id_offset,
            read_count: 0,
            average_regional_nm: 0.0,
            overflow: 0,
            contigs: vec![contig.to_string()],
            contig_map,
            phase_sets: vec!["NULL".to_string()],
            phase_set_map,
            read_metas: Vec::new(),
            qname_arena: Vec::new(),
            rare_hp_map: HashMap::new(),
            seq_slab: SeqSlab::default(),
            bnd_entries: Vec::new(),
            raw_leads: Default::default(),
            bin_counts: Default::default(),
            bins_built: [false; NUM_SVTYPES],
            bins: Default::default(),
            leadcounts: [0; NUM_SVTYPES],
            resolved_clusters: Default::default(),
            active_normal: Default::default(),
            active_long: Default::default(),
            externals: Vec::new(),
            hap_ref: HapRefStore::default(),
        }
    }

    #[inline]
    pub fn intern_contig(&mut self, bytes: &[u8]) -> u32 {
        if bytes == self.main_contig.as_bytes() {
            return 0;
        }
        if let Some(&id) = self.contig_map.get(bytes) {
            return id;
        }
        let id = self.contigs.len() as u32;
        let s = String::from_utf8_lossy(bytes).into_owned();
        self.contigs.push(s);
        self.contig_map.insert(bytes.to_vec(), id);
        id
    }

    #[inline]
    pub fn intern_phase_set(&mut self, bytes: &[u8]) -> u32 {
        if bytes == b"NULL" {
            return 0;
        }
        if let Some(&id) = self.phase_set_map.get(bytes) {
            return id;
        }
        let id = self.phase_sets.len() as u32;
        let s = String::from_utf8_lossy(bytes).into_owned();
        self.phase_sets.push(s);
        self.phase_set_map.insert(bytes.to_vec(), id);
        id
    }

    #[inline]
    pub fn push_read_meta(
        &mut self,
        read_id: i64,
        qname: &[u8],
        read_len: u32,
        nm: f64,
        has_nm_val: bool,
        hp_val: i64,
        ps_bytes: &[u8],
    ) -> Result<u32, String> {
        let qname_off = self.qname_arena.len();
        if qname_off > (u32::MAX as usize) || qname.len() > (u16::MAX as usize) {
            return Err("ReadNameArena capacity exceeded".to_string());
        }
        self.qname_arena.extend_from_slice(qname);
        let phase_set_id = self.intern_phase_set(ps_bytes);
        let meta_id = self.read_metas.len() as u32;
        let hap_u8 = if (0..=2).contains(&hp_val) {
            hp_val as u8
        } else {
            self.rare_hp_map.insert(meta_id, hp_val);
            255u8
        };
        self.read_metas.push(ReadMeta {
            nm,
            read_id,
            qname_offset: qname_off as u32,
            read_len,
            phase_set_id,
            qname_len: qname.len() as u16,
            hap: hap_u8,
            flags: if has_nm_val { RM_FLAG_HAS_NM } else { 0 },
        });
        Ok(meta_id)
    }

    #[inline]
    pub fn push_bam_seq_slice(&mut self, packed: &[u8], start: usize, end: usize) -> u32 {
        self.seq_slab.push_bam_slice(packed, start, end)
    }

    pub fn trim_excess_capacity(&mut self) {
        for v in &mut self.raw_leads {
            if v.capacity() > v.len() + v.len() / 4 + 4096 {
                v.shrink_to_fit();
            }
        }
        if self.read_metas.capacity() > self.read_metas.len() + self.read_metas.len() / 4 + 4096 {
            self.read_metas.shrink_to_fit();
        }
        if self.qname_arena.capacity() > self.qname_arena.len() + self.qname_arena.len() / 4 + 65536 {
            self.qname_arena.shrink_to_fit();
        }
        if self.seq_slab.entries.capacity()
            > self.seq_slab.entries.len() + self.seq_slab.entries.len() / 4 + 4096
        {
            self.seq_slab.entries.shrink_to_fit();
        }
    }

    #[inline]
    pub fn push_bnd(&mut self, entry: BndEntry) -> u32 {
        let id = self.bnd_entries.len() as u32;
        self.bnd_entries.push(entry);
        id
    }

    #[inline]
    pub fn ins_bin_count(&self, bin_pos: i32) -> u32 {
        self.bin_counts[SV_INS as usize]
            .get(&bin_pos)
            .map(|&(c, _)| c)
            .unwrap_or(0)
    }

    #[inline]
    pub fn record_in_region_lead(
        &mut self,
        mut lead: CompactLead,
        hp_val: i64,
        consensus_max_reads_bin: u32,
    ) {
        let sv_idx = lead.svtype as usize;
        let bin_pos = lead.bin_pos;
        let entry = self.bin_counts[sv_idx]
            .entry(bin_pos)
            .or_insert((0u32, [0u16; 3]));
        entry.0 += 1;
        if entry.0 > consensus_max_reads_bin && lead.svtype == SV_INS {
            lead.payload_id = PAYLOAD_NONE;
        }
        if (0..=2).contains(&hp_val) {
            let h = hp_val as usize;
            if entry.1[h] < u16::MAX {
                entry.1[h] += 1;
            } else {
                self.overflow += 1;
            }
        }
        self.raw_leads[sv_idx].push(lead);
        self.leadcounts[sv_idx] += 1;
        self.bins_built[sv_idx] = false;
    }

    pub fn ensure_bins_built(&mut self, sv_idx: usize) {
        if self.bins_built[sv_idx] {
            return;
        }
        let leads = &mut self.raw_leads[sv_idx];
        let bins = &mut self.bins[sv_idx];
        bins.clear();

        if leads.is_empty() {
            self.bin_counts[sv_idx].clear();
            self.bin_counts[sv_idx].shrink_to_fit();
            self.bins_built[sv_idx] = true;
            return;
        }

        // Stable sort groups each bin_pos contiguously in exact insertion order;
        // for INS, puts normal leads (svlen != SVLEN_NONE) before long_ins leads within each bin.
        if sv_idx == SV_INS as usize {
            leads.sort_by_key(|l| (l.bin_pos, l.svlen == SVLEN_NONE));
        } else {
            leads.sort_by_key(|l| l.bin_pos);
        }

        let bin_map = &self.bin_counts[sv_idx];
        let mut i = 0usize;
        let n = leads.len();
        while i < n {
            let bp = leads[i].bin_pos;
            let start = i;
            while i < n && leads[i].bin_pos == bp {
                i += 1;
            }
            let end = i;
            let normal_end = if sv_idx == SV_INS as usize {
                let mut ne = start;
                while ne < end && leads[ne].svlen != SVLEN_NONE {
                    ne += 1;
                }
                ne
            } else {
                end
            };
            let hap = bin_map.get(&bp).map(|&(_, h)| h).unwrap_or([0u16; 3]);
            bins.push(BinSlice {
                bin_pos: bp,
                start: start as u32,
                normal_end: normal_end as u32,
                end: end as u32,
                hap,
            });
        }

        // Free temporary HashMap immediately once CSR bins are built
        self.bin_counts[sv_idx] = HashMap::new();
        self.bins_built[sv_idx] = true;
    }

    /// Fast Rust equivalent of `DuplicationGenotyper._calculate_support` without materializing Lead objects.
    pub fn count_ins_support_in_range(
        &mut self,
        lo: i64,
        hi: i64,
        lower_size: f64,
        upper_size: f64,
    ) -> usize {
        self.ensure_bins_built(SV_INS as usize);
        let bins = &self.bins[SV_INS as usize];
        if bins.is_empty() {
            return 0;
        }
        let leads = &self.raw_leads[SV_INS as usize];
        let mut idx = bins.partition_point(|b| (b.bin_pos as i64) < lo);
        let mut ins_support = 0usize;
        while idx < bins.len() {
            let b = bins[idx];
            let k = b.bin_pos as i64;
            if k >= hi {
                break;
            }
            if (k - lo) % 100 == 0 {
                for ld in &leads[b.start as usize..b.normal_end as usize] {
                    let svl = ld.svlen as f64;
                    if svl > lower_size && svl < upper_size {
                        ins_support += 1;
                    }
                }
            }
            idx += 1;
        }
        ins_support
    }

    pub fn drop_ins_sequences(&mut self) {
        self.seq_slab.clear();
    }

    pub fn update_ins_cluster_svlens(&mut self, cluster_idx: usize, updates: &[(usize, i32)]) {
        let sv_idx = SV_INS as usize;
        if cluster_idx >= self.resolved_clusters[sv_idx].len() {
            return;
        }
        let desc = self.resolved_clusters[sv_idx][cluster_idx];
        let base = desc.normal_start as usize;
        let active = &self.active_normal[sv_idx];
        let leads = &mut self.raw_leads[sv_idx];
        for &(rel_idx, new_svlen) in updates {
            let pos = base + rel_idx;
            if pos < desc.normal_end as usize {
                let raw_i = active[pos] as usize;
                leads[raw_i].svlen = new_svlen;
            }
        }
    }

    pub fn drop_svtype(&mut self, sv_idx: usize) {
        if sv_idx < NUM_SVTYPES {
            self.raw_leads[sv_idx] = Vec::new();
            self.bin_counts[sv_idx] = HashMap::new();
            self.bins[sv_idx] = Vec::new();
            self.resolved_clusters[sv_idx] = Vec::new();
            self.active_normal[sv_idx] = Vec::new();
            self.active_long[sv_idx] = Vec::new();
            self.bins_built[sv_idx] = true;
            if sv_idx == SV_BND as usize {
                self.bnd_entries = Vec::new();
            }
        }
    }

    pub fn drop_all_leads(&mut self) {
        for sv_idx in 0..NUM_SVTYPES {
            self.drop_svtype(sv_idx);
        }
        self.read_metas = Vec::new();
        self.qname_arena = Vec::new();
        self.rare_hp_map = HashMap::new();
        self.seq_slab.clear();
        self.bnd_entries = Vec::new();
        self.externals = Vec::new();
        self.hap_ref = HapRefStore::default();
    }

    pub fn materialize_one_lead(
        &self,
        py: Python<'_>,
        ld: &CompactLead,
        lead_cls: &Bound<'_, PyAny>,
        bnd_info_cls: &Bound<'_, PyAny>,
        interned_svtypes: &[Bound<'_, PyString>; NUM_SVTYPES],
        interned_sources: &[Bound<'_, PyString>; 4],
        interned_plus: &Bound<'_, PyString>,
        interned_minus: &Bound<'_, PyString>,
        interned_haps: &[Bound<'_, PyString>; 3],
        interned_null: &Bound<'_, PyString>,
        qname_cache: &mut HashMap<u32, Py<PyString>>,
    ) -> PyResult<Py<PyAny>> {
        let meta = &self.read_metas[ld.read_meta_id as usize];
        let qname_obj: Py<PyString> = if let Some(cached) = qname_cache.get(&ld.read_meta_id) {
            cached.clone_ref(py)
        } else {
            let qs = meta.qname_offset as usize;
            let qe = qs + meta.qname_len as usize;
            let qbytes = &self.qname_arena[qs..qe];
            let qstr = std::str::from_utf8(qbytes)
                .map(|s| PyString::new(py, s))
                .unwrap_or_else(|_| PyString::new(py, &String::from_utf8_lossy(qbytes)));
            let py_s = qstr.unbind();
            qname_cache.insert(ld.read_meta_id, py_s.clone_ref(py));
            py_s
        };

        let contig_str = &self.contigs[ld.contig_id as usize];
        let strand_obj = if (ld.flags & FLAG_IS_REV) != 0 {
            interned_minus
        } else {
            interned_plus
        };
        let src_idx = ((ld.flags & FLAG_SOURCE_MASK) >> FLAG_SOURCE_SHIFT) as usize;
        let source_obj = &interned_sources[src_idx];
        let svtype_obj = &interned_svtypes[ld.svtype as usize];

        let svlen_obj: Py<PyAny> = if ld.svlen == SVLEN_NONE {
            py.None()
        } else {
            (ld.svlen as i64).into_pyobject(py)?.into_any().unbind()
        };

        let is_bnd_sa = (ld.flags & FLAG_BND_SA_META) != 0;
        let (nm_obj, seq_obj, bnd_info_obj, hap_obj, ps_obj, is_sa_val, read_len_val): (
            Py<PyAny>,
            Py<PyAny>,
            Py<PyAny>,
            Py<PyAny>,
            Py<PyAny>,
            bool,
            i64,
        ) = if is_bnd_sa {
            let bnd = &self.bnd_entries[ld.payload_id as usize];
            let nm_o = if (bnd.flags & BND_FLAG_HAS_SA_NM) != 0 {
                bnd.sa_nm.into_pyobject(py)?.into_any().unbind()
            } else {
                py.None()
            };
            let mate_ctg = &self.contigs[bnd.mate_contig_id as usize];
            let bi = bnd_info_cls
                .call1((
                    mate_ctg.as_str(),
                    bnd.mate_ref_start as i64,
                    (bnd.flags & BND_FLAG_IS_FIRST) != 0,
                    (bnd.flags & BND_FLAG_IS_REVERSE) != 0,
                ))?
                .unbind();
            (
                nm_o,
                py.None(),
                bi,
                interned_haps[0].clone().into_any().unbind(),
                py.None(),
                false,
                0,
            )
        } else {
            let nm_o = if (meta.flags & RM_FLAG_HAS_NM) != 0 {
                meta.nm.into_pyobject(py)?.into_any().unbind()
            } else {
                (-1i64).into_pyobject(py)?.into_any().unbind()
            };
            let seq_o = if ld.svtype == SV_INS && ld.payload_id != PAYLOAD_NONE {
                let mut seq_buf = Vec::new();
                self.seq_slab.decode_into(ld.payload_id, &mut seq_buf);
                // SAFETY: decoded BAM bases are pure ASCII
                let s_str = unsafe { std::str::from_utf8_unchecked(&seq_buf) };
                PyString::new(py, s_str).into_any().unbind()
            } else {
                py.None()
            };
            let bi = if ld.svtype == SV_BND && ld.payload_id != PAYLOAD_NONE {
                let bnd = &self.bnd_entries[ld.payload_id as usize];
                let mate_ctg = &self.contigs[bnd.mate_contig_id as usize];
                bnd_info_cls
                    .call1((
                        mate_ctg.as_str(),
                        bnd.mate_ref_start as i64,
                        (bnd.flags & BND_FLAG_IS_FIRST) != 0,
                        (bnd.flags & BND_FLAG_IS_REVERSE) != 0,
                    ))?
                    .unbind()
            } else {
                py.None()
            };
            let hap_o = if meta.hap <= 2 {
                interned_haps[meta.hap as usize].clone().into_any().unbind()
            } else {
                let v = self.rare_hp_map.get(&ld.read_meta_id).copied().unwrap_or(0);
                PyString::new(py, &v.to_string()).into_any().unbind()
            };
            let ps_o = if meta.phase_set_id == 0 {
                interned_null.clone().into_any().unbind()
            } else {
                PyString::new(py, &self.phase_sets[meta.phase_set_id as usize])
                    .into_any()
                    .unbind()
            };
            let rlen = if (ld.flags & FLAG_READ_LEN_ZERO) != 0 {
                0i64
            } else {
                meta.read_len as i64
            };
            (
                nm_o,
                seq_o,
                bi,
                hap_o,
                ps_o,
                (ld.flags & FLAG_IS_SA) != 0,
                rlen,
            )
        };

        let args = PyTuple::new(
            py,
            [
                ld.read_id.into_pyobject(py)?.into_any().unbind(),
                qname_obj.into_any(),
                PyString::new(py, contig_str.as_str()).into_any().unbind(),
                (ld.ref_start as i64).into_pyobject(py)?.into_any().unbind(),
                (ld.ref_end as i64).into_pyobject(py)?.into_any().unbind(),
                (ld.qry_start as i64).into_pyobject(py)?.into_any().unbind(),
                (ld.qry_end as i64).into_pyobject(py)?.into_any().unbind(),
                strand_obj.clone().into_any().unbind(),
                (ld.mapq as i64).into_pyobject(py)?.into_any().unbind(),
                nm_obj,
                source_obj.clone().into_any().unbind(),
                svtype_obj.clone().into_any().unbind(),
                svlen_obj,
                seq_obj,
                py.None(), // svtypes_starts_lens
                bnd_info_obj,
                hap_obj,
                ps_obj,
                is_sa_val.into_pyobject(py)?.to_owned().into_any().unbind(),
                read_len_val.into_pyobject(py)?.into_any().unbind(),
            ],
        )?;
        let obj = lead_cls.call1(args)?;
        Ok(obj.unbind())
    }
}

#[pyclass(name = "RustLeadStore")]
pub struct PyRustLeadStore {
    pub inner: Option<LeadStoreInner>,
}

impl PyRustLeadStore {
    fn inner_ref(&self) -> PyResult<&LeadStoreInner> {
        self.inner
            .as_ref()
            .ok_or_else(|| PyValueError::new_err("RustLeadStore has been released"))
    }

    fn inner_mut(&mut self) -> PyResult<&mut LeadStoreInner> {
        self.inner
            .as_mut()
            .ok_or_else(|| PyValueError::new_err("RustLeadStore has been released"))
    }
}

#[pymethods]
impl PyRustLeadStore {
    #[new]
    fn new(contig: &str, contig_length: i64, read_id_offset: i64) -> PyResult<Self> {
        Ok(Self {
            inner: Some(LeadStoreInner::new(contig, contig_length, read_id_offset)),
        })
    }

    #[getter]
    fn read_id(&self) -> PyResult<i64> {
        Ok(self.inner_ref()?.read_id)
    }

    #[getter]
    fn read_count(&self) -> PyResult<i64> {
        Ok(self.inner_ref()?.read_count)
    }

    #[getter]
    fn average_regional_nm(&self) -> PyResult<f64> {
        Ok(self.inner_ref()?.average_regional_nm)
    }

    #[getter]
    fn overflow(&self) -> PyResult<u64> {
        Ok(self.inner_ref()?.overflow)
    }

    fn leadcounts<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let inner = self.inner_ref()?;
        let d = PyDict::new(py);
        for (i, &name) in SVTYPE_NAMES.iter().enumerate() {
            d.set_item(name, inner.leadcounts[i])?;
        }
        Ok(d)
    }

    fn has_leads(&self, svtype: &str) -> PyResult<bool> {
        let inner = self.inner_ref()?;
        let Some(idx) = svtype_str_to_idx(svtype) else {
            return Ok(false);
        };
        Ok(!inner.raw_leads[idx as usize].is_empty())
    }

    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (
        bam_path,
        contig,
        reg_start,
        reg_end,
        coverage,
        qc_nm,
        phase,
        mapq_min,
        alen_min,
        exclude_flags,
        ld_binsize,
        minsvlen_screen,
        long_ins_length,
        seq_cache_maxlen,
        detect_large_ins,
        max_splits_base,
        max_splits_kb,
        bridge_decoy_splits,
        keep_lowqual_splits,
        consensus_max_reads_bin,
        skip_single_breaks,
        bgzf_threads=1
    ))]
    fn scan_region(
        &mut self,
        py: Python<'_>,
        bam_path: &str,
        contig: &str,
        reg_start: i64,
        reg_end: i64,
        mut coverage: PyRefMut<'_, PyRustCoverage>,
        qc_nm: bool,
        phase: bool,
        mapq_min: i32,
        alen_min: i64,
        exclude_flags: Option<u32>,
        ld_binsize: i64,
        minsvlen_screen: i64,
        long_ins_length: f64,
        seq_cache_maxlen: i64,
        detect_large_ins: bool,
        max_splits_base: f64,
        max_splits_kb: f64,
        bridge_decoy_splits: bool,
        keep_lowqual_splits: bool,
        consensus_max_reads_bin: u32,
        skip_single_breaks: bool,
        bgzf_threads: usize,
    ) -> PyResult<Vec<String>> {
        let params = crate::bam_reader::ScanParams {
            bam_path: bam_path.to_string(),
            contig: contig.to_string(),
            reg_start,
            reg_end,
            qc_nm,
            phase,
            mapq_min,
            alen_min,
            exclude_flags,
            ld_binsize,
            minsvlen_screen,
            long_ins_length,
            seq_cache_maxlen,
            detect_large_ins,
            max_splits_base,
            max_splits_kb,
            bridge_decoy_splits,
            keep_lowqual_splits,
            consensus_max_reads_bin,
            skip_single_breaks,
            bgzf_threads: bgzf_threads.max(1),
        };

        // Move inner and coverage out cleanly for GIL-free scanning, always restoring on return.
        let mut inner = self
            .inner
            .take()
            .ok_or_else(|| PyValueError::new_err("RustLeadStore is empty or busy"))?;
        let mut cov_data = std::mem::replace(
            &mut coverage.inner,
            CoverageData::new(0).expect("zero-length coverage"),
        );

        let res = py.detach(|| crate::bam_reader::scan_bam_region(&mut inner, &mut cov_data, &params));

        coverage.inner = cov_data;
        self.inner = Some(inner);

        match res {
            Ok(warnings) => Ok(warnings),
            Err(crate::bam_reader::ScanError::Overflow(msg)) => {
                Err(pyo3::exceptions::PyOverflowError::new_err(msg))
            }
            Err(crate::bam_reader::ScanError::Memory(msg)) => Err(PyMemoryError::new_err(msg)),
            Err(crate::bam_reader::ScanError::Io(msg)) => {
                Err(pyo3::exceptions::PyOSError::new_err(msg))
            }
            Err(crate::bam_reader::ScanError::Value(msg)) => Err(PyValueError::new_err(msg)),
        }
    }

    fn materialize_externals<'py>(
        &self,
        py: Python<'py>,
        lead_cls: &Bound<'py, PyAny>,
        bnd_info_cls: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyList>> {
        let inner = self.inner_ref()?;
        let out = PyList::empty(py);
        if inner.externals.is_empty() {
            return Ok(out);
        }
        let interned_svtypes = SVTYPE_NAMES.map(|s| PyString::new(py, s));
        let interned_sources = SOURCE_NAMES.map(|s| PyString::new(py, s));
        let interned_plus = PyString::new(py, "+");
        let interned_minus = PyString::new(py, "-");
        let interned_haps = [
            PyString::new(py, "0"),
            PyString::new(py, "1"),
            PyString::new(py, "2"),
        ];
        let interned_null = PyString::new(py, "NULL");
        let mut qname_cache: HashMap<u32, Py<PyString>> = HashMap::new();

        for ld in &inner.externals {
            let obj = inner.materialize_one_lead(
                py,
                ld,
                lead_cls,
                bnd_info_cls,
                &interned_svtypes,
                &interned_sources,
                &interned_plus,
                &interned_minus,
                &interned_haps,
                &interned_null,
                &mut qname_cache,
            )?;
            out.append(obj)?;
        }
        Ok(out)
    }

    fn materialize_leadtab<'py>(
        &self,
        py: Python<'py>,
        lead_cls: &Bound<'py, PyAny>,
        bnd_info_cls: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let inner = self.inner_ref()?;
        let out = PyDict::new(py);
        let interned_svtypes = SVTYPE_NAMES.map(|s| PyString::new(py, s));
        let interned_sources = SOURCE_NAMES.map(|s| PyString::new(py, s));
        let interned_plus = PyString::new(py, "+");
        let interned_minus = PyString::new(py, "-");
        let interned_haps = [
            PyString::new(py, "0"),
            PyString::new(py, "1"),
            PyString::new(py, "2"),
        ];
        let interned_null = PyString::new(py, "NULL");
        let mut qname_cache: HashMap<u32, Py<PyString>> = HashMap::new();

        for (sv_idx, &sv_name) in SVTYPE_NAMES.iter().enumerate() {
            let sv_dict = PyDict::new(py);
            let mut bin_lists: HashMap<i32, Bound<'py, PyList>> = HashMap::new();
            for ld in &inner.raw_leads[sv_idx] {
                let obj = inner.materialize_one_lead(
                    py,
                    ld,
                    lead_cls,
                    bnd_info_cls,
                    &interned_svtypes,
                    &interned_sources,
                    &interned_plus,
                    &interned_minus,
                    &interned_haps,
                    &interned_null,
                    &mut qname_cache,
                )?;
                if let Some(lst) = bin_lists.get(&ld.bin_pos) {
                    lst.append(obj)?;
                } else {
                    let lst = PyList::empty(py);
                    lst.append(obj)?;
                    sv_dict.set_item(ld.bin_pos as i64, &lst)?;
                    bin_lists.insert(ld.bin_pos, lst);
                }
            }
            out.set_item(sv_name, sv_dict)?;
        }
        Ok(out)
    }

    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (
        svtype,
        tr_intervals,
        dev_min_leads_cluster,
        cluster_binsize,
        cfg_repeat,
        cluster_r,
        cluster_repeat_h,
        cluster_repeat_h_max,
        cluster_merge_bnd
    ))]
    fn resolve_clusters(
        &mut self,
        py: Python<'_>,
        svtype: &str,
        tr_intervals: Option<Vec<(i64, i64)>>,
        dev_min_leads_cluster: usize,
        cluster_binsize: i64,
        cfg_repeat: bool,
        cluster_r: f64,
        cluster_repeat_h: f64,
        cluster_repeat_h_max: f64,
        cluster_merge_bnd: i64,
    ) -> PyResult<usize> {
        let Some(sv_idx) = svtype_str_to_idx(svtype) else {
            return Err(PyValueError::new_err(format!("Unknown svtype: {svtype}")));
        };
        let mut inner = self
            .inner
            .take()
            .ok_or_else(|| PyValueError::new_err("RustLeadStore is empty"))?;

        let count = py.detach(|| {
            crate::cluster_merge::resolve_svtype_clusters(
                &mut inner,
                sv_idx as usize,
                tr_intervals.as_deref(),
                dev_min_leads_cluster,
                cluster_binsize,
                cfg_repeat,
                cluster_r,
                cluster_repeat_h,
                cluster_repeat_h_max,
                cluster_merge_bnd,
            )
        });

        self.inner = Some(inner);
        Ok(count)
    }

    fn materialize_cluster<'py>(
        &self,
        py: Python<'py>,
        svtype: &str,
        cluster_idx: usize,
        task_start: i64,
        lead_cls: &Bound<'py, PyAny>,
        bnd_info_cls: &Bound<'py, PyAny>,
        cluster_cls: &Bound<'py, PyAny>,
    ) -> PyResult<Py<PyAny>> {
        let inner = self.inner_ref()?;
        let Some(sv_u8) = svtype_str_to_idx(svtype) else {
            return Err(PyValueError::new_err(format!("Unknown svtype: {svtype}")));
        };
        let sv_idx = sv_u8 as usize;
        let clusters = &inner.resolved_clusters[sv_idx];
        if cluster_idx >= clusters.len() {
            return Err(PyIndexError::new_err("cluster_idx out of range"));
        }
        let desc = clusters[cluster_idx];
        let raw_leads = &inner.raw_leads[sv_idx];
        let active_n = &inner.active_normal[sv_idx];
        let active_l = &inner.active_long[sv_idx];

        let interned_svtypes = SVTYPE_NAMES.map(|s| PyString::new(py, s));
        let interned_sources = SOURCE_NAMES.map(|s| PyString::new(py, s));
        let interned_plus = PyString::new(py, "+");
        let interned_minus = PyString::new(py, "-");
        let interned_haps = [
            PyString::new(py, "0"),
            PyString::new(py, "1"),
            PyString::new(py, "2"),
        ];
        let interned_null = PyString::new(py, "NULL");
        let mut qname_cache: HashMap<u32, Py<PyString>> = HashMap::new();

        let py_leads = PyList::empty(py);
        for &li in &active_n[desc.normal_start as usize..desc.normal_end as usize] {
            let obj = inner.materialize_one_lead(
                py,
                &raw_leads[li as usize],
                lead_cls,
                bnd_info_cls,
                &interned_svtypes,
                &interned_sources,
                &interned_plus,
                &interned_minus,
                &interned_haps,
                &interned_null,
                &mut qname_cache,
            )?;
            py_leads.append(obj)?;
        }

        let py_leads_long: Py<PyAny> = if sv_u8 == SV_INS {
            let ll = PyList::empty(py);
            for &li in &active_l[desc.long_start as usize..desc.long_end as usize] {
                let obj = inner.materialize_one_lead(
                    py,
                    &raw_leads[li as usize],
                    lead_cls,
                    bnd_info_cls,
                    &interned_svtypes,
                    &interned_sources,
                    &interned_plus,
                    &interned_minus,
                    &interned_haps,
                    &interned_null,
                    &mut qname_cache,
                )?;
                ll.append(obj)?;
            }
            ll.into_any().unbind()
        } else {
            py.None()
        };

        let cl_id = format!(
            "CL.{}.{}.{}.{}",
            svtype, inner.main_contig, task_start, desc.seed_index
        );
        let hap_tuple = (
            desc.hap_counts[0],
            desc.hap_counts[1],
            desc.hap_counts[2],
            desc.hap_counts[3],
            desc.hap_counts[4],
            desc.hap_counts[5],
        );

        let cl_obj = cluster_cls.call1((
            cl_id,
            &interned_svtypes[sv_idx],
            inner.main_contig.as_str(),
            desc.start,
            desc.end,
            desc.seed,
            py_leads,
            desc.repeat,
            py_leads_long,
            hap_tuple,
        ))?;
        cl_obj.setattr("mean_svlen", desc.mean_svlen)?;
        cl_obj.setattr("stdev_start", desc.stdev_start)?;
        Ok(cl_obj.unbind())
    }

    fn count_ins_support_in_range(
        &mut self,
        lo: i64,
        hi: i64,
        lower_size: f64,
        upper_size: f64,
    ) -> PyResult<usize> {
        Ok(self
            .inner_mut()?
            .count_ins_support_in_range(lo, hi, lower_size, upper_size))
    }

    fn query_hap_ref_bins(&mut self, seeds: Vec<i32>) -> PyResult<(Vec<i64>, Vec<i64>, Vec<i64>)> {
        Ok(self.inner_mut()?.hap_ref.query_bins(&seeds))
    }

    fn update_ins_cluster_svlens(
        &mut self,
        cluster_idx: usize,
        updates: Vec<(usize, i32)>,
    ) -> PyResult<()> {
        if let Some(inner) = self.inner.as_mut() {
            inner.update_ins_cluster_svlens(cluster_idx, &updates);
        }
        Ok(())
    }

    fn drop_ins_sequences(&mut self) -> PyResult<()> {
        if let Some(inner) = self.inner.as_mut() {
            inner.drop_ins_sequences();
        }
        Ok(())
    }

    fn drop_svtype(&mut self, svtype: &str) -> PyResult<()> {
        if let Some(idx) = svtype_str_to_idx(svtype) {
            if let Some(inner) = self.inner.as_mut() {
                inner.drop_svtype(idx as usize);
            }
        }
        Ok(())
    }

    fn drop_all_leads(&mut self) -> PyResult<()> {
        if let Some(inner) = self.inner.as_mut() {
            inner.drop_all_leads();
        }
        Ok(())
    }

    fn memory_stats<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let inner = self.inner_ref()?;
        let d = PyDict::new(py);
        let leads_bytes: usize = inner
            .raw_leads
            .iter()
            .map(|v| v.capacity() * size_of::<CompactLead>())
            .sum();
        let meta_bytes = inner.read_metas.capacity() * size_of::<ReadMeta>();
        let qname_bytes = inner.qname_arena.capacity();
        let seq_bytes = inner.seq_slab.nbytes();
        let bnd_bytes = inner.bnd_entries.capacity() * size_of::<BndEntry>();
        d.set_item("leads_bytes", leads_bytes)?;
        d.set_item("meta_bytes", meta_bytes)?;
        d.set_item("qname_bytes", qname_bytes)?;
        d.set_item("seq_bytes", seq_bytes)?;
        d.set_item("bnd_bytes", bnd_bytes)?;
        d.set_item(
            "total_bytes",
            leads_bytes + meta_bytes + qname_bytes + seq_bytes + bnd_bytes,
        )?;
        Ok(d)
    }
}
