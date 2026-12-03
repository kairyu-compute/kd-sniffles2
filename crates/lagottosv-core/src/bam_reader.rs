//! Zero-copy BGZF + BAI/CSI indexed BAM reader with bounded parallel `libdeflate` inflate,
//! exact `CG:B,I` long-CIGAR support, ARM64 NEON CIGAR/SEQ kernels, and bit-exact Sniffles2 v2.8.1
//! prefiltering and lead extraction.

use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use libdeflater::Decompressor;
use noodles_bam::bai;
use noodles_core::{region::Interval, Position};
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles_csi::BinningIndex;
use pyo3::exceptions::{PyOSError, PyValueError};
use pyo3::prelude::*;
use rayon::prelude::*;

use crate::cigar_sa::{
    parse_and_classify_splits, parse_bnd_sa, BndParseResult, SplitEvent, SplitSeg, SP_DEL, SP_DUP,
    SP_INS, SP_INS_LONG,
};
use crate::coverage::{CoverageData, INT32_MAX_I64};
use crate::neon::{
    cigar_scan_fast, InlineEvent, EV_DEL, EV_INS, EV_LONG_INS_CLIP, EV_SINGLE_LEFT,
    EV_SINGLE_RIGHT,
};
use crate::store::{
    BndEntry, CompactLead, LeadStoreInner, BND_FLAG_HAS_SA_NM, BND_FLAG_IS_FIRST,
    BND_FLAG_IS_REVERSE, FLAG_BND_SA_META, FLAG_IS_REV, FLAG_IS_SA, FLAG_READ_LEN_ZERO,
    FLAG_SOURCE_SHIFT, PAYLOAD_NONE, SOURCE_BND_SA, SOURCE_INLINE, SOURCE_SPLIT_PRIM,
    SOURCE_SPLIT_SUP, SVLEN_NONE, SV_BND, SV_DEL, SV_DUP, SV_INS, SV_INV, SV_SINGLE_LEFT,
    SV_SINGLE_RIGHT,
};

const BAM_FUNMAP: u16 = 0x0004;
const BAM_FREVERSE: u16 = 0x0010;
const BAM_FSECONDARY: u16 = 0x0100;
const BAM_FSUPPLEMENTARY: u16 = 0x0800;

const MAX_BGZF_UNCOMPRESSED: usize = 65_536;
const CHUNK_COALESCE_GAP_BYTES: u64 = 262_144;
const BAM_READER_BUF_BYTES: usize = 4 * 1024 * 1024;

#[derive(Debug)]
pub enum ScanError {
    Overflow(String),
    Memory(String),
    Io(String),
    Value(String),
}

pub struct ScanParams {
    pub bam_path: String,
    pub contig: String,
    pub reg_start: i64,
    pub reg_end: i64,
    pub qc_nm: bool,
    pub phase: bool,
    pub mapq_min: i32,
    pub alen_min: i64,
    pub exclude_flags: Option<u32>,
    pub ld_binsize: i64,
    pub minsvlen_screen: i64,
    pub long_ins_length: f64,
    pub seq_cache_maxlen: i64,
    pub detect_large_ins: bool,
    pub max_splits_base: f64,
    pub max_splits_kb: f64,
    pub bridge_decoy_splits: bool,
    pub keep_lowqual_splits: bool,
    pub consensus_max_reads_bin: u32,
    pub skip_single_breaks: bool,
    pub bgzf_threads: usize,
}

fn load_index(bam_path: &str) -> Result<Box<dyn BinningIndex>, ScanError> {
    let mut candidates: Vec<(PathBuf, bool)> = Vec::with_capacity(4);
    candidates.push((PathBuf::from(format!("{bam_path}.bai")), true));
    if let Some(stem) = bam_path.strip_suffix(".bam") {
        candidates.push((PathBuf::from(format!("{stem}.bai")), true));
    }
    candidates.push((PathBuf::from(format!("{bam_path}.csi")), false));
    if let Some(stem) = bam_path.strip_suffix(".bam") {
        candidates.push((PathBuf::from(format!("{stem}.csi")), false));
    }

    for (path, is_bai) in candidates {
        if path.exists() {
            if is_bai {
                let idx = bai::fs::read(&path)
                    .map_err(|e| ScanError::Io(format!("Failed to read BAI {:?}: {e}", path)))?;
                return Ok(Box::new(idx));
            } else {
                let idx = noodles_csi::fs::read(&path)
                    .map_err(|e| ScanError::Io(format!("Failed to read CSI {:?}: {e}", path)))?;
                return Ok(Box::new(idx));
            }
        }
    }

    Err(ScanError::Value(format!(
        "No .bai or .csi index found for BAM '{bam_path}'"
    )))
}

struct RawBgzfBlock {
    coff: u64,
    comp_start: usize,
    comp_end: usize,
    isize_hint: usize,
}

/// Read one raw BGZF block at the current file position into `comp_buf`, returning metadata.
/// Returns `Ok(None)` at clean EOF.
fn read_raw_bgzf_block<R: Read>(
    file: &mut R,
    file_pos: &mut u64,
    comp_buf: &mut Vec<u8>,
) -> Result<Option<RawBgzfBlock>, ScanError> {
    let coff = *file_pos;
    let mut hdr = [0u8; 18];
    let n = read_exact_or_eof(file, &mut hdr)?;
    if n == 0 {
        return Ok(None);
    }
    if n < 18 {
        return Err(ScanError::Io("Truncated BGZF block header".to_string()));
    }
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 0x08 || (hdr[3] & 0x04) == 0 {
        return Err(ScanError::Io(format!(
            "Invalid BGZF magic at offset {coff}: {:02x} {:02x} {:02x} {:02x}",
            hdr[0], hdr[1], hdr[2], hdr[3]
        )));
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    let comp_start = comp_buf.len();
    comp_buf.extend_from_slice(&hdr);

    let bsize: usize;
    let already_read: usize;
    if xlen == 6 && hdr[12] == b'B' && hdr[13] == b'C' && hdr[14] == 2 && hdr[15] == 0 {
        bsize = (u16::from_le_bytes([hdr[16], hdr[17]]) as usize) + 1;
        already_read = 18;
    } else {
        let extra_end = 12 + xlen;
        if extra_end > 18 {
            let need = extra_end - 18;
            let cur = comp_buf.len();
            comp_buf.resize(cur + need, 0);
            file.read_exact(&mut comp_buf[cur..cur + need])
                .map_err(|e| ScanError::Io(format!("Failed to read BGZF extra header: {e}")))?;
            already_read = extra_end;
        } else {
            already_read = 18;
        }
        let mut found_bsize = None;
        let mut p = 12usize;
        let extra_slice = &comp_buf[comp_start..comp_start + extra_end];
        while p + 4 <= extra_end {
            let si1 = extra_slice[p];
            let si2 = extra_slice[p + 1];
            let slen = u16::from_le_bytes([extra_slice[p + 2], extra_slice[p + 3]]) as usize;
            if si1 == b'B' && si2 == b'C' && slen == 2 && p + 6 <= extra_end {
                found_bsize =
                    Some((u16::from_le_bytes([extra_slice[p + 4], extra_slice[p + 5]]) as usize) + 1);
                break;
            }
            p += 4 + slen;
        }
        bsize = found_bsize
            .ok_or_else(|| ScanError::Io(format!("Missing BGZF BC subfield at offset {coff}")))?;
    }

    if bsize < already_read || bsize < 26 {
        return Err(ScanError::Io(format!(
            "Invalid BGZF BSIZE {bsize} at offset {coff}"
        )));
    }
    let rem = bsize - already_read;
    let cur = comp_buf.len();
    comp_buf.resize(cur + rem, 0);
    file.read_exact(&mut comp_buf[cur..cur + rem])
        .map_err(|e| ScanError::Io(format!("Failed to read BGZF block payload at {coff}: {e}")))?;

    let comp_end = comp_start + bsize;
    let isize_hint = u32::from_le_bytes([
        comp_buf[comp_end - 4],
        comp_buf[comp_end - 3],
        comp_buf[comp_end - 2],
        comp_buf[comp_end - 1],
    ]) as usize;

    *file_pos += bsize as u64;
    Ok(Some(RawBgzfBlock {
        coff,
        comp_start,
        comp_end,
        isize_hint,
    }))
}

fn read_exact_or_eof<R: Read>(file: &mut R, buf: &mut [u8]) -> Result<usize, ScanError> {
    let mut total = 0usize;
    while total < buf.len() {
        match file.read(&mut buf[total..]) {
            Ok(0) => return Ok(total),
            Ok(k) => total += k,
            Err(ref e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(ScanError::Io(format!("I/O read error: {e}"))),
        }
    }
    Ok(total)
}

fn decompress_one_block(
    decomp: &mut Decompressor,
    comp: &[u8],
    isize_hint: usize,
    out: &mut Vec<u8>,
) -> Result<(), ScanError> {
    if isize_hint == 0 {
        // Validate empty BGZF block (including 28-byte EOF marker)
        let mut dummy = [0u8; 8];
        let actual = decomp
            .gzip_decompress(comp, &mut dummy)
            .map_err(|e| ScanError::Io(format!("BGZF inflate error: {e:?}")))?;
        out.clear();
        if actual > 0 {
            out.extend_from_slice(&dummy[..actual]);
        }
        return Ok(());
    }
    let cap = isize_hint.max(MAX_BGZF_UNCOMPRESSED);
    out.resize(cap, 0);
    let actual = decomp
        .gzip_decompress(comp, out.as_mut_slice())
        .map_err(|e| ScanError::Io(format!("BGZF inflate error: {e:?}")))?;
    out.truncate(actual);
    Ok(())
}

struct DecompBlock {
    coff: u64,
    data: Vec<u8>,
}

struct BgzfStream<'a, R: Read + Seek> {
    file: &'a mut R,
    file_pos: u64,
    end_coff: u64,
    end_uoff: u16,
    bounded: bool,
    batch_size: usize,
    pool: Option<&'a rayon::ThreadPool>,
    single_decomp: Decompressor,
    comp_buf: Vec<u8>,
    raw_meta: Vec<RawBgzfBlock>,
    blocks: Vec<DecompBlock>,
    blk_idx: usize,
    uoff: usize,
    eof: bool,
}

impl<'a, R: Read + Seek> BgzfStream<'a, R> {
    fn new(
        file: &'a mut R,
        start_coff: u64,
        start_uoff: u16,
        end_vpos: Option<u64>,
        bgzf_threads: usize,
        pool: Option<&'a rayon::ThreadPool>,
    ) -> Result<Self, ScanError> {
        file.seek(SeekFrom::Start(start_coff))
            .map_err(|e| ScanError::Io(format!("BAM seek to {start_coff} failed: {e}")))?;
        let (bounded, end_coff, end_uoff) = match end_vpos {
            Some(ev) => (true, ev >> 16, (ev & 0xFFFF) as u16),
            None => (false, u64::MAX, 0),
        };
        let batch_size = if bgzf_threads > 1 && pool.is_some() {
            (bgzf_threads * 16).clamp(16, 128)
        } else {
            1
        };
        let mut s = Self {
            file,
            file_pos: start_coff,
            end_coff,
            end_uoff,
            bounded,
            batch_size,
            pool,
            single_decomp: Decompressor::new(),
            comp_buf: Vec::with_capacity(batch_size * 32 * 1024),
            raw_meta: Vec::with_capacity(batch_size),
            blocks: Vec::with_capacity(batch_size),
            blk_idx: 0,
            uoff: 0,
            eof: false,
        };
        if start_uoff > 0 {
            s.fetch_batch(true)?;
            if s.blocks.is_empty() || (start_uoff as usize) > s.blocks[0].data.len() {
                return Err(ScanError::Io(format!(
                    "Invalid BAM virtual offset ({start_coff}, {start_uoff})"
                )));
            }
            s.uoff = start_uoff as usize;
        }
        Ok(s)
    }

    fn fetch_batch(&mut self, allow_past_end: bool) -> Result<(), ScanError> {
        self.comp_buf.clear();
        self.raw_meta.clear();
        self.blk_idx = 0;
        self.uoff = 0;

        let target_n = if allow_past_end && self.bounded && self.file_pos > self.end_coff {
            1usize
        } else {
            self.batch_size
        };

        while self.raw_meta.len() < target_n {
            if !allow_past_end && self.bounded {
                if self.file_pos > self.end_coff
                    || (self.file_pos == self.end_coff && self.end_uoff == 0)
                {
                    break;
                }
            }
            match read_raw_bgzf_block(self.file, &mut self.file_pos, &mut self.comp_buf)? {
                Some(meta) => {
                    let is_empty_eof = meta.isize_hint == 0;
                    self.raw_meta.push(meta);
                    if is_empty_eof {
                        // Do not blindly stop at empty block (BGZF allows empty intermediate blocks),
                        // just finish the current batch cleanly.
                        if self.raw_meta.len() == 1 {
                            continue;
                        }
                        break;
                    }
                }
                None => {
                    self.eof = true;
                    break;
                }
            }
        }

        let n_blocks = self.raw_meta.len();
        if n_blocks == 0 {
            self.blocks.clear();
            return Ok(());
        }

        // Reuse Vec<u8> buffers across batches to keep allocator traffic near zero
        while self.blocks.len() < n_blocks {
            self.blocks.push(DecompBlock {
                coff: 0,
                data: Vec::with_capacity(MAX_BGZF_UNCOMPRESSED),
            });
        }
        self.blocks.truncate(n_blocks);

        if n_blocks == 1 || self.pool.is_none() {
            for (i, meta) in self.raw_meta.iter().enumerate() {
                let comp = &self.comp_buf[meta.comp_start..meta.comp_end];
                self.blocks[i].coff = meta.coff;
                decompress_one_block(
                    &mut self.single_decomp,
                    comp,
                    meta.isize_hint,
                    &mut self.blocks[i].data,
                )?;
            }
        } else {
            let pool = self.pool.unwrap();
            let comp_buf = &self.comp_buf;
            let raw_meta = &self.raw_meta;
            let blocks = &mut self.blocks;
            let res: Result<(), ScanError> = pool.install(|| {
                blocks
                    .par_iter_mut()
                    .enumerate()
                    .try_for_each_init(Decompressor::new, |decomp, (i, blk)| {
                        let meta = &raw_meta[i];
                        blk.coff = meta.coff;
                        decompress_one_block(
                            decomp,
                            &comp_buf[meta.comp_start..meta.comp_end],
                            meta.isize_hint,
                            &mut blk.data,
                        )
                    })
            });
            res?;
        }
        Ok(())
    }

    #[inline]
    fn advance_to_data(&mut self, allow_past_end: bool) -> Result<bool, ScanError> {
        loop {
            while self.blk_idx < self.blocks.len()
                && self.uoff >= self.blocks[self.blk_idx].data.len()
            {
                self.blk_idx += 1;
                self.uoff = 0;
            }
            if self.blk_idx < self.blocks.len() {
                return Ok(true);
            }
            if self.eof {
                return Ok(false);
            }
            self.fetch_batch(allow_past_end)?;
            if self.blocks.is_empty() {
                return Ok(false);
            }
        }
    }

    #[inline]
    fn current_vpos(&mut self) -> Result<Option<u64>, ScanError> {
        if !self.advance_to_data(false)? {
            return Ok(None);
        }
        let blk = &self.blocks[self.blk_idx];
        Ok(Some((blk.coff << 16) | (self.uoff as u64)))
    }

    #[inline]
    fn read_exact_bytes(&mut self, dst: &mut [u8], allow_past_end: bool) -> Result<bool, ScanError> {
        let mut filled = 0usize;
        while filled < dst.len() {
            if !self.advance_to_data(allow_past_end)? {
                if filled == 0 {
                    return Ok(false);
                }
                return Err(ScanError::Io("Unexpected EOF inside BAM record".to_string()));
            }
            let src = &self.blocks[self.blk_idx].data[self.uoff..];
            let take = src.len().min(dst.len() - filled);
            dst[filled..filled + take].copy_from_slice(&src[..take]);
            self.uoff += take;
            filled += take;
        }
        Ok(true)
    }

    /// Read next BAM record into `rec_buf`, returning `Ok(true)` if a record was read,
    /// `Ok(false)` on end of chunk or EOF.
    #[inline]
    fn read_record_into(
        &mut self,
        end_vpos: u64,
        rec_buf: &mut Vec<u8>,
    ) -> Result<bool, ScanError> {
        let Some(vpos) = self.current_vpos()? else {
            return Ok(false);
        };
        if vpos >= end_vpos {
            return Ok(false);
        }

        // Fast path: full record sits inside current decompressed block
        let blk_data = &self.blocks[self.blk_idx].data;
        let rem = blk_data.len() - self.uoff;
        if rem >= 4 {
            let bsz = u32::from_le_bytes([
                blk_data[self.uoff],
                blk_data[self.uoff + 1],
                blk_data[self.uoff + 2],
                blk_data[self.uoff + 3],
            ]) as usize;
            if rem >= 4 + bsz {
                rec_buf.clear();
                rec_buf.extend_from_slice(&blk_data[self.uoff + 4..self.uoff + 4 + bsz]);
                self.uoff += 4 + bsz;
                return Ok(true);
            }
        }

        let mut sz_bytes = [0u8; 4];
        if !self.read_exact_bytes(&mut sz_bytes, true)? {
            return Ok(false);
        }
        let bsz = u32::from_le_bytes(sz_bytes) as usize;
        rec_buf.resize(bsz, 0);
        if !self.read_exact_bytes(rec_buf.as_mut_slice(), true)? {
            return Err(ScanError::Io("Truncated BAM record body".to_string()));
        }
        Ok(true)
    }
}

fn read_bam_header_refs<R: Read + Seek>(file: &mut R) -> Result<Vec<(String, i64)>, ScanError> {
    let mut stream = BgzfStream::new(file, 0, 0, None, 1, None)?;
    let mut magic = [0u8; 4];
    if !stream.read_exact_bytes(&mut magic, true)? || &magic != b"BAM\x01" {
        return Err(ScanError::Value(
            "Input file is not a valid BAM file (missing BAM\\x01 magic)".to_string(),
        ));
    }
    let mut u32_buf = [0u8; 4];
    if !stream.read_exact_bytes(&mut u32_buf, true)? {
        return Err(ScanError::Io("Truncated BAM header l_text".to_string()));
    }
    let l_text = u32::from_le_bytes(u32_buf) as usize;
    // Skip SAM header text in chunks
    let mut skip_buf = [0u8; 4096];
    let mut left = l_text;
    while left > 0 {
        let step = left.min(skip_buf.len());
        if !stream.read_exact_bytes(&mut skip_buf[..step], true)? {
            return Err(ScanError::Io("Truncated BAM header text".to_string()));
        }
        left -= step;
    }

    if !stream.read_exact_bytes(&mut u32_buf, true)? {
        return Err(ScanError::Io("Truncated BAM header n_ref".to_string()));
    }
    let n_ref = u32::from_le_bytes(u32_buf) as usize;
    let mut refs = Vec::with_capacity(n_ref);
    let mut name_buf = Vec::new();
    for _ in 0..n_ref {
        if !stream.read_exact_bytes(&mut u32_buf, true)? {
            return Err(ScanError::Io("Truncated BAM reference l_name".to_string()));
        }
        let l_name = u32::from_le_bytes(u32_buf) as usize;
        name_buf.resize(l_name, 0);
        if !stream.read_exact_bytes(&mut name_buf, true)? {
            return Err(ScanError::Io("Truncated BAM reference name".to_string()));
        }
        let clean = match name_buf.iter().position(|&b| b == 0) {
            Some(pos) => &name_buf[..pos],
            None => &name_buf[..],
        };
        let name = String::from_utf8_lossy(clean).into_owned();
        if !stream.read_exact_bytes(&mut u32_buf, true)? {
            return Err(ScanError::Io("Truncated BAM reference l_ref".to_string()));
        }
        let l_ref = u32::from_le_bytes(u32_buf) as i64;
        refs.push((name, l_ref));
    }
    Ok(refs)
}

#[derive(Clone, Copy, Debug)]
enum AuxNum {
    Int(i64),
    Float(f64),
}

struct ParsedAux<'a> {
    hp: Option<i64>,
    ps: Option<PsValue<'a>>,
    nm: Option<AuxNum>,
    sa: Option<&'a [u8]>,
    cg: Option<&'a [u8]>,
}

enum PsValue<'a> {
    Int(i64),
    Float(f64),
    Char(u8),
    Str(&'a [u8]),
}

#[inline]
fn parse_aux_tags<'a>(aux: &'a [u8], need_cg: bool) -> ParsedAux<'a> {
    let mut out = ParsedAux {
        hp: None,
        ps: None,
        nm: None,
        sa: None,
        cg: None,
    };
    let mut p = 0usize;
    let n = aux.len();
    while p + 3 <= n {
        let t0 = aux[p];
        let t1 = aux[p + 1];
        let vt = aux[p + 2];
        p += 3;

        let is_hp = t0 == b'H' && t1 == b'P';
        let is_ps = t0 == b'P' && t1 == b'S';
        let is_nm = t0 == b'N' && t1 == b'M';
        let is_sa = t0 == b'S' && t1 == b'A';
        let is_cg = need_cg && t0 == b'C' && t1 == b'G';

        match vt {
            b'A' => {
                if p + 1 > n {
                    break;
                }
                if is_ps {
                    out.ps = Some(PsValue::Char(aux[p]));
                }
                p += 1;
            }
            b'c' => {
                if p + 1 > n {
                    break;
                }
                let v = (aux[p] as i8) as i64;
                if is_hp {
                    out.hp = Some(v);
                } else if is_nm {
                    out.nm = Some(AuxNum::Int(v));
                } else if is_ps {
                    out.ps = Some(PsValue::Int(v));
                }
                p += 1;
            }
            b'C' => {
                if p + 1 > n {
                    break;
                }
                let v = aux[p] as i64;
                if is_hp {
                    out.hp = Some(v);
                } else if is_nm {
                    out.nm = Some(AuxNum::Int(v));
                } else if is_ps {
                    out.ps = Some(PsValue::Int(v));
                }
                p += 1;
            }
            b's' => {
                if p + 2 > n {
                    break;
                }
                let v = i16::from_le_bytes([aux[p], aux[p + 1]]) as i64;
                if is_hp {
                    out.hp = Some(v);
                } else if is_nm {
                    out.nm = Some(AuxNum::Int(v));
                } else if is_ps {
                    out.ps = Some(PsValue::Int(v));
                }
                p += 2;
            }
            b'S' => {
                if p + 2 > n {
                    break;
                }
                let v = u16::from_le_bytes([aux[p], aux[p + 1]]) as i64;
                if is_hp {
                    out.hp = Some(v);
                } else if is_nm {
                    out.nm = Some(AuxNum::Int(v));
                } else if is_ps {
                    out.ps = Some(PsValue::Int(v));
                }
                p += 2;
            }
            b'i' => {
                if p + 4 > n {
                    break;
                }
                let v = i32::from_le_bytes([aux[p], aux[p + 1], aux[p + 2], aux[p + 3]]) as i64;
                if is_hp {
                    out.hp = Some(v);
                } else if is_nm {
                    out.nm = Some(AuxNum::Int(v));
                } else if is_ps {
                    out.ps = Some(PsValue::Int(v));
                }
                p += 4;
            }
            b'I' => {
                if p + 4 > n {
                    break;
                }
                let v = u32::from_le_bytes([aux[p], aux[p + 1], aux[p + 2], aux[p + 3]]) as i64;
                if is_hp {
                    out.hp = Some(v);
                } else if is_nm {
                    out.nm = Some(AuxNum::Int(v));
                } else if is_ps {
                    out.ps = Some(PsValue::Int(v));
                }
                p += 4;
            }
            b'f' => {
                if p + 4 > n {
                    break;
                }
                let v = f32::from_le_bytes([aux[p], aux[p + 1], aux[p + 2], aux[p + 3]]) as f64;
                if is_nm {
                    out.nm = Some(AuxNum::Float(v));
                } else if is_ps {
                    out.ps = Some(PsValue::Float(v));
                }
                p += 4;
            }
            b'd' => {
                if p + 8 > n {
                    break;
                }
                let v = f64::from_le_bytes([
                    aux[p],
                    aux[p + 1],
                    aux[p + 2],
                    aux[p + 3],
                    aux[p + 4],
                    aux[p + 5],
                    aux[p + 6],
                    aux[p + 7],
                ]);
                if is_nm {
                    out.nm = Some(AuxNum::Float(v));
                } else if is_ps {
                    out.ps = Some(PsValue::Float(v));
                }
                p += 8;
            }
            b'Z' | b'H' => {
                let end = match memchr::memchr(0, &aux[p..]) {
                    Some(off) => p + off,
                    None => n,
                };
                if is_sa && vt == b'Z' {
                    out.sa = Some(&aux[p..end]);
                } else if is_ps {
                    out.ps = Some(PsValue::Str(&aux[p..end]));
                }
                p = (end + 1).min(n);
            }
            b'B' => {
                if p + 5 > n {
                    break;
                }
                let subtype = aux[p];
                let count =
                    u32::from_le_bytes([aux[p + 1], aux[p + 2], aux[p + 3], aux[p + 4]]) as usize;
                p += 5;
                let elem_sz = match subtype {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => break,
                };
                let byte_len = count.saturating_mul(elem_sz);
                if p + byte_len > n {
                    break;
                }
                if is_cg && subtype == b'I' {
                    out.cg = Some(&aux[p..p + byte_len]);
                }
                p += byte_len;
            }
            _ => break,
        }
    }
    out
}

#[inline]
fn format_ps_bytes<'a>(ps: &Option<PsValue<'a>>, scratch: &'a mut String) -> &'a [u8] {
    match ps {
        None => b"NULL",
        Some(PsValue::Str(s)) => s,
        Some(PsValue::Int(v)) => {
            scratch.clear();
            use std::fmt::Write;
            let _ = write!(scratch, "{v}");
            scratch.as_bytes()
        }
        Some(PsValue::Char(c)) => {
            scratch.clear();
            scratch.push(*c as char);
            scratch.as_bytes()
        }
        Some(PsValue::Float(v)) => {
            scratch.clear();
            use std::fmt::Write;
            let _ = write!(scratch, "{v}");
            scratch.as_bytes()
        }
    }
}

#[inline]
fn decode_cigar_u32(bytes: &[u8], out: &mut Vec<u32>) {
    out.clear();
    let n = bytes.len() / 4;
    out.reserve(n);
    for chunk in bytes.chunks_exact(4) {
        out.push(u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]));
    }
}

#[inline]
fn decode_ins_seq_to_slab(
    store: &mut LeadStoreInner,
    packed_seq: &[u8],
    qlen: i64,
    start_raw: i64,
    end_raw: i64,
) -> u32 {
    if qlen <= 0 {
        return PAYLOAD_NONE;
    }
    let mut start = start_raw;
    if start < 0 {
        start = (start + qlen).max(0);
    } else if start > qlen {
        start = qlen;
    }
    let mut end = end_raw;
    if end < 0 {
        end = (end + qlen).max(0);
    } else if end > qlen {
        end = qlen;
    }
    if end <= start {
        return store.push_bam_seq_slice(packed_seq, 0, 0);
    }
    store.push_bam_seq_slice(packed_seq, start as usize, end as usize)
}

fn coalesce_chunks(chunks: Vec<Chunk>) -> Vec<(u64, u16, u64)> {
    if chunks.is_empty() {
        return Vec::new();
    }
    let mut out: Vec<(u64, u16, u64)> = Vec::with_capacity(chunks.len());
    for c in chunks {
        let s_vpos: u64 = c.start().into();
        let e_vpos: u64 = c.end().into();
        if e_vpos <= s_vpos {
            continue;
        }
        let s_coff = s_vpos >> 16;
        let s_uoff = (s_vpos & 0xFFFF) as u16;
        if let Some(last) = out.last_mut() {
            let last_end_coff = last.2 >> 16;
            if s_vpos <= last.2 || s_coff <= last_end_coff.saturating_add(CHUNK_COALESCE_GAP_BYTES)
            {
                if e_vpos > last.2 {
                    last.2 = e_vpos;
                }
                continue;
            }
        }
        out.push((s_coff, s_uoff, e_vpos));
    }
    out
}

pub fn scan_bam_region(
    store: &mut LeadStoreInner,
    cov: &mut CoverageData,
    params: &ScanParams,
) -> Result<Vec<String>, ScanError> {
    if params.reg_start < 0 || params.reg_end < params.reg_start {
        return Err(ScanError::Value(format!(
            "Invalid region bounds: start={}, end={}",
            params.reg_start, params.reg_end
        )));
    }
    if params.reg_end > INT32_MAX_I64 || cov.length > INT32_MAX_I64 {
        return Err(ScanError::Value(
            "Contig length exceeds INT32_MAX (2,147,483,647); using pure-Python path".to_string(),
        ));
    }
    if store.read_id < 0 || store.read_id >= i64::MAX {
        return Err(ScanError::Overflow(format!(
            "lead_provider.read_id={} is outside signed int64 headroom [0, {})",
            store.read_id,
            i64::MAX
        )));
    }
    if store.read_count < 0 || store.read_count >= i64::MAX {
        return Err(ScanError::Overflow(format!(
            "lead_provider.read_count={} is outside signed int64 headroom [0, {})",
            store.read_count,
            i64::MAX
        )));
    }

    if !Path::new(&params.bam_path).exists() {
        return Err(ScanError::Io(format!(
            "BAM file does not exist: '{}'",
            params.bam_path
        )));
    }

    let raw_file = File::open(&params.bam_path)
        .map_err(|e| ScanError::Io(format!("Failed to open BAM '{}': {e}", params.bam_path)))?;
    let mut file = BufReader::with_capacity(BAM_READER_BUF_BYTES, raw_file);
    let refs = read_bam_header_refs(&mut file)?;
    let target_tid = refs
        .iter()
        .position(|(name, _)| name == &params.contig)
        .ok_or_else(|| {
            ScanError::Value(format!(
                "Contig not found in BAM header: '{}'",
                params.contig
            ))
        })? as i32;

    let index = load_index(&params.bam_path)?;

    let mut warnings: Vec<String> = Vec::new();
    let mut nm_sum = 0.0f64;
    let mut nm_count = 0i64;

    if params.reg_end == params.reg_start {
        store.average_regional_nm = 0.0;
        return Ok(warnings);
    }

    let p_start = Position::try_from((params.reg_start + 1) as usize)
        .map_err(|e| ScanError::Value(format!("Invalid region start: {e}")))?;
    let p_end = Position::try_from(params.reg_end as usize)
        .map_err(|e| ScanError::Value(format!("Invalid region end: {e}")))?;
    let raw_chunks = index
        .query(target_tid as usize, Interval::from(p_start..=p_end))
        .map_err(|e| ScanError::Io(format!("Index query failed: {e}")))?;
    let chunks = coalesce_chunks(raw_chunks);

    let pool = if params.bgzf_threads > 1 {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(params.bgzf_threads)
                .build()
                .map_err(|e| ScanError::Io(format!("Failed to create BGZF thread pool: {e}")))?,
        )
    } else {
        None
    };

    let advanced_tags = params.qc_nm || params.phase;
    let mut flag_reject_mask = BAM_FSECONDARY as u32;
    if let Some(ex) = params.exclude_flags {
        flag_reject_mask |= ex & 0xFFFF;
    }
    let longinslen = params.long_ins_length * 0.5;
    let contig_len = cov.length;
    let main_contig_bytes = params.contig.as_bytes();

    let mut rec_buf: Vec<u8> = Vec::with_capacity(65_536);
    let mut cigar_buf: Vec<u32> = Vec::with_capacity(4096);
    let mut ev_buf: Vec<InlineEvent> = Vec::with_capacity(256);
    let mut sp_evs: Vec<SplitEvent> = Vec::with_capacity(64);
    let mut ps_scratch = String::with_capacity(32);

    'chunks: for (s_coff, s_uoff, e_vpos) in chunks {
        let mut stream = BgzfStream::new(
            &mut file,
            s_coff,
            s_uoff,
            Some(e_vpos),
            params.bgzf_threads,
            pool.as_ref(),
        )?;

        while stream.read_record_into(e_vpos, &mut rec_buf)? {
            if rec_buf.len() < 32 {
                continue;
            }
            let tid = i32::from_le_bytes([rec_buf[0], rec_buf[1], rec_buf[2], rec_buf[3]]);
            if tid < target_tid {
                if tid < 0 {
                    break 'chunks;
                }
                continue;
            }
            if tid > target_tid {
                break 'chunks;
            }

            let ref_start =
                i32::from_le_bytes([rec_buf[4], rec_buf[5], rec_buf[6], rec_buf[7]]) as i64;
            if ref_start >= params.reg_end {
                break 'chunks;
            }
            if ref_start < params.reg_start {
                continue;
            }

            let mapq = rec_buf[9] as i32;
            if mapq < params.mapq_min {
                continue;
            }

            let flag = u16::from_le_bytes([rec_buf[14], rec_buf[15]]);
            if ((flag as u32) & flag_reject_mask) != 0 {
                continue;
            }

            let l_read_name = rec_buf[8] as usize;
            let n_cigar_raw = u16::from_le_bytes([rec_buf[12], rec_buf[13]]) as usize;
            let qlen =
                i32::from_le_bytes([rec_buf[16], rec_buf[17], rec_buf[18], rec_buf[19]]) as i64;

            let qname_end = 32 + l_read_name;
            let cigar_start = qname_end;
            let cigar_end = cigar_start + n_cigar_raw * 4;
            let seq_bytes_len = if qlen > 0 { ((qlen as usize) + 1) / 2 } else { 0 };
            let seq_start = cigar_end;
            let seq_end = seq_start + seq_bytes_len;
            let qual_end = seq_end + (qlen.max(0) as usize);
            if qual_end > rec_buf.len() {
                continue;
            }

            // Detect SAMv1 long-CIGAR CG:B,I placeholder (`<l_seq>S<rlen>N`)
            let mut need_cg = false;
            if n_cigar_raw == 2 && qlen > 0 {
                let c0 = u32::from_le_bytes([
                    rec_buf[cigar_start],
                    rec_buf[cigar_start + 1],
                    rec_buf[cigar_start + 2],
                    rec_buf[cigar_start + 3],
                ]);
                let c1 = u32::from_le_bytes([
                    rec_buf[cigar_start + 4],
                    rec_buf[cigar_start + 5],
                    rec_buf[cigar_start + 6],
                    rec_buf[cigar_start + 7],
                ]);
                if (c0 & 0x0F) == 4 && (c0 >> 4) == (qlen as u32) && (c1 & 0x0F) == 3 {
                    need_cg = true;
                }
            }

            let aux_slice = &rec_buf[qual_end..];
            let mut aux_parsed: Option<ParsedAux<'_>> = None;
            if need_cg {
                let pa = parse_aux_tags(aux_slice, true);
                if let Some(cg_bytes) = pa.cg {
                    decode_cigar_u32(cg_bytes, &mut cigar_buf);
                } else {
                    decode_cigar_u32(&rec_buf[cigar_start..cigar_end], &mut cigar_buf);
                }
                aux_parsed = Some(pa);
            } else {
                decode_cigar_u32(&rec_buf[cigar_start..cigar_end], &mut cigar_buf);
            }

            let n_cigar = cigar_buf.len();

            // Exact pysam query_alignment_start, query_alignment_end, and O(1) alen check when qlen > 0
            let mut qstart = 0i64;
            let mut qend: i64;
            let mut alen: i64;
            let mut k0 = 0usize;

            if n_cigar == 0 {
                alen = 0;
                qend = qlen;
                if alen < params.alen_min {
                    continue;
                }
            } else {
                while k0 < n_cigar && (cigar_buf[k0] & 0x0F) == 5 {
                    k0 += 1;
                }
                while k0 < n_cigar && (cigar_buf[k0] & 0x0F) == 4 {
                    qstart += (cigar_buf[k0] >> 4) as i64;
                    k0 += 1;
                }
                if k0 == n_cigar {
                    qend = qstart;
                    alen = 0;
                    if alen < params.alen_min {
                        continue;
                    }
                } else if qlen > 0 {
                    let mut k1 = (n_cigar as isize) - 1;
                    let mut trail_s = 0i64;
                    while k1 >= 0 && (cigar_buf[k1 as usize] & 0x0F) == 5 {
                        k1 -= 1;
                    }
                    while k1 >= 0 && (cigar_buf[k1 as usize] & 0x0F) == 4 {
                        trail_s += (cigar_buf[k1 as usize] >> 4) as i64;
                        k1 -= 1;
                    }
                    qend = (qlen - trail_s).max(qstart);
                    alen = qend - qstart;
                    if alen < params.alen_min {
                        continue;
                    }
                } else {
                    qend = 0;
                    alen = 0;
                }
            }

            // Single fused NEON CIGAR scan
            ev_buf.clear();
            let (alen_cigar, mut rlen_cigar, large_op_sum) = cigar_scan_fast(
                &cigar_buf,
                ref_start,
                params.minsvlen_screen.max(0) as u32,
                &mut ev_buf,
            );

            if n_cigar > 0 && qlen <= 0 && k0 < n_cigar {
                alen = alen_cigar;
                qend = qstart + alen;
                if alen < params.alen_min {
                    continue;
                }
            }

            // Read passed all prefilters!
            if store.read_id >= i64::MAX || store.read_count >= i64::MAX {
                return Err(ScanError::Overflow(
                    "lead_provider.read_id exceeded INT64_MAX while scanning region".to_string(),
                ));
            }
            store.read_id += 1;
            store.read_count += 1;
            let curr_read_id = store.read_id;

            let ref_end = if n_cigar == 0 || (flag & BAM_FUNMAP) != 0 {
                ref_start
            } else {
                if rlen_cigar == 0 {
                    rlen_cigar = 1;
                }
                ref_start + rlen_cigar
            };

            // Bulk coverage interval push
            let cs_clamped = ref_start.max(0);
            let ce_clamped = ref_end.min(contig_len);
            if ce_clamped > cs_clamped {
                cov.add_interval(cs_clamped, ce_clamped);
            }

            // Parse aux tags (HP, PS, NM, SA) once per passing read
            let aux = aux_parsed.unwrap_or_else(|| parse_aux_tags(aux_slice, false));
            let hp_val = aux.hp.unwrap_or(0);

            // Haplotype reference interval push
            let pos_lt = (ref_start / params.ld_binsize) * params.ld_binsize;
            let end_lt = (ref_end / params.ld_binsize) * params.ld_binsize;
            if params.reg_start <= ref_start && ref_start < params.reg_end {
                store
                    .hap_ref
                    .record_interval(hp_val, pos_lt, end_lt, params.ld_binsize);
            }

            let has_sa = aux.sa.is_some();
            let is_supp = (flag & BAM_FSUPPLEMENTARY) != 0;
            let is_rev = (flag & BAM_FREVERSE) != 0;
            let use_clips = params.detect_large_ins && !is_supp && !has_sa;

            // NM calculation (exact float64 parity)
            let has_nm_tag = aux.nm.is_some();
            let mut has_nm_val = false;
            let mut read_nm_val = -1.0f64;
            if advanced_tags {
                if let Some(nm_num) = aux.nm {
                    has_nm_val = true;
                    read_nm_val = match nm_num {
                        AuxNum::Int(nm_raw) => {
                            ((nm_raw - large_op_sum) as f64) / ((alen + 1) as f64)
                        }
                        AuxNum::Float(nm_f) => (nm_f - (large_op_sum as f64)) / ((alen + 1) as f64),
                    };
                    nm_sum += read_nm_val;
                    nm_count += 1;
                }
            }

            // Finalize inline soft-clip events (fast-counting skipped SINGLE_LEFT/RIGHT)
            let mut n_inline_evs = 0usize;
            for ev_i in 0..ev_buf.len() {
                let mut iev = ev_buf[ev_i];
                if iev.kind == EV_LONG_INS_CLIP {
                    if use_clips && (iev.svlen as f64) >= longinslen {
                        ev_buf[n_inline_evs] = iev;
                        n_inline_evs += 1;
                    } else if params.skip_single_breaks {
                        if params.reg_start <= iev.ref_start && iev.ref_start < params.reg_end {
                            if iev.ref_start == ref_start {
                                store.leadcounts[SV_SINGLE_LEFT as usize] += 1;
                            } else {
                                store.leadcounts[SV_SINGLE_RIGHT as usize] += 1;
                            }
                        }
                    } else {
                        iev.kind = if iev.ref_start == ref_start {
                            EV_SINGLE_LEFT
                        } else {
                            EV_SINGLE_RIGHT
                        };
                        iev.svlen = 0;
                        ev_buf[n_inline_evs] = iev;
                        n_inline_evs += 1;
                    }
                } else {
                    ev_buf[n_inline_evs] = iev;
                    n_inline_evs += 1;
                }
            }
            ev_buf.truncate(n_inline_evs);

            // Parse SA tag for Lead.for_bnd and read_itersplits
            let mut bnd_res = BndParseResult::None;
            let mut segs: Vec<SplitSeg<'_>> = Vec::new();
            sp_evs.clear();
            let mut sp_malformed_msg: Option<String> = None;

            if let Some(sa_bytes) = aux.sa {
                if !sa_bytes.is_empty() {
                    bnd_res = parse_bnd_sa(
                        sa_bytes,
                        &cigar_buf,
                        ref_start,
                        ref_end,
                        is_rev,
                        has_nm_tag,
                    );

                    if !is_supp {
                        if let Err(mal) = parse_and_classify_splits(
                            sa_bytes,
                            main_contig_bytes,
                            ref_start,
                            ref_end,
                            qstart,
                            qend,
                            qlen,
                            alen,
                            mapq,
                            is_rev,
                            params.max_splits_base,
                            params.max_splits_kb,
                            params.bridge_decoy_splits,
                            params.minsvlen_screen,
                            longinslen,
                            params.seq_cache_maxlen,
                            params.mapq_min,
                            params.keep_lowqual_splits,
                            &mut segs,
                            &mut sp_evs,
                        ) {
                            let qname_raw = &rec_buf[32..qname_end];
                            let qname_clean = match qname_raw.iter().position(|&b| b == 0) {
                                Some(z) => &qname_raw[..z],
                                None => qname_raw,
                            };
                            sp_malformed_msg = Some(format!(
                                "Malformed CIGAR '{}' with pos {} of read '{}'. Skipping.",
                                String::from_utf8_lossy(mal.bad_cigar),
                                String::from_utf8_lossy(mal.bad_pos),
                                String::from_utf8_lossy(qname_clean),
                            ));
                        }
                    }
                }
            }

            if let BndParseResult::Malformed { bad_cigar, bad_pos } = bnd_res {
                let qname_raw = &rec_buf[32..qname_end];
                let qname_clean = match qname_raw.iter().position(|&b| b == 0) {
                    Some(z) => &qname_raw[..z],
                    None => qname_raw,
                };
                warnings.push(format!(
                    "Malformed CIGAR '{}' with pos {} of read '{}'. Skipping.",
                    String::from_utf8_lossy(bad_cigar),
                    String::from_utf8_lossy(bad_pos),
                    String::from_utf8_lossy(qname_clean),
                ));
            }
            if let Some(msg) = sp_malformed_msg {
                warnings.push(msg);
            }

            let has_bnd_valid = matches!(bnd_res, BndParseResult::Valid(_));
            if ev_buf.is_empty() && !has_bnd_valid && sp_evs.is_empty() {
                continue;
            }

            // Lazily allocate ReadMeta + QNAME ONLY for reads that emit at least one lead
            let qname_raw = &rec_buf[32..qname_end];
            let qname_clean = match qname_raw.iter().position(|&b| b == 0) {
                Some(z) => &qname_raw[..z],
                None => qname_raw,
            };
            let ps_bytes = format_ps_bytes(&aux.ps, &mut ps_scratch);
            let read_meta_id = store
                .push_read_meta(
                    curr_read_id,
                    qname_clean,
                    alen as u32,
                    read_nm_val,
                    has_nm_val,
                    hp_val,
                    ps_bytes,
                )
                .map_err(ScanError::Memory)?;

            let packed_seq = &rec_buf[seq_start..seq_end];
            let base_rev_flag = if is_rev { FLAG_IS_REV } else { 0 };
            let supp_flag = if is_supp { FLAG_IS_SA } else { 0 };
            let hap_hint = if (0..=2).contains(&hp_val) {
                hp_val as u8
            } else {
                255
            };

            // 1. Inline leads (exact read_iterindels order)
            for &iev in &ev_buf {
                let (svtype, svlen_i32, payload_id) = match iev.kind {
                    EV_INS => {
                        let mut pid = PAYLOAD_NONE;
                        if iev.svlen <= params.seq_cache_maxlen {
                            let in_reg = params.reg_start <= iev.ref_start
                                && iev.ref_start < params.reg_end;
                            let skip_seq = if in_reg {
                                let bp = ((iev.ref_start / params.ld_binsize) * params.ld_binsize)
                                    as i32;
                                store.ins_bin_count(bp) >= params.consensus_max_reads_bin
                            } else {
                                false
                            };
                            if !skip_seq {
                                pid = decode_ins_seq_to_slab(
                                    store,
                                    packed_seq,
                                    qlen,
                                    iev.qry_start,
                                    iev.qry_end,
                                );
                            }
                        }
                        (SV_INS, iev.svlen as i32, pid)
                    }
                    EV_DEL => (SV_DEL, iev.svlen as i32, PAYLOAD_NONE),
                    EV_LONG_INS_CLIP => (SV_INS, SVLEN_NONE, PAYLOAD_NONE),
                    EV_SINGLE_LEFT => (SV_SINGLE_LEFT, 0i32, PAYLOAD_NONE),
                    _ => (SV_SINGLE_RIGHT, 0i32, PAYLOAD_NONE),
                };

                let in_reg =
                    params.reg_start <= iev.ref_start && iev.ref_start < params.reg_end;
                let bin_pos = if in_reg {
                    ((iev.ref_start / params.ld_binsize) * params.ld_binsize) as i32
                } else {
                    0
                };
                let ld = CompactLead {
                    read_id: curr_read_id,
                    ref_start: iev.ref_start as i32,
                    ref_end: iev.ref_end as i32,
                    qry_start: iev.qry_start as i32,
                    qry_end: iev.qry_end as i32,
                    svlen: svlen_i32,
                    read_meta_id,
                    payload_id,
                    contig_id: 0,
                    bin_pos,
                    mapq: mapq as u8,
                    svtype,
                    flags: base_rev_flag | supp_flag | (SOURCE_INLINE << FLAG_SOURCE_SHIFT),
                    hap_hint,
                };
                if in_reg {
                    store.record_in_region_lead(ld, hp_val, params.consensus_max_reads_bin);
                } else {
                    store.externals.push(ld);
                }
            }

            // 2. Lead.for_bnd
            if let BndParseResult::Valid(cand) = bnd_res {
                let mate_ctg_id = store.intern_contig(cand.mate_ctg);
                let mut bflags = 0u8;
                if cand.is_first {
                    bflags |= BND_FLAG_IS_FIRST;
                }
                if cand.is_reverse {
                    bflags |= BND_FLAG_IS_REVERSE;
                }
                if has_nm_tag {
                    bflags |= BND_FLAG_HAS_SA_NM;
                }
                let bnd_id = store.push_bnd(BndEntry {
                    mate_contig_id: mate_ctg_id,
                    mate_ref_start: cand.mate_ref_start as i32,
                    sa_nm: cand.sa_nm,
                    flags: bflags,
                });
                let in_reg =
                    params.reg_start <= cand.ref_start && cand.ref_start < params.reg_end;
                let bin_pos = if in_reg {
                    ((cand.ref_start / params.ld_binsize) * params.ld_binsize) as i32
                } else {
                    0
                };
                let ld = CompactLead {
                    read_id: curr_read_id,
                    ref_start: cand.ref_start as i32,
                    ref_end: cand.ref_start as i32,
                    qry_start: qstart as i32,
                    qry_end: qend as i32,
                    svlen: 0,
                    read_meta_id,
                    payload_id: bnd_id,
                    contig_id: 0,
                    bin_pos,
                    mapq: mapq as u8,
                    svtype: SV_BND,
                    flags: base_rev_flag
                        | (SOURCE_BND_SA << FLAG_SOURCE_SHIFT)
                        | FLAG_READ_LEN_ZERO
                        | FLAG_BND_SA_META,
                    hap_hint: 0,
                };
                if in_reg {
                    store.record_in_region_lead(ld, 0, params.consensus_max_reads_bin);
                } else {
                    store.externals.push(ld);
                }
            }

            // 3. Split leads (read_itersplits)
            for &spev in &sp_evs {
                let sseg = &segs[spev.seg_idx];
                let same_contig = sseg.ctg == main_contig_bytes;
                let ctg_id = if same_contig {
                    0
                } else {
                    store.intern_contig(sseg.ctg)
                };
                let ld_ref_start = spev.svstart;
                let in_reg = same_contig
                    && params.reg_start <= ld_ref_start
                    && ld_ref_start < params.reg_end;
                let bin_pos = if in_reg {
                    ((ld_ref_start / params.ld_binsize) * params.ld_binsize) as i32
                } else {
                    0
                };

                let (svtype, svlen_i32, ld_ref_end, payload_id) = match spev.kind {
                    SP_INS_LONG => (SV_INS, SVLEN_NONE, ld_ref_start, PAYLOAD_NONE),
                    SP_INS => {
                        let pid = if spev.has_seq {
                            let skip_seq = if in_reg {
                                store.ins_bin_count(bin_pos) >= params.consensus_max_reads_bin
                            } else {
                                false
                            };
                            if skip_seq {
                                PAYLOAD_NONE
                            } else {
                                decode_ins_seq_to_slab(
                                    store,
                                    packed_seq,
                                    qlen,
                                    spev.seq_start,
                                    spev.seq_end,
                                )
                            }
                        } else {
                            PAYLOAD_NONE
                        };
                        (SV_INS, spev.svlen as i32, ld_ref_start, pid)
                    }
                    SP_DEL => (
                        SV_DEL,
                        spev.svlen as i32,
                        ld_ref_start + spev.svlen,
                        PAYLOAD_NONE,
                    ),
                    SP_DUP => (
                        SV_DUP,
                        spev.svlen as i32,
                        ld_ref_start + spev.svlen,
                        PAYLOAD_NONE,
                    ),
                    _ => (
                        SV_INV,
                        spev.svlen as i32,
                        ld_ref_start + spev.svlen,
                        PAYLOAD_NONE,
                    ),
                };

                let sp_rev_flag = if sseg.is_rev { FLAG_IS_REV } else { 0 };
                let src_code = if sseg.is_prim {
                    SOURCE_SPLIT_PRIM
                } else {
                    SOURCE_SPLIT_SUP
                };
                let ld = CompactLead {
                    read_id: curr_read_id,
                    ref_start: ld_ref_start as i32,
                    ref_end: ld_ref_end as i32,
                    qry_start: sseg.qry_start as i32,
                    qry_end: sseg.qry_end as i32,
                    svlen: svlen_i32,
                    read_meta_id,
                    payload_id,
                    contig_id: ctg_id,
                    bin_pos,
                    mapq: sseg.mapq.clamp(0, 255) as u8,
                    svtype,
                    flags: sp_rev_flag | (src_code << FLAG_SOURCE_SHIFT) | FLAG_READ_LEN_ZERO,
                    hap_hint,
                };
                if in_reg {
                    store.record_in_region_lead(ld, hp_val, params.consensus_max_reads_bin);
                } else {
                    store.externals.push(ld);
                }
            }
        }
    }

    store.average_regional_nm = nm_sum / (nm_count.max(1) as f64);
    store.overflow += store.hap_ref.rare_overflow;
    store.hap_ref.rare_overflow = 0;
    store.trim_excess_capacity();

    Ok(warnings)
}

/// Gate M1 read-level prefilter probe returning passing read tuples for direct parity testing
/// against the frozen `0.1.0rc3` oracle.
#[pyfunction]
#[pyo3(signature = (bam_path, contig, reg_start, reg_end, mapq_min, alen_min, exclude_flags=None, bgzf_threads=1))]
pub fn prefilter_region_native(
    py: Python<'_>,
    bam_path: &str,
    contig: &str,
    reg_start: i64,
    reg_end: i64,
    mapq_min: i32,
    alen_min: i64,
    exclude_flags: Option<u32>,
    bgzf_threads: usize,
) -> PyResult<Vec<(String, i64, i64, i64, i32, u16)>> {
    let bpath = bam_path.to_string();
    let ctg = contig.to_string();
    let res = py.detach(move || -> Result<Vec<(String, i64, i64, i64, i32, u16)>, ScanError> {
        if reg_start < 0 || reg_end < reg_start {
            return Err(ScanError::Value(format!(
                "Invalid region bounds: {reg_start}..{reg_end}"
            )));
        }
        let raw_file = File::open(&bpath)
            .map_err(|e| ScanError::Io(format!("Failed to open BAM '{bpath}': {e}")))?;
        let mut file = BufReader::with_capacity(BAM_READER_BUF_BYTES, raw_file);
        let refs = read_bam_header_refs(&mut file)?;
        let target_tid = refs
            .iter()
            .position(|(name, _)| name == &ctg)
            .ok_or_else(|| ScanError::Value(format!("Contig not found: '{ctg}'")))?
            as i32;
        if reg_end == reg_start {
            return Ok(Vec::new());
        }
        let index = load_index(&bpath)?;
        let p_start = Position::try_from((reg_start + 1) as usize)
            .map_err(|e| ScanError::Value(format!("Invalid region start: {e}")))?;
        let p_end = Position::try_from(reg_end as usize)
            .map_err(|e| ScanError::Value(format!("Invalid region end: {e}")))?;
        let chunks = coalesce_chunks(
            index
                .query(target_tid as usize, Interval::from(p_start..=p_end))
                .map_err(|e| ScanError::Io(format!("Index query failed: {e}")))?,
        );
        let pool = if bgzf_threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(bgzf_threads)
                    .build()
                    .map_err(|e| ScanError::Io(format!("ThreadPool error: {e}")))?,
            )
        } else {
            None
        };
        let mut flag_reject_mask = BAM_FSECONDARY as u32;
        if let Some(ex) = exclude_flags {
            flag_reject_mask |= ex & 0xFFFF;
        }

        let mut out = Vec::new();
        let mut rec_buf = Vec::with_capacity(65_536);
        let mut cigar_buf = Vec::with_capacity(4096);
        let mut ev_buf = Vec::with_capacity(64);

        'chunks: for (s_coff, s_uoff, e_vpos) in chunks {
            let mut stream = BgzfStream::new(
                &mut file,
                s_coff,
                s_uoff,
                Some(e_vpos),
                bgzf_threads,
                pool.as_ref(),
            )?;
            while stream.read_record_into(e_vpos, &mut rec_buf)? {
                if rec_buf.len() < 32 {
                    continue;
                }
                let tid = i32::from_le_bytes([rec_buf[0], rec_buf[1], rec_buf[2], rec_buf[3]]);
                if tid < target_tid {
                    if tid < 0 {
                        break 'chunks;
                    }
                    continue;
                }
                if tid > target_tid {
                    break 'chunks;
                }
                let ref_start =
                    i32::from_le_bytes([rec_buf[4], rec_buf[5], rec_buf[6], rec_buf[7]]) as i64;
                if ref_start >= reg_end {
                    break 'chunks;
                }
                if ref_start < reg_start {
                    continue;
                }
                let mapq = rec_buf[9] as i32;
                if mapq < mapq_min {
                    continue;
                }
                let flag = u16::from_le_bytes([rec_buf[14], rec_buf[15]]);
                if ((flag as u32) & flag_reject_mask) != 0 {
                    continue;
                }
                let l_read_name = rec_buf[8] as usize;
                let n_cigar_raw = u16::from_le_bytes([rec_buf[12], rec_buf[13]]) as usize;
                let qlen =
                    i32::from_le_bytes([rec_buf[16], rec_buf[17], rec_buf[18], rec_buf[19]]) as i64;
                let cigar_start = 32 + l_read_name;
                let cigar_end = cigar_start + n_cigar_raw * 4;
                let seq_bytes_len = if qlen > 0 { ((qlen as usize) + 1) / 2 } else { 0 };
                let qual_end = cigar_end + seq_bytes_len + (qlen.max(0) as usize);
                if qual_end > rec_buf.len() {
                    continue;
                }

                let mut need_cg = false;
                if n_cigar_raw == 2 && qlen > 0 {
                    let c0 = u32::from_le_bytes([
                        rec_buf[cigar_start],
                        rec_buf[cigar_start + 1],
                        rec_buf[cigar_start + 2],
                        rec_buf[cigar_start + 3],
                    ]);
                    let c1 = u32::from_le_bytes([
                        rec_buf[cigar_start + 4],
                        rec_buf[cigar_start + 5],
                        rec_buf[cigar_start + 6],
                        rec_buf[cigar_start + 7],
                    ]);
                    if (c0 & 0x0F) == 4 && (c0 >> 4) == (qlen as u32) && (c1 & 0x0F) == 3 {
                        need_cg = true;
                    }
                }
                if need_cg {
                    let pa = parse_aux_tags(&rec_buf[qual_end..], true);
                    if let Some(cg) = pa.cg {
                        decode_cigar_u32(cg, &mut cigar_buf);
                    } else {
                        decode_cigar_u32(&rec_buf[cigar_start..cigar_end], &mut cigar_buf);
                    }
                } else {
                    decode_cigar_u32(&rec_buf[cigar_start..cigar_end], &mut cigar_buf);
                }

                let n_cigar = cigar_buf.len();
                let mut qstart = 0i64;
                let mut alen = 0i64;
                let mut k0 = 0usize;
                if n_cigar == 0 {
                    if alen < alen_min {
                        continue;
                    }
                } else {
                    while k0 < n_cigar && (cigar_buf[k0] & 0x0F) == 5 {
                        k0 += 1;
                    }
                    while k0 < n_cigar && (cigar_buf[k0] & 0x0F) == 4 {
                        qstart += (cigar_buf[k0] >> 4) as i64;
                        k0 += 1;
                    }
                    if k0 == n_cigar {
                        if alen < alen_min {
                            continue;
                        }
                    } else if qlen > 0 {
                        let mut k1 = (n_cigar as isize) - 1;
                        let mut trail_s = 0i64;
                        while k1 >= 0 && (cigar_buf[k1 as usize] & 0x0F) == 5 {
                            k1 -= 1;
                        }
                        while k1 >= 0 && (cigar_buf[k1 as usize] & 0x0F) == 4 {
                            trail_s += (cigar_buf[k1 as usize] >> 4) as i64;
                            k1 -= 1;
                        }
                        let qend = (qlen - trail_s).max(qstart);
                        alen = qend - qstart;
                        if alen < alen_min {
                            continue;
                        }
                    }
                }

                ev_buf.clear();
                let (alen_cigar, mut rlen_cigar, _) =
                    cigar_scan_fast(&cigar_buf, ref_start, u32::MAX, &mut ev_buf);
                if n_cigar > 0 && qlen <= 0 && k0 < n_cigar {
                    alen = alen_cigar;
                    if alen < alen_min {
                        continue;
                    }
                }
                let ref_end = if n_cigar == 0 || (flag & BAM_FUNMAP) != 0 {
                    ref_start
                } else {
                    if rlen_cigar == 0 {
                        rlen_cigar = 1;
                    }
                    ref_start + rlen_cigar
                };
                let qname_raw = &rec_buf[32..32 + l_read_name];
                let qname_clean = match qname_raw.iter().position(|&b| b == 0) {
                    Some(z) => &qname_raw[..z],
                    None => qname_raw,
                };
                out.push((
                    String::from_utf8_lossy(qname_clean).into_owned(),
                    ref_start,
                    ref_end,
                    alen,
                    mapq,
                    flag,
                ));
            }
        }
        Ok(out)
    });

    match res {
        Ok(v) => Ok(v),
        Err(ScanError::Value(m)) => Err(PyValueError::new_err(m)),
        Err(ScanError::Io(m)) | Err(ScanError::Overflow(m)) | Err(ScanError::Memory(m)) => {
            Err(PyOSError::new_err(m))
        }
    }
}
