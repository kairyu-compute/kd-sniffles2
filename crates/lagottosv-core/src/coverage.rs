//! Low-memory sorted-interval coverage, haplotype-reference interval queries,
//! and GIL-free `.fai` streaming FASTA uppercase-'N' run scanner.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use pyo3::exceptions::{PyIndexError, PyOverflowError, PyValueError};
use pyo3::prelude::*;

pub const INT32_MAX_I64: i64 = 2_147_483_647;
const SNF_TILE_SIZE: i64 = 100_000;
const FASTA_TILE_BYTES: usize = 4 * 1024 * 1024;

#[inline]
pub fn upper_bound_i32(slice: &[i32], x: i32) -> usize {
    slice.partition_point(|&v| v <= x)
}

#[inline]
pub fn lower_bound_i32(slice: &[i32], x: i32) -> usize {
    slice.partition_point(|&v| v < x)
}

#[derive(Clone, Debug)]
pub struct CoverageData {
    pub length: i64,
    pub starts: Vec<i32>,
    pub ends: Vec<i32>,
    pub sorted: bool,
    pub has_overflow: bool,
    pub ps: Vec<i64>,
    pub pe: Vec<i64>,
    pub n_starts: Vec<i32>,
    pub n_ends: Vec<i32>,
}

impl CoverageData {
    pub fn new(length: i64) -> Result<Self, String> {
        if length < 0 || length > INT32_MAX_I64 {
            return Err(format!(
                "Contig length {length} exceeds INT32_MAX ({INT32_MAX_I64})"
            ));
        }
        Ok(Self {
            length,
            starts: Vec::new(),
            ends: Vec::new(),
            sorted: true,
            has_overflow: false,
            ps: Vec::new(),
            pe: Vec::new(),
            n_starts: Vec::new(),
            n_ends: Vec::new(),
        })
    }

    #[inline]
    pub fn add_interval(&mut self, start: i64, end: i64) {
        let s = start.max(0);
        let e = end.min(self.length);
        if e <= s {
            return;
        }
        self.starts.push(s as i32);
        self.ends.push(e as i32);
        self.sorted = false;
        self.ps.clear();
        self.pe.clear();
    }

    pub fn set_n_runs(&mut self, n_starts: Vec<i32>, n_ends: Vec<i32>) {
        self.n_starts = n_starts;
        self.n_ends = n_ends;
    }

    pub fn nbytes(&self) -> usize {
        (self.starts.len() + self.ends.len() + self.n_starts.len() + self.n_ends.len()) * 4
            + (self.ps.len() + self.pe.len()) * 8
    }

    pub fn ensure_sorted(&mut self) {
        if self.sorted {
            return;
        }
        self.starts.sort_unstable();
        self.ends.sort_unstable();
        self.ps.clear();
        self.pe.clear();

        if self.starts.len() < 65536 {
            self.has_overflow = false;
        } else {
            // Exact O(N) sweep to find peak depth across all start positions
            let n = self.starts.len();
            let mut j = 0usize;
            let mut max_d = 0usize;
            let mut i = 0usize;
            while i < n {
                let s = self.starts[i];
                while i < n && self.starts[i] == s {
                    i += 1;
                }
                while j < n && self.ends[j] <= s {
                    j += 1;
                }
                let d = i - j;
                if d > max_d {
                    max_d = d;
                    if max_d >= 65536 {
                        break;
                    }
                }
            }
            self.has_overflow = max_d >= 65536;
        }
        self.sorted = true;
    }

    fn ensure_prefix_sums(&mut self) {
        self.ensure_sorted();
        if self.ps.len() == self.starts.len() + 1 {
            return;
        }
        let n = self.starts.len();
        self.ps.clear();
        self.ps.reserve(n + 1);
        self.ps.push(0);
        let mut acc = 0i64;
        for &v in &self.starts {
            acc += v as i64;
            self.ps.push(acc);
        }
        self.pe.clear();
        self.pe.reserve(n + 1);
        self.pe.push(0);
        acc = 0;
        for &v in &self.ends {
            acc += v as i64;
            self.pe.push(acc);
        }
    }

    #[inline]
    fn prefix_cov_sum_one(&self, x: i64) -> i64 {
        let x32 = if x > INT32_MAX_I64 {
            INT32_MAX_I64 as i32
        } else {
            x as i32
        };
        let ks = if x > INT32_MAX_I64 {
            self.starts.len()
        } else {
            lower_bound_i32(&self.starts, x32)
        };
        let ke = if x > INT32_MAX_I64 {
            self.ends.len()
        } else {
            lower_bound_i32(&self.ends, x32)
        };
        (x * (ks as i64) - self.ps[ks]) - (x * (ke as i64) - self.pe[ke])
    }

    #[inline]
    fn is_in_n_mask(&self, coord: i32) -> bool {
        if self.n_starts.is_empty() {
            return false;
        }
        let idx = upper_bound_i32(&self.n_starts, coord);
        if idx == 0 {
            return false;
        }
        coord < self.n_ends[idx - 1]
    }

    #[inline]
    pub fn point_query_norm(&mut self, coord: i64) -> u16 {
        self.ensure_sorted();
        if self.starts.is_empty() {
            return 0;
        }
        let c32 = coord as i32;
        if self.is_in_n_mask(c32) {
            return 0;
        }
        let raw = upper_bound_i32(&self.starts, c32) - upper_bound_i32(&self.ends, c32);
        (raw & 0xFFFF) as u16
    }

    pub fn batch_query(&mut self, coords: &[i64]) -> Vec<i64> {
        self.ensure_sorted();
        let mut out = vec![0i64; coords.len()];
        if self.starts.is_empty() || coords.is_empty() {
            return out;
        }
        let has_n = !self.n_starts.is_empty();
        for (i, &c) in coords.iter().enumerate() {
            let c32 = c as i32;
            if has_n && self.is_in_n_mask(c32) {
                out[i] = 0;
            } else {
                let raw = upper_bound_i32(&self.starts, c32) - upper_bound_i32(&self.ends, c32);
                out[i] = (raw & 0xFFFF) as i64;
            }
        }
        out
    }

    pub fn materialize_slice(&mut self, start_raw: i64, stop_raw: i64) -> Vec<u16> {
        let start = start_raw.max(0);
        let stop = stop_raw.min(self.length);
        if stop <= start {
            return Vec::new();
        }
        let slen = (stop - start) as usize;
        self.ensure_sorted();
        if self.starts.is_empty() {
            return vec![0u16; slen];
        }
        let start32 = start as i32;
        let stop32 = stop as i32;

        let init_d = (upper_bound_i32(&self.starts, start32) as i64)
            - (upper_bound_i32(&self.ends, start32) as i64);
        let mut diff = vec![0i32; slen + 1];
        diff[0] = init_d as i32;

        let i0 = upper_bound_i32(&self.starts, start32);
        let i1 = lower_bound_i32(&self.starts, stop32);
        for &sv in &self.starts[i0..i1] {
            diff[(sv - start32) as usize] += 1;
        }
        let j0 = upper_bound_i32(&self.ends, start32);
        let j1 = lower_bound_i32(&self.ends, stop32);
        for &ev in &self.ends[j0..j1] {
            diff[(ev - start32) as usize] -= 1;
        }

        let mut cov = Vec::with_capacity(slen);
        let mut acc = 0i64;
        for &dv in &diff[..slen] {
            acc += dv as i64;
            cov.push((acc & 0xFFFF) as u16);
        }

        if !self.n_starts.is_empty() {
            let mut n_idx = upper_bound_i32(&self.n_ends, start32);
            while n_idx < self.n_starts.len() {
                let ns = self.n_starts[n_idx];
                if ns >= stop32 {
                    break;
                }
                let ne = self.n_ends[n_idx];
                let cs = if ns > start32 {
                    (ns - start32) as usize
                } else {
                    0
                };
                let ce = if ne < stop32 {
                    (ne - start32) as usize
                } else {
                    slen
                };
                if ce > cs {
                    cov[cs..ce].fill(0);
                }
                n_idx += 1;
            }
        }
        cov
    }

    pub fn sum(&mut self) -> u64 {
        if self.length == 0 {
            return 0;
        }
        self.ensure_sorted();
        if self.starts.is_empty() {
            return 0;
        }
        if !self.has_overflow {
            let mut total: i64 = 0;
            for (&s, &e) in self.starts.iter().zip(self.ends.iter()) {
                total += (e as i64) - (s as i64);
            }
            if !self.n_starts.is_empty() {
                self.ensure_prefix_sums();
                for (&ns, &ne) in self.n_starts.iter().zip(self.n_ends.iter()) {
                    total -= self.prefix_cov_sum_one(ne as i64) - self.prefix_cov_sum_one(ns as i64);
                }
            }
            return total as u64;
        }

        let mut total = 0u64;
        let mut pos = 0i64;
        while pos < self.length {
            let tile = self.materialize_slice(pos, (pos + SNF_TILE_SIZE).min(self.length));
            for v in tile {
                total += v as u64;
            }
            pos += SNF_TILE_SIZE;
        }
        total
    }

    pub fn mean(&mut self) -> f64 {
        if self.length == 0 {
            return f64::NAN;
        }
        (self.sum() as f64) / (self.length as f64)
    }

    pub fn max_val(&mut self) -> Result<u16, String> {
        if self.length == 0 {
            return Err(
                "zero-size array to reduction operation maximum which has no identity".to_string(),
            );
        }
        self.ensure_sorted();
        if self.starts.is_empty() {
            return Ok(0);
        }
        if !self.has_overflow && self.n_starts.is_empty() {
            let n = self.starts.len();
            let mut j = 0usize;
            let mut best = 0usize;
            let mut i = 0usize;
            while i < n {
                let s = self.starts[i];
                while i < n && self.starts[i] == s {
                    i += 1;
                }
                while j < n && self.ends[j] <= s {
                    j += 1;
                }
                let d = i - j;
                if d > best {
                    best = d;
                }
            }
            return Ok(best as u16);
        }

        let mut best = 0u16;
        let mut pos = 0i64;
        while pos < self.length {
            let tile = self.materialize_slice(pos, (pos + SNF_TILE_SIZE).min(self.length));
            for v in tile {
                if v > best {
                    best = v;
                }
            }
            pos += SNF_TILE_SIZE;
        }
        Ok(best)
    }

    pub fn compute_snf_block_coverages(
        &mut self,
        offsets: &[i64],
        snf_block_size: i64,
        binsize: i64,
    ) -> HashMap<i64, HashMap<i64, i64>> {
        let mut result: HashMap<i64, HashMap<i64, i64>> = HashMap::with_capacity(offsets.len());
        if offsets.is_empty() {
            return result;
        }
        let samples_per_block = snf_block_size / binsize;
        let n_total_bins = (self.length + binsize - 1) / binsize;

        self.ensure_sorted();
        if self.starts.is_empty() {
            for &bo in offsets {
                let mut blk = HashMap::new();
                let bi = bo / snf_block_size;
                for i in 0..samples_per_block {
                    if bi * samples_per_block + i >= n_total_bins {
                        break;
                    }
                    blk.insert(bo + i * binsize, 0);
                }
                result.insert(bo, blk);
            }
            return result;
        }

        let inv_w = binsize as f64;
        if self.has_overflow {
            for &bo in offsets {
                let be = (bo + snf_block_size).min(self.length);
                if be <= bo {
                    result.insert(bo, HashMap::new());
                    continue;
                }
                let tile = self.materialize_slice(bo, be);
                let n_bins = (tile.len() as i64 + binsize - 1) / binsize;
                let mut blk = HashMap::with_capacity(n_bins as usize);
                for i in 0..n_bins {
                    let s = (i * binsize) as usize;
                    let e = ((i + 1) * binsize).min(tile.len() as i64) as usize;
                    let mut acc = 0u64;
                    for &v in &tile[s..e] {
                        acc += v as u64;
                    }
                    let mv = (acc as f64) / inv_w;
                    blk.insert(bo + i * binsize, mv.round_ties_even() as i64);
                }
                result.insert(bo, blk);
            }
            return result;
        }

        self.ensure_prefix_sums();
        let has_n = !self.n_starts.is_empty();
        let n_len = self.n_starts.len();

        for &bo in offsets {
            let bi = bo / snf_block_size;
            let start_bin = bi * samples_per_block;
            if start_bin >= n_total_bins {
                result.insert(bo, HashMap::new());
                continue;
            }
            let cnt = samples_per_block.min(n_total_bins - start_bin);
            let blk_s = bo;
            let blk_e = (bo + cnt * binsize).min(self.length);

            let mut bin_sums = vec![0i64; cnt as usize];
            let mut prev_f = self.prefix_cov_sum_one(bo);
            for i in 0..(cnt as usize) {
                let edge = (bo + ((i as i64) + 1) * binsize).min(self.length);
                let cur_f = self.prefix_cov_sum_one(edge);
                bin_sums[i] = cur_f - prev_f;
                prev_f = cur_f;
            }

            if has_n {
                let mut n_idx = upper_bound_i32(&self.n_ends, blk_s as i32);
                while n_idx < n_len {
                    let ns = self.n_starts[n_idx] as i64;
                    if ns >= blk_e {
                        break;
                    }
                    let ne = self.n_ends[n_idx] as i64;
                    let cs = ns.max(blk_s);
                    let ce = ne.min(blk_e);
                    if ce > cs {
                        let b0 = ((cs - bo) / binsize) as usize;
                        let b1 = ((ce - 1 - bo) / binsize) as usize;
                        for b in b0..=b1 {
                            let bs_b = bo + (b as i64) * binsize;
                            let be_b = (bs_b + binsize).min(blk_e);
                            let os = cs.max(bs_b);
                            let oe = ce.min(be_b);
                            if oe > os {
                                bin_sums[b] -=
                                    self.prefix_cov_sum_one(oe) - self.prefix_cov_sum_one(os);
                            }
                        }
                    }
                    n_idx += 1;
                }
            }

            let mut blk = HashMap::with_capacity(cnt as usize);
            for (i, &s_val) in bin_sums.iter().enumerate() {
                let rounded = ((s_val as f64) / inv_w).round_ties_even() as i64;
                blk.insert(bo + (i as i64) * binsize, rounded);
            }
            result.insert(bo, blk);
        }

        result
    }
}

#[derive(Clone, Debug, Default)]
pub struct HapRefStore {
    pub starts: [Vec<i32>; 3],
    pub ends: [Vec<i32>; 3],
    pub sorted: bool,
    pub rare_bins: HashMap<(i32, i64), u16>,
    pub rare_overflow: u64,
}

impl HapRefStore {
    #[inline]
    pub fn record_interval(&mut self, hp_val: i64, pos_lt: i64, end_lt: i64, step: i64) {
        if (0..=2).contains(&hp_val) && end_lt <= INT32_MAX_I64 {
            if end_lt > pos_lt {
                let h = hp_val as usize;
                self.starts[h].push(pos_lt as i32);
                self.ends[h].push(end_lt as i32);
                self.sorted = false;
            }
        } else {
            let mut p = pos_lt;
            while p < end_lt {
                let entry = self.rare_bins.entry((p as i32, hp_val)).or_insert(0);
                if *entry < u16::MAX {
                    *entry += 1;
                } else {
                    self.rare_overflow += 1;
                }
                p += step;
            }
        }
    }

    pub fn ensure_sorted(&mut self) {
        if self.sorted {
            return;
        }
        for h in 0..3 {
            self.starts[h].sort_unstable();
            self.ends[h].sort_unstable();
        }
        self.sorted = true;
    }

    pub fn query_bins(&mut self, seeds: &[i32]) -> (Vec<i64>, Vec<i64>, Vec<i64>) {
        self.ensure_sorted();
        let n = seeds.len();
        let mut out = [vec![0i64; n], vec![0i64; n], vec![0i64; n]];
        for h in 0..3 {
            let sa = &self.starts[h];
            let ea = &self.ends[h];
            if sa.is_empty() {
                continue;
            }
            for (i, &seed) in seeds.iter().enumerate() {
                let cnt = upper_bound_i32(sa, seed) - upper_bound_i32(ea, seed);
                out[h][i] = cnt.min(65535) as i64;
            }
        }
        let [o0, o1, o2] = out;
        (o0, o1, o2)
    }
}

#[pyclass(name = "RustCoverage")]
pub struct PyRustCoverage {
    pub inner: CoverageData,
}

#[pymethods]
impl PyRustCoverage {
    #[new]
    fn new(length: i64) -> PyResult<Self> {
        let inner = CoverageData::new(length).map_err(PyOverflowError::new_err)?;
        Ok(Self { inner })
    }

    fn __len__(&self) -> usize {
        self.inner.length as usize
    }

    #[getter]
    fn size(&self) -> i64 {
        self.inner.length
    }

    #[getter]
    fn ndim(&self) -> usize {
        1
    }

    #[getter]
    fn shape(&self) -> (i64,) {
        (self.inner.length,)
    }

    #[getter]
    fn nbytes(&self) -> usize {
        self.inner.nbytes()
    }

    fn add_interval(&mut self, start: i64, end: i64) {
        self.inner.add_interval(start, end);
    }

    fn add_intervals_bulk(&mut self, starts: Vec<i32>, ends: Vec<i32>) -> PyResult<()> {
        if starts.len() != ends.len() {
            return Err(PyValueError::new_err("starts and ends must have equal length"));
        }
        for (s, e) in starts.into_iter().zip(ends.into_iter()) {
            self.inner.add_interval(s as i64, e as i64);
        }
        Ok(())
    }

    fn set_n_runs(&mut self, n_starts: Vec<i32>, n_ends: Vec<i32>) -> PyResult<()> {
        if n_starts.len() != n_ends.len() {
            return Err(PyValueError::new_err("n_starts and n_ends must have equal length"));
        }
        self.inner.set_n_runs(n_starts, n_ends);
        Ok(())
    }

    fn batch_query(&mut self, coords: Vec<i64>) -> Vec<i64> {
        self.inner.batch_query(&coords)
    }

    fn point_query(&mut self, raw_idx: i64) -> PyResult<u16> {
        let idx = if raw_idx < 0 {
            raw_idx + self.inner.length
        } else {
            raw_idx
        };
        if idx < 0 || idx >= self.inner.length {
            return Err(PyIndexError::new_err(format!(
                "index {raw_idx} is out of bounds for axis 0 with size {}",
                self.inner.length
            )));
        }
        Ok(self.inner.point_query_norm(idx))
    }

    fn materialize_slice(&mut self, start: i64, stop: i64) -> Vec<u16> {
        self.inner.materialize_slice(start, stop)
    }

    fn sum(&mut self) -> u64 {
        self.inner.sum()
    }

    fn mean(&mut self) -> f64 {
        self.inner.mean()
    }

    fn max(&mut self) -> PyResult<u16> {
        self.inner.max_val().map_err(PyValueError::new_err)
    }

    fn compute_snf_block_coverages(
        &mut self,
        offsets: Vec<i64>,
        snf_block_size: i64,
        binsize: i64,
    ) -> HashMap<i64, HashMap<i64, i64>> {
        self.inner
            .compute_snf_block_coverages(&offsets, snf_block_size, binsize)
    }
}

fn merge_sorted_spans(mut spans: Vec<(i64, i64)>) -> Vec<(i64, i64)> {
    spans.retain(|&(s, e)| e > s);
    if spans.is_empty() {
        return spans;
    }
    spans.sort_unstable();
    let mut merged = Vec::with_capacity(spans.len());
    merged.push(spans[0]);
    for &(s, e) in &spans[1..] {
        let last = merged.last_mut().unwrap();
        if s <= last.1 {
            if e > last.1 {
                last.1 = e;
            }
        } else {
            merged.push((s, e));
        }
    }
    merged
}

struct FaiEntry {
    length: i64,
    offset: u64,
    linebases: u64,
    linewidth: u64,
}

fn read_fai_entry(fai_path: &Path, contig: &str) -> std::io::Result<Option<FaiEntry>> {
    let f = File::open(fai_path)?;
    let reader = BufReader::new(f);
    for line_res in reader.lines() {
        let line = line_res?;
        let mut parts = line.split('\t');
        let Some(name) = parts.next() else { continue };
        if name != contig {
            continue;
        }
        let (Some(len_s), Some(off_s), Some(lb_s), Some(lw_s)) =
            (parts.next(), parts.next(), parts.next(), parts.next())
        else {
            return Ok(None);
        };
        let (Ok(length), Ok(offset), Ok(linebases), Ok(linewidth)) = (
            len_s.parse::<i64>(),
            off_s.parse::<u64>(),
            lb_s.parse::<u64>(),
            lw_s.parse::<u64>(),
        ) else {
            return Ok(None);
        };
        if linebases == 0 || linewidth < linebases {
            return Ok(None);
        }
        return Ok(Some(FaiEntry {
            length,
            offset,
            linebases,
            linewidth,
        }));
    }
    Ok(None)
}

fn scan_fasta_n_runs_impl(
    fasta_path: &str,
    contig: &str,
    regions: Option<Vec<(i64, i64)>>,
) -> Result<Option<(Vec<i32>, Vec<i32>)>, String> {
    let fpath = Path::new(fasta_path);
    let fai_path = Path::new(&format!("{fasta_path}.fai")).to_path_buf();
    if !fpath.exists() || !fai_path.exists() {
        return Ok(None);
    }

    let mut file = File::open(fpath).map_err(|e| format!("Failed to open FASTA: {e}"))?;
    let mut magic = [0u8; 2];
    if file.read(&mut magic).unwrap_or(0) == 2 && magic == [0x1f, 0x8b] {
        // Compressed FASTA (.gz/.bgz): delegate to pysam.FastaFile
        return Ok(None);
    }

    let Some(entry) = read_fai_entry(&fai_path, contig)
        .map_err(|e| format!("Failed to read FAI index: {e}"))?
    else {
        return Ok(None);
    };
    if entry.length > INT32_MAX_I64 {
        return Ok(None);
    }

    let spans = match regions {
        None => vec![(0i64, entry.length)],
        Some(raw) => {
            let clamped: Vec<(i64, i64)> = raw
                .into_iter()
                .map(|(s, e)| (s.max(0), e.min(entry.length)))
                .collect();
            merge_sorted_spans(clamped)
        }
    };

    let mut out_s: Vec<i32> = Vec::new();
    let mut out_e: Vec<i32> = Vec::new();
    let mut buf = vec![0u8; FASTA_TILE_BYTES];

    for (span_s, span_e) in spans {
        if span_e <= span_s {
            continue;
        }
        let s_u = span_s as u64;
        let start_file_off =
            entry.offset + (s_u / entry.linebases) * entry.linewidth + (s_u % entry.linebases);
        file.seek(SeekFrom::Start(start_file_off))
            .map_err(|e| format!("FASTA seek failed: {e}"))?;

        let mut base_pos = span_s;
        let mut in_run = false;
        let mut run_start = 0i32;

        while base_pos < span_e {
            let remaining_bases = (span_e - base_pos) as u64;
            // Read enough bytes to cover remaining bases including line breaks
            let full_lines = remaining_bases / entry.linebases + 2;
            let want = ((full_lines * entry.linewidth) as usize).min(FASTA_TILE_BYTES);
            let n_read = file
                .read(&mut buf[..want])
                .map_err(|e| format!("FASTA read failed: {e}"))?;
            if n_read == 0 {
                break;
            }
            for &ch in &buf[..n_read] {
                if ch == b'\n' || ch == b'\r' {
                    continue;
                }
                if ch == b'N' {
                    if !in_run {
                        run_start = base_pos as i32;
                        in_run = true;
                    }
                } else if in_run {
                    out_s.push(run_start);
                    out_e.push(base_pos as i32);
                    in_run = false;
                }
                base_pos += 1;
                if base_pos >= span_e {
                    break;
                }
            }
        }

        if in_run {
            out_s.push(run_start);
            out_e.push(span_e as i32);
        }
    }

    Ok(Some((out_s, out_e)))
}

#[pyfunction]
#[pyo3(signature = (fasta_path, contig, regions=None))]
pub fn scan_fasta_n_runs_native(
    py: Python<'_>,
    fasta_path: &str,
    contig: &str,
    regions: Option<Vec<(i64, i64)>>,
) -> PyResult<Option<(Vec<i32>, Vec<i32>)>> {
    let fpath = fasta_path.to_string();
    let ctg = contig.to_string();
    py.detach(|| scan_fasta_n_runs_impl(&fpath, &ctg, regions))
        .map_err(PyValueError::new_err)
}
