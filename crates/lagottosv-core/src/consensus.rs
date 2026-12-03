//! Exact native ARM64 NEON implementation of `consensus.novel_from_reads` for klen == 6 over {A, C, G, T}.

use memchr::memchr;
use pyo3::prelude::*;
use pyo3::types::{PyList, PyString};

use crate::neon::{count_ident_u8, validate_acgt_u8};

const BIT2BASE: [u8; 4] = [b'A', b'C', b'G', b'T'];

const fn make_base2bit() -> [i8; 256] {
    let mut t = [-1i8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t
}

const BASE2BIT: [i8; 256] = make_base2bit();

#[inline]
fn encode_6mer(s: &[u8], pos: usize) -> i32 {
    let b0 = BASE2BIT[s[pos] as usize] as i32;
    let b1 = BASE2BIT[s[pos + 1] as usize] as i32;
    let b2 = BASE2BIT[s[pos + 2] as usize] as i32;
    let b3 = BASE2BIT[s[pos + 3] as usize] as i32;
    let b4 = BASE2BIT[s[pos + 4] as usize] as i32;
    let b5 = BASE2BIT[s[pos + 5] as usize] as i32;
    if (b0 | b1 | b2 | b3 | b4 | b5) < 0 {
        return -1;
    }
    (b0 << 10) | (b1 << 8) | (b2 << 6) | (b3 << 4) | (b4 << 2) | b5
}

pub fn novel_from_reads_bytes(
    best: &[u8],
    others_slab: &[u8],
    others_ranges: &[(usize, usize)],
    klen: i32,
    skip: i32,
    skip_repetitive: i32,
) -> Option<String> {
    if klen != 6 || skip <= 0 || skip_repetitive <= 0 {
        return None;
    }
    let best_len = best.len();
    if best_len == 0 {
        return Some(String::new());
    }
    if !validate_acgt_u8(best) {
        return None;
    }
    for &(s, e) in others_ranges {
        if !validate_acgt_u8(&others_slab[s..e]) {
            return None;
        }
    }

    let skip_u = skip as usize;
    let skip_rep_u = skip_repetitive as usize;

    // 4096-entry stack 6-mer anchor table (-1 = empty, -2 = taboo, >= 0 = unique pos)
    let mut anchors = [-1i32; 4096];
    let limit_best = best_len.saturating_sub(6);
    let mut pos = 0usize;
    while pos < limit_best {
        let code = encode_6mer(best, pos) as usize;
        let cur_a = anchors[code];
        if cur_a == -1 {
            anchors[code] = pos as i32;
        } else if cur_a >= 0 {
            anchors[code] = -2;
        }
        pos += skip_rep_u;
    }

    let n_others = others_ranges.len();
    let mut alns_buf = vec![b'-'; n_others.saturating_mul(best_len)];
    let mut n_alns = 0usize;

    for &(o_s, o_e) in others_ranges {
        let other = &others_slab[o_s..o_e];
        let row_start = n_alns * best_len;
        let row = &mut alns_buf[row_start..row_start + best_len];
        let limit_other = other.len().saturating_sub(6);

        let mut last_i: isize = -1;
        let mut last_j: isize = -1;
        let mut conseq_len = 0usize;
        let mut span = 0usize;
        let mut j = 0usize;

        while j < limit_other {
            let code = encode_6mer(other, j) as usize;
            let i_anc_i32 = anchors[code];
            if i_anc_i32 >= 0 {
                let i_anc = i_anc_i32 as isize;
                let j_is = j as isize;
                if (i_anc - j_is <= 6 && j_is - i_anc <= 6) && (last_i < 0 || i_anc > last_i) {
                    if last_i < 0 {
                        if j > 0 {
                            let fill = (i_anc as usize).min(best_len);
                            row[..fill].fill(b'-');
                            conseq_len = i_anc as usize;
                        }
                    } else {
                        let fwd_i = (i_anc - last_i) as usize;
                        let mut fwd_j = (j_is - last_j) as usize;
                        if conseq_len + fwd_j > best_len {
                            fwd_j = best_len.saturating_sub(conseq_len);
                        }
                        if fwd_i == fwd_j && fwd_j > 0 {
                            let dj = (j_is - last_j) as usize;
                            span += dj;
                            let lj = last_j as usize;
                            let li = last_i as usize;
                            let m = count_ident_u8(
                                &other[lj + 1..lj + 1 + dj],
                                &best[li + 1..li + 1 + dj],
                            );
                            let ident_ratio = (m as f64) / (dj as f64);
                            if ident_ratio >= 0.5 {
                                row[conseq_len..conseq_len + fwd_j]
                                    .copy_from_slice(&other[lj..lj + fwd_j]);
                            } else {
                                row[conseq_len..conseq_len + fwd_j].fill(b'-');
                            }
                            conseq_len += fwd_j;
                        } else if fwd_j > 0 {
                            row[conseq_len..conseq_len + fwd_j].fill(b'-');
                            conseq_len += fwd_j;
                        }
                    }
                    last_i = i_anc;
                    last_j = j_is;
                }
            }
            j += skip_u;
        }

        if conseq_len < best_len {
            row[conseq_len..best_len].fill(b'-');
        }

        // Filter contiguous non-gap blocks (exact consensus.py:357-374)
        let mut h = 0usize;
        while h < best_len {
            if row[h] == b'-' {
                h += 1;
            } else {
                let h0 = h;
                h = match memchr(b'-', &row[h0..best_len]) {
                    Some(off) => h0 + off,
                    None => best_len,
                };
                let run_len = h - h0;
                let ident_cnt = count_ident_u8(&best[h0..h], &row[h0..h]);
                if !((ident_cnt as f64) / (run_len as f64) > 0.5 && ident_cnt > 5) {
                    row[h0..h].fill(b'-');
                }
            }
        }

        if (span as f64) / (best_len as f64) > 0.2 {
            n_alns += 1;
        }
    }

    // Flatten column consensus (exact consensus.py:379-400)
    let mut out = vec![0u8; best_len];
    let maxal = (1 + n_alns) as f64;
    for idx in 0..best_len {
        let mut counts = [0i32; 4];
        let mut al_len = 0i32;
        for r_idx in 0..n_alns {
            let ch = alns_buf[r_idx * best_len + idx];
            if ch != b'-' {
                al_len += 1;
                counts[BASE2BIT[ch as usize] as usize] += 1;
            }
        }
        if al_len < 2 || (al_len as f64) / maxal < 0.25 {
            out[idx] = best[idx];
        } else {
            counts[BASE2BIT[best[idx] as usize] as usize] += 1;
            // Exact util.most_common tie-breaking: descending count, then descending ASCII (T>G>C>A)
            let mut top1_c = 0i32;
            let mut top2_c = 0i32;
            let mut top1_b = 0usize;
            let mut n_dist = 0i32;
            for b_bit in (0..4usize).rev() {
                let c = counts[b_bit];
                if c > 0 {
                    n_dist += 1;
                    if c > top1_c {
                        top2_c = top1_c;
                        top1_c = c;
                        top1_b = b_bit;
                    } else if c > top2_c {
                        top2_c = c;
                    }
                }
            }
            if n_dist > 1 && (top1_c - top2_c) >= 3 {
                out[idx] = BIT2BASE[top1_b];
            } else {
                out[idx] = best[idx];
            }
        }
    }

    // SAFETY: every byte in `out` is in {'A', 'C', 'G', 'T'}
    Some(unsafe { String::from_utf8_unchecked(out) })
}

#[pyfunction]
pub fn novel_from_reads_native(
    py: Python<'_>,
    best_seq: &str,
    other_seqs: &Bound<'_, PyList>,
    klen: i32,
    skip: i32,
    skip_repetitive: i32,
) -> PyResult<Option<String>> {
    if klen != 6 || skip <= 0 || skip_repetitive <= 0 || !best_seq.is_ascii() {
        return Ok(None);
    }
    if best_seq.is_empty() {
        return Ok(Some(String::new()));
    }

    let best_bytes = best_seq.as_bytes().to_vec();
    let n_others = other_seqs.len();
    let mut others_slab = Vec::with_capacity(n_others.saturating_mul(best_bytes.len()));
    let mut others_ranges = Vec::with_capacity(n_others);

    for item in other_seqs.iter() {
        let Ok(py_str) = item.cast::<PyString>() else {
            return Ok(None);
        };
        let Ok(s) = py_str.to_str() else {
            return Ok(None);
        };
        if !s.is_ascii() {
            return Ok(None);
        }
        let start = others_slab.len();
        others_slab.extend_from_slice(s.as_bytes());
        others_ranges.push((start, others_slab.len()));
    }

    let res = py.detach(|| {
        novel_from_reads_bytes(
            &best_bytes,
            &others_slab,
            &others_ranges,
            klen,
            skip,
            skip_repetitive,
        )
    });
    Ok(res)
}
