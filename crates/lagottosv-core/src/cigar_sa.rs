//! Exact Rust implementation of `CIGAR_analyze`, `Lead.for_bnd`, and `read_itersplits` / `sv.classify_splits`
//! including `--bridge-decoy-splits` with `seg_idx`-sorted per-read deduplication.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

pub const SP_INS_LONG: u8 = 1;
pub const SP_INS: u8 = 2;
pub const SP_DEL: u8 = 3;
pub const SP_DUP: u8 = 4;
pub const SP_INV: u8 = 5;

#[derive(Clone, Copy, Debug)]
pub struct SplitSeg<'a> {
    pub ctg: &'a [u8],
    pub ref_start: i64,
    pub ref_end: i64,
    pub qry_start: i64,
    pub qry_end: i64,
    pub mapq: i32,
    pub is_rev: bool,
    pub is_prim: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct SplitEvent {
    pub kind: u8,
    pub seg_idx: usize,
    pub svstart: i64,
    pub svlen: i64,
    pub seq_start: i64,
    pub seq_end: i64,
    pub has_seq: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct BndCandidate<'a> {
    pub mate_ctg: &'a [u8],
    pub ref_start: i64,
    pub mate_ref_start: i64,
    pub sa_nm: i64,
    pub is_first: bool,
    pub is_reverse: bool,
}

#[derive(Debug)]
pub enum BndParseResult<'a> {
    None,
    Valid(BndCandidate<'a>),
    Malformed { bad_cigar: &'a [u8], bad_pos: &'a [u8] },
}

#[derive(Debug)]
pub enum CigarError {
    UnknownOp(u8),
    InvalidNumber,
}

#[inline]
pub fn parse_i64_slice(s: &[u8]) -> Option<i64> {
    let mut i = 0usize;
    let n = s.len();
    while i < n && (s[i] == b' ' || s[i] == b'\t') {
        i += 1;
    }
    let mut neg = false;
    if i < n && (s[i] == b'-' || s[i] == b'+') {
        if s[i] == b'-' {
            neg = true;
        }
        i += 1;
    }
    let mut has_digit = false;
    let mut val = 0i64;
    while i < n {
        let ch = s[i];
        if ch.is_ascii_digit() {
            val = val.checked_mul(10)?.checked_add((ch - b'0') as i64)?;
            has_digit = true;
            i += 1;
        } else {
            break;
        }
    }
    while i < n && (s[i] == b' ' || s[i] == b'\t') {
        i += 1;
    }
    if !has_digit || i != n {
        return None;
    }
    Some(if neg { -val } else { val })
}

#[inline]
pub fn cigar_analyze_bytes(s: &[u8]) -> Result<(i64, i64, i64, i64), CigarError> {
    let mut num = 0i64;
    let mut has_digit = false;
    let mut readspan = 0i64;
    let mut refspan = 0i64;
    let mut clip_start: i64 = -1;
    let mut clip = 0i64;

    for &ch in s {
        if ch.is_ascii_digit() {
            num = num * 10 + (ch - b'0') as i64;
            has_digit = true;
        } else {
            if !has_digit {
                return Err(CigarError::InvalidNumber);
            }
            let mut handled = false;
            if ch == b'M' || ch == b'I' || ch == b'X' || ch == b'=' {
                readspan += num;
                handled = true;
            }
            if ch == b'M' || ch == b'D' || ch == b'X' || ch == b'=' || ch == b'N' {
                refspan += num;
                handled = true;
            }
            if !handled {
                if ch == b'S' || ch == b'H' {
                    if clip_start < 0 && (readspan + refspan) > 0 {
                        clip_start = clip;
                    }
                    clip += num;
                } else {
                    return Err(CigarError::UnknownOp(ch));
                }
            }
            num = 0;
            has_digit = false;
        }
    }

    if clip_start < 0 {
        clip_start = clip;
    }
    Ok((clip_start, clip - clip_start, refspan, readspan))
}

#[pyfunction]
pub fn cigar_analyze_native(cigar: &str) -> PyResult<(i64, i64, i64, i64)> {
    match cigar_analyze_bytes(cigar.as_bytes()) {
        Ok(res) => Ok(res),
        Err(CigarError::UnknownOp(ch)) => Err(PyValueError::new_err(format!(
            "Unknown CIGAR operation: '{}'",
            ch as char
        ))),
        Err(CigarError::InvalidNumber) => {
            Err(PyValueError::new_err("Invalid numeric length in CIGAR"))
        }
    }
}

#[inline]
fn split_sa_fields<'a>(tok: &'a [u8]) -> Option<[&'a [u8]; 6]> {
    let mut out = [&b""[..]; 6];
    let mut field_idx = 0usize;
    let mut start = 0usize;
    for (i, &b) in tok.iter().enumerate() {
        if b == b',' {
            if field_idx >= 5 {
                return None;
            }
            out[field_idx] = &tok[start..i];
            field_idx += 1;
            start = i + 1;
        }
    }
    if field_idx != 5 {
        return None;
    }
    out[5] = &tok[start..];
    Some(out)
}

#[inline]
pub fn parse_bnd_sa<'a>(
    sa_bytes: &'a [u8],
    cigar: &[u32],
    ref_start: i64,
    ref_end: i64,
    read_is_rev: bool,
    has_nm_tag: bool,
) -> BndParseResult<'a> {
    let mut left_clip = 0i64;
    let mut right_clip = 0i64;
    if !cigar.is_empty() {
        let op_first = cigar[0] & 0x0F;
        if op_first == 4 || op_first == 5 {
            left_clip = (cigar[0] >> 4) as i64;
        }
        let op_last = cigar[cigar.len() - 1] & 0x0F;
        if op_last == 4 || op_last == 5 {
            right_clip = (cigar[cigar.len() - 1] >> 4) as i64;
        }
    }

    let (bnd_ref_start, bnd_is_first) = if left_clip > right_clip {
        (ref_start + 1, false)
    } else {
        (ref_end, true)
    };

    // First non-empty ';'-separated SA entry only
    let Some(tok) = sa_bytes.split(|&b| b == b';').find(|s| !s.is_empty()) else {
        return BndParseResult::None;
    };
    let Some(fields) = split_sa_fields(tok) else {
        return BndParseResult::None;
    };

    let sa_is_rev = fields[2] == b"-";
    if sa_is_rev == read_is_rev {
        return BndParseResult::None;
    }

    let Some(sa_pos_1based) = parse_i64_slice(fields[1]) else {
        return BndParseResult::None;
    };
    let sa_nm = if has_nm_tag {
        match parse_i64_slice(fields[5]) {
            Some(v) => v,
            None => return BndParseResult::None,
        }
    } else {
        0
    };

    let sa_pos = sa_pos_1based - 1;
    let Ok((sa_lclip, sa_rclip, sa_refspan, _sa_readspan)) = cigar_analyze_bytes(fields[3]) else {
        return BndParseResult::Malformed {
            bad_cigar: fields[3],
            bad_pos: fields[1],
        };
    };

    let bnd_is_rev = sa_rclip > sa_lclip;
    let mate_ref_start = if bnd_is_rev {
        sa_pos + sa_refspan
    } else if bnd_is_first {
        sa_pos + 1
    } else {
        sa_pos + 2
    };

    BndParseResult::Valid(BndCandidate {
        mate_ctg: fields[0],
        ref_start: bnd_ref_start,
        mate_ref_start,
        sa_nm,
        is_first: bnd_is_first,
        is_reverse: bnd_is_rev,
    })
}

#[inline]
fn classify_split_pair(
    last: &SplitSeg<'_>,
    curr: &SplitSeg<'_>,
    curr_idx: usize,
    minsvlen_screen: i64,
    seq_cache_maxlen: i64,
    mapq_min: i32,
    keep_lowqual_splits: bool,
    out_evs: &mut Vec<SplitEvent>,
) -> i32 {
    if curr.ctg != last.ctg {
        return 0;
    }

    let rev = curr.is_rev;
    let fwd = !rev;
    let min_mq = curr.mapq.min(last.mapq);

    if curr.is_rev == last.is_rev {
        let dq = curr.qry_start - last.qry_end;
        let dr_fwd = curr.ref_start - last.ref_end;
        let dr_rev = last.ref_start - curr.ref_end;

        if fwd && dq >= minsvlen_screen && (dq - dr_fwd) >= minsvlen_screen {
            if keep_lowqual_splits || min_mq >= mapq_min {
                let has_seq = dq <= seq_cache_maxlen;
                out_evs.push(SplitEvent {
                    kind: SP_INS,
                    seg_idx: curr_idx,
                    svstart: curr.ref_start,
                    svlen: dq,
                    seq_start: if has_seq { last.qry_end } else { 0 },
                    seq_end: if has_seq { curr.qry_start } else { 0 },
                    has_seq,
                });
            }
            return 1;
        } else if rev && dq >= minsvlen_screen && (dq - dr_rev) >= minsvlen_screen {
            if keep_lowqual_splits || min_mq >= mapq_min {
                let has_seq = dq <= seq_cache_maxlen;
                out_evs.push(SplitEvent {
                    kind: SP_INS,
                    seg_idx: curr_idx,
                    svstart: last.ref_start,
                    svlen: dq,
                    seq_start: if has_seq { last.qry_end } else { 0 },
                    seq_end: if has_seq { curr.qry_start } else { 0 },
                    has_seq,
                });
            }
            return 1;
        } else if fwd && dr_fwd >= minsvlen_screen && (dr_fwd - dq) >= minsvlen_screen {
            if keep_lowqual_splits || min_mq >= mapq_min {
                out_evs.push(SplitEvent {
                    kind: SP_DEL,
                    seg_idx: curr_idx,
                    svstart: curr.ref_start,
                    svlen: -dr_fwd,
                    seq_start: 0,
                    seq_end: 0,
                    has_seq: false,
                });
            }
            return 1;
        } else if rev && dr_rev >= minsvlen_screen && (dr_rev - dq) >= minsvlen_screen {
            if keep_lowqual_splits || min_mq >= mapq_min {
                out_evs.push(SplitEvent {
                    kind: SP_DEL,
                    seg_idx: curr_idx,
                    svstart: last.ref_start,
                    svlen: -dr_rev,
                    seq_start: 0,
                    seq_end: 0,
                    has_seq: false,
                });
            }
            return 1;
        } else if fwd && curr.ref_start <= last.ref_end {
            let svlen = last.ref_end - curr.ref_start;
            if svlen >= minsvlen_screen {
                if keep_lowqual_splits || min_mq >= mapq_min {
                    out_evs.push(SplitEvent {
                        kind: SP_DUP,
                        seg_idx: curr_idx,
                        svstart: curr.ref_start,
                        svlen,
                        seq_start: 0,
                        seq_end: 0,
                        has_seq: false,
                    });
                }
                return 1;
            }
        } else if rev && last.ref_start <= curr.ref_end {
            let svlen = curr.ref_end - last.ref_start;
            if svlen >= minsvlen_screen {
                if keep_lowqual_splits || min_mq >= mapq_min {
                    out_evs.push(SplitEvent {
                        kind: SP_DUP,
                        seg_idx: curr_idx,
                        svstart: last.ref_start,
                        svlen,
                        seq_start: 0,
                        seq_end: 0,
                        has_seq: false,
                    });
                }
                return 1;
            }
        }
    } else if fwd && curr.ref_start <= last.ref_start {
        let svlen = last.ref_start - curr.ref_start;
        if svlen >= minsvlen_screen {
            if keep_lowqual_splits || min_mq >= mapq_min {
                out_evs.push(SplitEvent {
                    kind: SP_INV,
                    seg_idx: curr_idx,
                    svstart: curr.ref_start,
                    svlen,
                    seq_start: 0,
                    seq_end: 0,
                    has_seq: false,
                });
            }
            return 1;
        }
    } else if fwd && curr.ref_start > last.ref_start {
        let svlen = curr.ref_start - last.ref_start;
        if svlen >= minsvlen_screen {
            if keep_lowqual_splits || min_mq >= mapq_min {
                out_evs.push(SplitEvent {
                    kind: SP_INV,
                    seg_idx: curr_idx,
                    svstart: last.ref_start,
                    svlen,
                    seq_start: 0,
                    seq_end: 0,
                    has_seq: false,
                });
            }
            return 1;
        }
    } else if rev && curr.ref_end >= last.ref_end {
        let svlen = curr.ref_end - last.ref_end;
        if svlen >= minsvlen_screen {
            if keep_lowqual_splits || min_mq >= mapq_min {
                out_evs.push(SplitEvent {
                    kind: SP_INV,
                    seg_idx: curr_idx,
                    svstart: last.ref_end,
                    svlen,
                    seq_start: 0,
                    seq_end: 0,
                    has_seq: false,
                });
            }
            return 1;
        }
    } else if rev && curr.ref_end < last.ref_end {
        let svlen = last.ref_end - curr.ref_end;
        if svlen >= minsvlen_screen {
            if keep_lowqual_splits || min_mq >= mapq_min {
                out_evs.push(SplitEvent {
                    kind: SP_INV,
                    seg_idx: curr_idx,
                    svstart: curr.ref_end,
                    svlen,
                    seq_start: 0,
                    seq_end: 0,
                    has_seq: false,
                });
            }
            return 1;
        }
    }

    0
}

#[inline]
fn classify_splits_pass(
    segs: &[SplitSeg<'_>],
    minsvlen_screen: i64,
    half_long_ins: f64,
    seq_cache_maxlen: i64,
    mapq_min: i32,
    keep_lowqual_splits: bool,
    out_evs: &mut Vec<SplitEvent>,
) -> i32 {
    out_evs.clear();
    let mut hints = 0i32;
    if segs.is_empty() {
        return 0;
    }

    let first = &segs[0];
    if (first.qry_start as f64) >= half_long_ins && (keep_lowqual_splits || first.mapq >= mapq_min)
    {
        out_evs.push(SplitEvent {
            kind: SP_INS_LONG,
            seg_idx: 0,
            svstart: first.ref_start,
            svlen: 0,
            seq_start: 0,
            seq_end: 0,
            has_seq: false,
        });
    }

    for i in 1..segs.len() {
        hints += classify_split_pair(
            &segs[i - 1],
            &segs[i],
            i,
            minsvlen_screen,
            seq_cache_maxlen,
            mapq_min,
            keep_lowqual_splits,
            out_evs,
        );
    }

    hints
}

#[inline]
fn sort_and_dedup_split_events(segs: &[SplitSeg<'_>], evs: &mut Vec<SplitEvent>) {
    evs.sort_by_key(|e| e.seg_idx);
    let mut out_n = 0usize;
    for i in 0..evs.len() {
        let ev_i = evs[i];
        let ctg_i = segs[ev_i.seg_idx].ctg;
        let mut dup = false;
        for j in 0..out_n {
            let ev_j = evs[j];
            if ev_j.kind == ev_i.kind
                && ev_j.svstart == ev_i.svstart
                && ev_j.svlen == ev_i.svlen
                && segs[ev_j.seg_idx].ctg == ctg_i
            {
                dup = true;
                break;
            }
        }
        if !dup {
            evs[out_n] = ev_i;
            out_n += 1;
        }
    }
    evs.truncate(out_n);
}

#[derive(Debug)]
pub struct SplitMalformed<'a> {
    pub bad_cigar: &'a [u8],
    pub bad_pos: &'a [u8],
}

#[allow(clippy::too_many_arguments)]
pub fn parse_and_classify_splits<'a>(
    sa_bytes: &'a [u8],
    main_contig: &'a [u8],
    ref_start: i64,
    ref_end: i64,
    qstart: i64,
    qend: i64,
    qlen: i64,
    alen: i64,
    mapq: i32,
    is_rev: bool,
    max_splits_base: f64,
    max_splits_kb: f64,
    bridge_decoy_splits: bool,
    minsvlen_screen: i64,
    half_long_ins: f64,
    seq_cache_maxlen: i64,
    mapq_min: i32,
    keep_lowqual_splits: bool,
    segs: &mut Vec<SplitSeg<'a>>,
    out_evs: &mut Vec<SplitEvent>,
) -> Result<(), SplitMalformed<'a>> {
    segs.clear();
    out_evs.clear();

    let mut n_supps = 0usize;
    let mut n_main_supps = 0usize;
    for tok in sa_bytes.split(|&b| b == b';') {
        if tok.is_empty() {
            continue;
        }
        n_supps += 1;
        if bridge_decoy_splits {
            let ctg_slice = match memchr::memchr(b',', tok) {
                Some(idx) => &tok[..idx],
                None => tok,
            };
            if ctg_slice == main_contig {
                n_main_supps += 1;
            }
        }
    }

    let limit = max_splits_base + max_splits_kb * ((qlen as f64) / 1000.0);
    let pass_gate = if bridge_decoy_splits {
        n_supps <= 64 && (n_main_supps as f64) <= limit
    } else {
        (n_supps as f64) <= limit
    };
    if !pass_gate {
        return Ok(());
    }

    let prim_qry_start = if is_rev { qlen - qend } else { qstart };
    segs.push(SplitSeg {
        ctg: main_contig,
        ref_start,
        ref_end,
        qry_start: prim_qry_start,
        qry_end: prim_qry_start + alen,
        mapq,
        is_rev,
        is_prim: true,
    });

    for tok in sa_bytes.split(|&b| b == b';') {
        if tok.is_empty() {
            continue;
        }
        let Some(fields) = split_sa_fields(tok) else {
            return Err(SplitMalformed {
                bad_cigar: tok,
                bad_pos: b"",
            });
        };
        let (Some(sa_pos_1based), Some(sa_mapq)) =
            (parse_i64_slice(fields[1]), parse_i64_slice(fields[4]))
        else {
            return Err(SplitMalformed {
                bad_cigar: fields[3],
                bad_pos: fields[1],
            });
        };
        let Ok((sa_lclip, sa_rclip, sa_refspan, sa_readspan)) = cigar_analyze_bytes(fields[3])
        else {
            return Err(SplitMalformed {
                bad_cigar: fields[3],
                bad_pos: fields[1],
            });
        };
        let sa_is_rev = fields[2] == b"-";
        let sa_pos = sa_pos_1based - 1;
        let split_qry_start = if sa_is_rev { sa_rclip } else { sa_lclip };
        segs.push(SplitSeg {
            ctg: fields[0],
            ref_start: sa_pos,
            ref_end: sa_pos + sa_refspan,
            qry_start: split_qry_start,
            qry_end: split_qry_start + sa_readspan,
            mapq: sa_mapq as i32,
            is_rev: sa_is_rev,
            is_prim: false,
        });
    }

    // Stable sort matching Python Timsort by qry_start
    segs.sort_by_key(|s| s.qry_start);

    let sp_hints = classify_splits_pass(
        segs,
        minsvlen_screen,
        half_long_ins,
        seq_cache_maxlen,
        mapq_min,
        keep_lowqual_splits,
        out_evs,
    );

    if bridge_decoy_splits {
        let mut prev_main_idx: Option<usize> = None;
        for si in 0..segs.len() {
            if segs[si].ctg == main_contig {
                if let Some(prev) = prev_main_idx {
                    if si > prev + 1 {
                        classify_split_pair(
                            &segs[prev],
                            &segs[si],
                            si,
                            minsvlen_screen,
                            seq_cache_maxlen,
                            mapq_min,
                            keep_lowqual_splits,
                            out_evs,
                        );
                    }
                }
                prev_main_idx = Some(si);
            }
        }
        if out_evs.len() > 1 {
            sort_and_dedup_split_events(segs, out_evs);
        }
    } else if sp_hints == 0 && segs.len() > 2 {
        let first_rev = segs[0].is_rev;
        let first_ctg = segs[0].ctg;
        let mut kept_n = 1usize;
        for si in 1..segs.len() {
            if segs[si].is_rev == first_rev && segs[si].ctg == first_ctg {
                segs[kept_n] = segs[si];
                kept_n += 1;
            }
        }
        if kept_n == 2 {
            segs.truncate(2);
            segs.sort_by_key(|s| s.qry_start);
            classify_splits_pass(
                segs,
                minsvlen_screen,
                half_long_ins,
                seq_cache_maxlen,
                mapq_min,
                keep_lowqual_splits,
                out_evs,
            );
        }
    }

    Ok(())
}
