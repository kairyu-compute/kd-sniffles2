//! Explicit ARM64 NEON SIMD kernels with exact scalar fallbacks for LagottoSV.

#[cfg(all(target_arch = "aarch64", not(feature = "disable-neon")))]
use core::arch::aarch64::*;

pub const EV_INS: u8 = 1;
pub const EV_DEL: u8 = 2;
pub const EV_LONG_INS_CLIP: u8 = 3;
pub const EV_SINGLE_LEFT: u8 = 4;
pub const EV_SINGLE_RIGHT: u8 = 5;

#[derive(Clone, Copy, Debug)]
pub struct InlineEvent {
    pub kind: u8,
    pub ref_start: i64,
    pub ref_end: i64,
    pub qry_start: i64,
    pub qry_end: i64,
    pub svlen: i64,
}

pub const NT16_LUT: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

#[inline]
pub const fn have_neon() -> bool {
    cfg!(all(target_arch = "aarch64", not(feature = "disable-neon")))
}

#[inline]
pub fn validate_acgt_u8(s: &[u8]) -> bool {
    let n = s.len();
    let mut i = 0usize;

    #[cfg(all(target_arch = "aarch64", not(feature = "disable-neon")))]
    {
        if n >= 16 {
            unsafe {
                let v_a = vdupq_n_u8(b'A');
                let v_c = vdupq_n_u8(b'C');
                let v_g = vdupq_n_u8(b'G');
                let v_t = vdupq_n_u8(b'T');
                let ptr = s.as_ptr();
                while i + 16 <= n {
                    let v = vld1q_u8(ptr.add(i));
                    let ok = vorrq_u8(
                        vorrq_u8(vceqq_u8(v, v_a), vceqq_u8(v, v_c)),
                        vorrq_u8(vceqq_u8(v, v_g), vceqq_u8(v, v_t)),
                    );
                    if vminvq_u8(ok) == 0 {
                        return false;
                    }
                    i += 16;
                }
            }
        }
    }

    while i < n {
        let c = s[i];
        if c != b'A' && c != b'C' && c != b'G' && c != b'T' {
            return false;
        }
        i += 1;
    }
    true
}

#[inline]
pub fn count_ident_u8(a: &[u8], b: &[u8]) -> usize {
    let n = a.len().min(b.len());
    let mut m = 0usize;
    let mut i = 0usize;

    #[cfg(all(target_arch = "aarch64", not(feature = "disable-neon")))]
    {
        unsafe {
            let pa = a.as_ptr();
            let pb = b.as_ptr();
            while i + 16 <= n {
                let mut acc = vdupq_n_u8(0);
                let mut chunk_end = i + 255 * 16;
                if chunk_end > n {
                    chunk_end = n - ((n - i) & 15);
                }
                while i < chunk_end {
                    let eq = vceqq_u8(vld1q_u8(pa.add(i)), vld1q_u8(pb.add(i)));
                    acc = vsubq_u8(acc, eq);
                    i += 16;
                }
                m += vaddlvq_u8(acc) as usize;
            }
        }
    }

    while i < n {
        if a[i] == b[i] {
            m += 1;
        }
        i += 1;
    }
    m
}

/// Decode 4-bit packed BAM sequence slice `[start, end)` into `dst` (appending `end - start` bytes).
/// Caller must ensure `start <= end` and `(end + 1) / 2 <= packed.len()`.
#[inline]
pub fn decode_seq_slice_append(packed: &[u8], start: usize, end: usize, dst: &mut Vec<u8>) {
    if end <= start {
        return;
    }
    let slen = end - start;
    let base_len = dst.len();
    dst.resize(base_len + slen, 0);
    let out = &mut dst[base_len..];

    let mut k = start;
    let mut out_i = 0usize;

    #[cfg(all(target_arch = "aarch64", not(feature = "disable-neon")))]
    {
        if slen >= 32 {
            if (k & 1) != 0 {
                out[out_i] = NT16_LUT[(packed[k >> 1] & 0x0F) as usize];
                out_i += 1;
                k += 1;
            }
            unsafe {
                let lut = vld1q_u8(NT16_LUT.as_ptr());
                let mask_lo = vdupq_n_u8(0x0F);
                let p_ptr = packed.as_ptr();
                let o_ptr = out.as_mut_ptr();
                while k + 32 <= end {
                    let bytes = vld1q_u8(p_ptr.add(k >> 1));
                    let hi = vshrq_n_u8(bytes, 4);
                    let lo = vandq_u8(bytes, mask_lo);
                    let inter0 = vzip1q_u8(hi, lo);
                    let inter1 = vzip2q_u8(hi, lo);
                    vst1q_u8(o_ptr.add(out_i), vqtbl1q_u8(lut, inter0));
                    vst1q_u8(o_ptr.add(out_i + 16), vqtbl1q_u8(lut, inter1));
                    k += 32;
                    out_i += 32;
                }
            }
        }
    }

    while k < end {
        let nib = (packed[k >> 1] >> (((!k) & 1) << 2)) & 0x0F;
        out[out_i] = NT16_LUT[nib as usize];
        out_i += 1;
        k += 1;
    }
}

#[inline]
fn cigar_scan_scalar_range(
    cigar: &[u32],
    start_ci: usize,
    end_ci: usize,
    minsvlen: u32,
    ev_buf: &mut Vec<InlineEvent>,
    alen_cigar: &mut i64,
    rlen_cigar: &mut i64,
    large_op_sum: &mut i64,
    pos_read: &mut i64,
    pos_ref: &mut i64,
) {
    for &w in &cigar[start_ci..end_ci] {
        let op = w & 0x0F;
        let oplen = (w >> 4) as i64;
        let oplen_u32 = w >> 4;
        if op == 0 || op == 7 || op == 8 {
            *alen_cigar += oplen;
            *rlen_cigar += oplen;
            *pos_read += oplen;
            *pos_ref += oplen;
        } else if op == 1 {
            *alen_cigar += oplen;
            if oplen_u32 > 10 {
                *large_op_sum += oplen;
            }
            if oplen_u32 >= minsvlen {
                ev_buf.push(InlineEvent {
                    kind: EV_INS,
                    ref_start: *pos_ref,
                    ref_end: *pos_ref,
                    qry_start: *pos_read,
                    qry_end: *pos_read + oplen,
                    svlen: oplen,
                });
            }
            *pos_read += oplen;
        } else if op == 2 {
            *rlen_cigar += oplen;
            if oplen_u32 > 10 {
                *large_op_sum += oplen;
            }
            if oplen_u32 >= minsvlen {
                ev_buf.push(InlineEvent {
                    kind: EV_DEL,
                    ref_start: *pos_ref + oplen,
                    ref_end: *pos_ref,
                    qry_start: *pos_read,
                    qry_end: *pos_read,
                    svlen: -oplen,
                });
            }
            *pos_ref += oplen;
        } else if op == 3 {
            *rlen_cigar += oplen;
            *pos_ref += oplen;
        } else if op == 4 {
            if oplen_u32 >= minsvlen {
                ev_buf.push(InlineEvent {
                    kind: EV_LONG_INS_CLIP,
                    ref_start: *pos_ref,
                    ref_end: *pos_ref,
                    qry_start: *pos_read,
                    qry_end: *pos_read + oplen,
                    svlen: oplen,
                });
            }
            *pos_read += oplen;
        }
    }
}

/// Single-pass fused CIGAR scanner using 4-wide ARM64 NEON with 64-bit pairwise widening
/// accumulators (`vpadalq_u32`) and exact scalar fallback on event chunks and tail.
/// Returns `(alen_cigar, rlen_cigar, large_op_sum)`.
#[inline]
pub fn cigar_scan_fast(
    cigar: &[u32],
    ref_start: i64,
    minsvlen: u32,
    ev_buf: &mut Vec<InlineEvent>,
) -> (i64, i64, i64) {
    let mut alen_cigar = 0i64;
    let mut rlen_cigar = 0i64;
    let mut large_op_sum = 0i64;
    let mut pos_read = 0i64;
    let mut pos_ref = ref_start;
    let mut ci = 0usize;
    let n_cigar = cigar.len();

    #[cfg(all(target_arch = "aarch64", not(feature = "disable-neon")))]
    {
        if n_cigar >= 4 {
            unsafe {
                let v_0f = vdupq_n_u32(0x0F);
                let v_0 = vdupq_n_u32(0);
                let v_1 = vdupq_n_u32(1);
                let v_2 = vdupq_n_u32(2);
                let v_3 = vdupq_n_u32(3);
                let v_4 = vdupq_n_u32(4);
                let v_7 = vdupq_n_u32(7);
                let v_8 = vdupq_n_u32(8);
                let v_10 = vdupq_n_u32(10);
                let v_minsv = vdupq_n_u32(minsvlen);

                let mut v_alen64 = vdupq_n_u64(0);
                let mut v_rlen64 = vdupq_n_u64(0);
                let mut v_s64 = vdupq_n_u64(0);
                let mut v_large64 = vdupq_n_u64(0);

                let ptr = cigar.as_ptr();
                while ci + 4 <= n_cigar {
                    let w = vld1q_u32(ptr.add(ci));
                    let op = vandq_u32(w, v_0f);
                    let len = vshrq_n_u32(w, 4);

                    let is_ins = vceqq_u32(op, v_1);
                    let is_del = vceqq_u32(op, v_2);
                    let is_s = vceqq_u32(op, v_4);
                    let is_id = vorrq_u32(is_ins, is_del);
                    let is_ev_op = vorrq_u32(is_id, is_s);
                    let ev_mask = vandq_u32(is_ev_op, vcgeq_u32(len, v_minsv));

                    if vmaxvq_u32(ev_mask) == 0 {
                        let is_m = vorrq_u32(
                            vorrq_u32(vceqq_u32(op, v_0), vceqq_u32(op, v_7)),
                            vceqq_u32(op, v_8),
                        );
                        let is_n = vceqq_u32(op, v_3);
                        v_alen64 = vpadalq_u32(v_alen64, vandq_u32(len, vorrq_u32(is_m, is_ins)));
                        v_rlen64 = vpadalq_u32(
                            v_rlen64,
                            vandq_u32(len, vorrq_u32(vorrq_u32(is_m, is_del), is_n)),
                        );
                        v_s64 = vpadalq_u32(v_s64, vandq_u32(len, is_s));
                        v_large64 = vpadalq_u32(
                            v_large64,
                            vandq_u32(len, vandq_u32(is_id, vcgtq_u32(len, v_10))),
                        );
                        ci += 4;
                    } else {
                        let a_add = vaddvq_u64(v_alen64) as i64;
                        let r_add = vaddvq_u64(v_rlen64) as i64;
                        let s_add = vaddvq_u64(v_s64) as i64;
                        let l_add = vaddvq_u64(v_large64) as i64;
                        alen_cigar += a_add;
                        rlen_cigar += r_add;
                        pos_read += a_add + s_add;
                        pos_ref += r_add;
                        large_op_sum += l_add;
                        v_alen64 = vdupq_n_u64(0);
                        v_rlen64 = vdupq_n_u64(0);
                        v_s64 = vdupq_n_u64(0);
                        v_large64 = vdupq_n_u64(0);

                        cigar_scan_scalar_range(
                            cigar,
                            ci,
                            ci + 4,
                            minsvlen,
                            ev_buf,
                            &mut alen_cigar,
                            &mut rlen_cigar,
                            &mut large_op_sum,
                            &mut pos_read,
                            &mut pos_ref,
                        );
                        ci += 4;
                    }
                }
                let a_add = vaddvq_u64(v_alen64) as i64;
                let r_add = vaddvq_u64(v_rlen64) as i64;
                let s_add = vaddvq_u64(v_s64) as i64;
                let l_add = vaddvq_u64(v_large64) as i64;
                alen_cigar += a_add;
                rlen_cigar += r_add;
                pos_read += a_add + s_add;
                pos_ref += r_add;
                large_op_sum += l_add;
            }
        }
    }

    if ci < n_cigar {
        cigar_scan_scalar_range(
            cigar,
            ci,
            n_cigar,
            minsvlen,
            ev_buf,
            &mut alen_cigar,
            &mut rlen_cigar,
            &mut large_op_sum,
            &mut pos_read,
            &mut pos_ref,
        );
    }

    (alen_cigar, rlen_cigar, large_op_sum)
}
