//! Bit-exact `statistics._float_sqrt_of_frac`, bin metric calculation, and O(M) two-stack
//! cluster merging operating directly on compact Rust lead slabs.

use pyo3::prelude::*;

use crate::store::{CompactLead, LeadStoreInner, MergedClusterDesc, SV_BND, SV_INS};

const SQRT_BIT_WIDTH: i32 = 109;

/// Minimal 256-bit unsigned integer (little-endian limbs) for bit-exact `_float_sqrt_of_frac`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct U256([u64; 4]);

impl U256 {
    const ZERO: Self = Self([0, 0, 0, 0]);

    #[inline]
    const fn from_u128(v: u128) -> Self {
        Self([v as u64, (v >> 64) as u64, 0, 0])
    }

    #[inline]
    const fn is_zero(self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }

    #[inline]
    fn bit_len(self) -> u32 {
        for i in (0..4).rev() {
            if self.0[i] != 0 {
                return (i as u32) * 64 + (64 - self.0[i].leading_zeros());
            }
        }
        0
    }

    #[inline]
    fn shl(self, shift: u32) -> Self {
        if shift == 0 {
            return self;
        }
        if shift >= 256 {
            return Self::ZERO;
        }
        let word_shift = (shift / 64) as usize;
        let bit_shift = shift % 64;
        let mut out = [0u64; 4];
        for i in word_shift..4 {
            out[i] |= self.0[i - word_shift] << bit_shift;
            if bit_shift > 0 && i > word_shift {
                out[i] |= self.0[i - word_shift - 1] >> (64 - bit_shift);
            }
        }
        Self(out)
    }

    #[inline]
    fn ge(self, other: Self) -> bool {
        for i in (0..4).rev() {
            if self.0[i] != other.0[i] {
                return self.0[i] > other.0[i];
            }
        }
        true
    }

    #[inline]
    fn sub(self, other: Self) -> Self {
        let mut out = [0u64; 4];
        let mut borrow = 0u64;
        for i in 0..4 {
            let (d1, b1) = self.0[i].overflowing_sub(other.0[i]);
            let (d2, b2) = d1.overflowing_sub(borrow);
            out[i] = d2;
            borrow = (b1 as u64) + (b2 as u64);
        }
        Self(out)
    }

    #[inline]
    fn set_bit(&mut self, bit: u32) {
        self.0[(bit / 64) as usize] |= 1u64 << (bit % 64);
    }

    #[inline]
    fn get_bit(self, bit: u32) -> u64 {
        (self.0[(bit / 64) as usize] >> (bit % 64)) & 1
    }

    #[inline]
    fn as_u128(self) -> u128 {
        (self.0[0] as u128) | ((self.0[1] as u128) << 64)
    }

    fn div_rem(self, den: Self) -> (Self, Self) {
        debug_assert!(!den.is_zero());
        if !self.ge(den) {
            return (Self::ZERO, self);
        }
        let n_bits = self.bit_len();
        let mut quot = Self::ZERO;
        let mut rem = Self::ZERO;
        for bit in (0..n_bits).rev() {
            rem = rem.shl(1);
            rem.0[0] |= self.get_bit(bit);
            if rem.ge(den) {
                rem = rem.sub(den);
                quot.set_bit(bit);
            }
        }
        (quot, rem)
    }
}

#[inline]
fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let bits = 128 - n.leading_zeros();
    let mut x = 1u128 << ((bits + 1) / 2);
    loop {
        let y = (x + n / x) >> 1;
        if y >= x {
            return x;
        }
        x = y;
    }
}

#[inline]
fn integer_sqrt_of_frac_rto_u256(n: U256, m: U256) -> u128 {
    let (quot, rem) = n.div_rem(m);
    let q_u128 = quot.as_u128();
    let a = isqrt_u128(q_u128);
    // a*a*m == n  <=>  a*a == quot && rem == 0
    let inexact = (a * a != q_u128) || !rem.is_zero();
    a | (inexact as u128)
}

/// Bit-exact Rust equivalent of CPython `statistics._float_sqrt_of_frac(n, m)`.
/// Guarantees 0-ULP drift across all binary64 outputs for positive integers `n`, `m`.
#[inline]
pub fn float_sqrt_of_frac(n: u128, m: u128) -> f64 {
    if n == 0 || m == 0 {
        return 0.0;
    }
    let n_bits = (128 - n.leading_zeros()) as i32;
    let m_bits = (128 - m.leading_zeros()) as i32;
    let q = (n_bits - m_bits - SQRT_BIT_WIDTH).div_euclid(2);
    let rto = if q >= 0 {
        let m_sh = U256::from_u128(m).shl((2 * q) as u32);
        integer_sqrt_of_frac_rto_u256(U256::from_u128(n), m_sh)
    } else {
        let n_sh = U256::from_u128(n).shl((-2 * q) as u32);
        integer_sqrt_of_frac_rto_u256(n_sh, U256::from_u128(m))
    };
    (rto as f64) * 2.0_f64.powi(q)
}

#[pyfunction]
pub fn float_sqrt_of_frac_native(num: u128, den: u128) -> f64 {
    float_sqrt_of_frac(num, den)
}

#[inline]
fn compute_cluster_metrics(
    raw_leads: &[CompactLead],
    active_normal: &[u32],
    normal_start: u32,
    normal_end: u32,
) -> (f64, f64) {
    let slice = &active_normal[normal_start as usize..normal_end as usize];
    let n_leads = slice.len();
    let n = n_leads.min(100);
    if n == 0 {
        return (0.0, 0.0);
    }
    if n > 1 {
        let step = n_leads / n;
        let x0 = raw_leads[slice[0] as usize].ref_start as i64;
        let mut svlen_sum: i64 = 0;
        let mut s_ref: i128 = 0;
        let mut ss_ref: i128 = 0;
        let mut cnt: usize = 0;
        let mut i = 0usize;
        while i < n_leads {
            let ld = &raw_leads[slice[i] as usize];
            svlen_sum += ld.svlen as i64;
            let d = (ld.ref_start as i64 - x0) as i128;
            s_ref += d;
            ss_ref += d * d;
            cnt += 1;
            i += step;
        }
        let mean_svlen = (svlen_sum as f64) / (n as f64);
        let num = (cnt as i128) * ss_ref - s_ref * s_ref;
        let stdev_start = if num <= 0 {
            0.0
        } else {
            float_sqrt_of_frac(num as u128, (cnt * (cnt - 1)) as u128)
        };
        (mean_svlen, stdev_start)
    } else {
        (raw_leads[slice[0] as usize].svlen as f64, 0.0)
    }
}

/// Exact Rust implementation of `cluster.resolve` initial bin cluster creation and O(M) two-stack
/// backtracking merge (`i = max(0, i - 2)`), operating directly on compact `CompactLead` slabs.
#[allow(clippy::too_many_arguments)]
pub fn resolve_svtype_clusters(
    store: &mut LeadStoreInner,
    sv_idx: usize,
    tr_intervals: Option<&[(i64, i64)]>,
    dev_min_leads_cluster: usize,
    cluster_binsize: i64,
    cfg_repeat: bool,
    cluster_r: f64,
    cluster_repeat_h: f64,
    cluster_repeat_h_max: f64,
    cluster_merge_bnd: i64,
) -> usize {
    store.ensure_bins_built(sv_idx);

    let bins = &store.bins[sv_idx];
    if bins.is_empty() {
        store.resolved_clusters[sv_idx].clear();
        store.active_normal[sv_idx].clear();
        store.active_long[sv_idx].clear();
        return 0;
    }

    let seeds: Vec<i32> = bins.iter().map(|b| b.bin_pos).collect();
    let (ref_hp0, ref_hp1, ref_hp2) = store.hap_ref.query_bins(&seeds);

    let is_ins = sv_idx == SV_INS as usize;
    let is_bnd = sv_idx == SV_BND as usize;

    let tr = tr_intervals.filter(|s| !s.is_empty());
    let mut tr_index = 0usize;
    let (mut tr_start, mut tr_end) = tr.map(|s| s[0]).unwrap_or((0, 0));

    let raw_leads = &store.raw_leads[sv_idx];
    let mut active_normal: Vec<u32> = Vec::with_capacity(raw_leads.len());
    let mut active_long: Vec<u32> = if is_ins { Vec::new() } else { Vec::new() };
    let mut clusters: Vec<MergedClusterDesc> = Vec::with_capacity(bins.len());

    for (seed_index, bin) in bins.iter().enumerate() {
        let seed = bin.bin_pos as i64;
        let mut within_tr = false;
        if let Some(tr_slice) = tr {
            if tr_index < tr_slice.len() {
                while tr_end < seed && tr_index + 1 < tr_slice.len() {
                    tr_index += 1;
                    let pair = tr_slice[tr_index];
                    tr_start = pair.0;
                    tr_end = pair.1;
                }
                if tr_start < seed && seed < tr_end {
                    within_tr = true;
                }
            }
        }

        let normal_count = (bin.normal_end - bin.start) as usize;
        if normal_count >= dev_min_leads_cluster {
            let n_start = active_normal.len() as u32;
            for idx in bin.start..bin.normal_end {
                active_normal.push(idx);
            }
            let n_end = active_normal.len() as u32;

            let l_start = active_long.len() as u32;
            if is_ins {
                for idx in bin.normal_end..bin.end {
                    active_long.push(idx);
                }
            }
            let l_end = active_long.len() as u32;

            let (mean_svlen, stdev_start) =
                compute_cluster_metrics(raw_leads, &active_normal, n_start, n_end);

            clusters.push(MergedClusterDesc {
                seed_index: seed_index as u32,
                start: seed,
                end: seed + cluster_binsize,
                seed,
                normal_start: n_start,
                normal_end: n_end,
                long_start: l_start,
                long_end: l_end,
                repeat: within_tr || cfg_repeat,
                hap_counts: [
                    bin.hap[0] as i64,
                    bin.hap[1] as i64,
                    bin.hap[2] as i64,
                    ref_hp0[seed_index],
                    ref_hp1[seed_index],
                    ref_hp2[seed_index],
                ],
                mean_svlen,
                stdev_start,
            });
        }
    }

    // Exact O(M) two-stack backtracking cluster merge matching cluster.py:310-356
    if clusters.len() > 1 {
        let mut left: Vec<MergedClusterDesc> = Vec::with_capacity(clusters.len());
        let mut right: Vec<MergedClusterDesc> = Vec::with_capacity(clusters.len() - 1);
        left.push(clusters[0]);
        for &c in clusters[1..].iter().rev() {
            right.push(c);
        }

        while let Some(&next_cluster) = right.last() {
            let curr = left.last_mut().unwrap();
            let inner_dist = (next_cluster.start - curr.end) as f64;
            let outer_dist = (next_cluster.end - curr.start) as f64;
            let min_stdev = if curr.stdev_start < next_cluster.stdev_start {
                curr.stdev_start
            } else {
                next_cluster.stdev_start
            };

            let mut merge = inner_dist <= min_stdev * cluster_r;
            if !merge && (cfg_repeat || curr.repeat || next_cluster.repeat) {
                let mut h_lim =
                    (curr.mean_svlen.abs() + next_cluster.mean_svlen.abs()) * cluster_repeat_h;
                if h_lim > cluster_repeat_h_max {
                    h_lim = cluster_repeat_h_max;
                }
                merge = outer_dist <= h_lim;
            }
            if !merge && is_bnd {
                merge = (next_cluster.start - curr.end) <= cluster_merge_bnd;
            }

            if merge {
                right.pop();
                debug_assert_eq!(curr.normal_end, next_cluster.normal_start);
                curr.normal_end = next_cluster.normal_end;
                if is_ins {
                    debug_assert_eq!(curr.long_end, next_cluster.long_start);
                    curr.long_end = next_cluster.long_end;
                }
                curr.end = next_cluster.end;
                curr.repeat = curr.repeat || next_cluster.repeat;
                let (m_svlen, sd_start) = compute_cluster_metrics(
                    raw_leads,
                    &active_normal,
                    curr.normal_start,
                    curr.normal_end,
                );
                curr.mean_svlen = m_svlen;
                curr.stdev_start = sd_start;

                let n_left = left.len();
                if n_left == 1 {
                    if let Some(nxt) = right.pop() {
                        left.push(nxt);
                    }
                } else if n_left >= 3 {
                    right.push(left.pop().unwrap());
                }
            } else {
                left.push(right.pop().unwrap());
            }
        }
        clusters = left;
    }

    let n_out = clusters.len();
    store.resolved_clusters[sv_idx] = clusters;
    store.active_normal[sv_idx] = active_normal;
    store.active_long[sv_idx] = active_long;
    n_out
}
