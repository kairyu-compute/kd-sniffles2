//! PyO3 `cp311-abi3` Rust data plane for LagottoSV 0.2.0rc1.

mod bam_reader;
mod cigar_sa;
mod cluster_merge;
mod consensus;
mod coverage;
mod neon;
mod store;

use std::mem::size_of;

use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::bam_reader::prefilter_region_native;
use crate::cigar_sa::cigar_analyze_native;
use crate::cluster_merge::float_sqrt_of_frac_native;
use crate::consensus::novel_from_reads_native;
use crate::coverage::{scan_fasta_n_runs_native, PyRustCoverage};
use crate::store::{CompactLead, PyRustLeadStore, ReadMeta};

#[pyfunction]
fn have_neon() -> bool {
    neon::have_neon()
}

#[pyfunction]
fn cpu_target() -> &'static str {
    option_env!("LAGOTTOSV_RUST_CPU_TARGET").unwrap_or("generic")
}

#[pyfunction]
fn compact_lead_size() -> usize {
    size_of::<CompactLead>()
}

#[pyfunction]
fn read_meta_size() -> usize {
    size_of::<ReadMeta>()
}

#[pyfunction]
fn backend_metadata<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("codename", "Truffle Engine")?;
    d.set_item("engine", "rust-abi3")?;
    d.set_item("abi", "cp311-abi3")?;
    d.set_item("neon", neon::have_neon())?;
    d.set_item("cpu_target", cpu_target())?;
    d.set_item("compact_lead_bytes", size_of::<CompactLead>())?;
    d.set_item("read_meta_bytes", size_of::<ReadMeta>())?;
    d.set_item("crate_version", env!("CARGO_PKG_VERSION"))?;
    Ok(d)
}

#[pymodule]
fn _rust_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(have_neon, m)?)?;
    m.add_function(wrap_pyfunction!(cpu_target, m)?)?;
    m.add_function(wrap_pyfunction!(compact_lead_size, m)?)?;
    m.add_function(wrap_pyfunction!(read_meta_size, m)?)?;
    m.add_function(wrap_pyfunction!(backend_metadata, m)?)?;
    m.add_function(wrap_pyfunction!(cigar_analyze_native, m)?)?;
    m.add_function(wrap_pyfunction!(novel_from_reads_native, m)?)?;
    m.add_function(wrap_pyfunction!(float_sqrt_of_frac_native, m)?)?;
    m.add_function(wrap_pyfunction!(scan_fasta_n_runs_native, m)?)?;
    m.add_function(wrap_pyfunction!(prefilter_region_native, m)?)?;
    m.add_class::<PyRustCoverage>()?;
    m.add_class::<PyRustLeadStore>()?;
    Ok(())
}
