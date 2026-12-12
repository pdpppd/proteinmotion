//! ProteinMotion's GPU renderer. No Blender, window or temporary files.
mod geometry;
mod gpu;
use pyo3::prelude::*;

#[pymodule]
fn _trace(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(gpu::probe, m)?)?;
    m.add_class::<geometry::Frame>()?;
    m.add_class::<gpu::Engine>()?;
    Ok(())
}
