# `qiskit-pyo3-ffi`

This crate exposes Qiskit's raw [C API bindings](https://quantum.cloud.ibm.com/docs/en/api/qiskit-c) to Rust, accessed through the Python-space
`qiskit` package. This allows passing `qiskit` Python objects across the FFI. 
Unlike a pure systems library, this crate therefore requires the Python `qiskit` package to be installed.

## Usage

Add this to your `Cargo.toml`:

```toml
[dependencies]
qiskit-pyo3-ffi = "0.1"
```
and then
```rust
use qiskit_pyo3_ffi as ffi;
```

Notably, the converter functions to pass Qiskit objects across the C-Python boundary,
such as `qk_circuit_borrow_from_python` are available. These allow to interact with the Python objects
in Rust, or construct them in Rust and pass them back to Python.

## Versioning

> **Note:** The current Qiskit version of this package is v2.6.2.
> The defined functions are specified by the local Qiskit C API version, which can
> be queried by [`qk_api_version`](https://quantum.cloud.ibm.com/docs/en/api/qiskit-c/version#qk_api_version),
> see below for an example.

Minor versions of `qiskit-pyo3-ffi` are directly coupled to a minor version of [Qiskit](https://github.com/Qiskit/qiskit), for example,
`qiskit-pyo3-ffi v0.1` exposes the C API of `qiskit v2.6`. Patch releases are reserved for fixes in the individual packages.
Note that `qiskit-pyo3-ffi` does currently not automatically generate a new release for each Qiskit release and the latest version
might always be up to date. 
Further, only definitions can be definitions can be used that are available in the local `qiskit` package. 
It is undefined behavior to attempt and use definitions that are 
available in the `qiskit-pyo3-ffi` crate which do not exist in the local `qiskit` version.

## Examples 

For example:
```rust
use pyo3::intern;
use pyo3::prelude::*;  // to expose the functions to Python
use qiskit_pyo3_ffi as ffi;

#[pyfunction]
fn inspect_circuit(circuit: Bound<PyAny>) -> PyResult<()> {
    // Check the Qiskit version
    println!("Qiskit version: {:#x}", unsafe { ffi::qk_api_version() });

    // First, we obtain the inner CircuitData object, which corresponds to QkCircuit in C
    let py = circuit.py();
    let circuit_data = circuit.getattr(intern!(py, "_data"))?; 

    // SAFETY: The caller promises the input is a valid Qiskit QuantumCircuit, hence we can
    // extract the CircuitData and borrow it from Python
    let circuit_ptr = unsafe { ffi::qk_circuit_borrow_from_python(circuit_data.as_ptr()) };

    // Now we can call any C API function on circuit_ptr
    let num_qubits = unsafe { ffi::qk_circuit_num_qubits(circuit_ptr) };
    let num_clbits = unsafe { ffi::qk_circuit_num_clbits(circuit_ptr) };
    println!("Num qubits: {num_qubits} Num classical bits: {num_clbits}");
    Ok(())
}

#[pyfunction]
fn build_circuit<'py>(py: Python<'py>) -> Bound<'py, PyAny> {
    // Construct a Bell state and measure the second qubit
    let circuit = unsafe { ffi::qk_circuit_new(2, 1) };
    let q0 = vec![0];
    let q01 = vec![0, 1];
    unsafe { ffi::qk_circuit_gate(circuit, ffi::QkGate::H, q0.as_ptr(), std::ptr::null()) };
    unsafe { ffi::qk_circuit_gate(circuit, ffi::QkGate::CX, q01.as_ptr(), std::ptr::null()) };
    unsafe { ffi::qk_circuit_measure(circuit, 1, 0) };

    // Convert the QkCircuit to a Python QuantumCircuit, and return it as Bound<PyAny>
    let pyobj = unsafe { ffi::qk_circuit_to_python_full(circuit) };
    unsafe { Bound::from_owned_ptr(py, pyobj) }
}
```

The Qiskit module _must_ be imported for the internal vtables to be loaded and the function calls to be valid.
The [`qk_import`](https://quantum.cloud.ibm.com/docs/en/api/qiskit-c/config#qk_import) function ensures this and should be called during the module initialization:
```rust
#[pymodule]
mod pyext {
    use pyo3::prelude::*;
    use qiskit_pyo3_ffi as ffi;

    #[pymodule_init]
    fn init(m: &Bound<'_, PyModule>) -> PyResult<()> {
        ffi::qk_import(m.py())?;
        Ok(())
    }

    #[pymodule_export]
    use super::{inspect_circuit, build_circuit};
}
```

## Related projects

The following projects use `qiskit-pyo3-ffi` and may be helpful references:

* [`qiskit-fermions`](https://github.com/Qiskit/qiskit-fermions)
* [`bicycle-architecture-compiler`](https://github.com/qiskit-community/bicycle-architecture-compiler)
