// This code is part of Qiskit Rust bindings.
//
// (C) Copyright IBM 2025
//
// This code is licensed under the Apache License, Version 2.0. You may
// obtain a copy of this license in the LICENSE.txt file in the root directory
// of this source tree or at http://www.apache.org/licenses/LICENSE-2.0.
//
// Any modifications or derivative works of this code must retain this
// copyright notice, and modified files need to carry a notice indicating
// that they have been altered from the originals.

use std::ffi::CStr;

use qiskit_sys::{QkParam, qk_circuit_gate};

use crate::{QiskitError, check_exit_code};

use super::registers::{ClassicalRegister, QuantumRegister};

/// The core representation of a quantum circuit.
///
/// Gate methods check their arguments before calling into libqiskit: every
/// qubit index must be in `0..num_qubits()` and must not repeat within one
/// gate. Bad arguments come back as [`QiskitError::QubitOutOfRange`] or
/// [`QiskitError::DuplicateQubit`]. Multi-qubit gates take qubits in the same
/// order as the C API, e.g. `cx(control, target)`.
pub struct QuantumCircuit {
    circuit: *mut qiskit_sys::QkCircuit,
}

impl QuantumCircuit {
    /// Create a new quantum circuit.
    ///
    /// # Panics
    ///
    /// Panics if libqiskit fails to allocate memory for the circuit.
    ///
    /// # Example
    ///
    /// Create a quantum circuit with 10 qubits and 10 classical bits:
    ///
    /// ```
    /// use qiskit_rs::circuit::QuantumCircuit;
    ///
    /// let qc = QuantumCircuit::new(10, 10);
    /// ```
    pub fn new(num_qubits: u32, num_clbits: u32) -> QuantumCircuit {
        let circuit: *mut qiskit_sys::QkCircuit =
            unsafe { qiskit_sys::qk_circuit_new(num_qubits, num_clbits) };
        assert!(
            !circuit.is_null(),
            "libqiskit failed to allocate memory for a QuantumCircuit"
        );
        QuantumCircuit { circuit }
    }

    /// Return the number of qubits in a QuantumCircuit.
    ///
    /// # Example
    ///
    /// ```
    /// use qiskit_rs::circuit::QuantumCircuit;
    ///
    /// let qc = QuantumCircuit::new(10, 10);
    /// let n = qc.num_qubits();
    /// ```
    pub fn num_qubits(&self) -> u32 {
        unsafe { qiskit_sys::qk_circuit_num_qubits(self.circuit) }
    }

    /// Return the number of classical bits in a QuantumCircuit.
    ///
    /// # Example
    ///
    /// ```
    /// use qiskit_rs::circuit::QuantumCircuit;
    ///
    /// let qc = QuantumCircuit::new(10, 10);
    /// let n = qc.num_clbits();
    /// ```
    pub fn num_clbits(&self) -> u32 {
        unsafe { qiskit_sys::qk_circuit_num_clbits(self.circuit) }
    }

    /// Check that every qubit index is a qubit of this circuit and that no
    /// index appears twice.
    fn check_qubits(&self, qubits: &[u32]) -> Result<(), QiskitError> {
        let num_qubits = self.num_qubits();
        for (position, &qubit) in qubits.iter().enumerate() {
            if qubit >= num_qubits {
                return Err(QiskitError::QubitOutOfRange { qubit, num_qubits });
            }
            if qubits[..position].contains(&qubit) {
                return Err(QiskitError::DuplicateQubit { qubit });
            }
        }
        Ok(())
    }

    /// Apply a [QkGate] to the circuit.
    ///
    /// # Safety
    ///
    /// The caller must ensure that the correct number of parameters is passed
    /// for the [QkGate] used. Qubit indices are validated by this function.
    unsafe fn gate(
        &mut self,
        gate: qiskit_sys::QkGate,
        qubits: &[u32],
        params: &[f64],
    ) -> Result<(), QiskitError> {
        self.check_qubits(qubits)?;
        let params_ptr = if params.is_empty() {
            std::ptr::null()
        } else {
            params.as_ptr()
        };
        let code = unsafe { qk_circuit_gate(self.circuit, gate, qubits.as_ptr(), params_ptr) };
        check_exit_code(code)
    }

    /// Apply a double-CNOT gate.
    pub fn dcx(&mut self, qubit1: u32, qubit2: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_DCX, &[qubit1, qubit2], &[]) }
    }

    /// Apply an echoed cross-resonance gate.
    pub fn ecr(&mut self, qubit1: u32, qubit2: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_ECR, &[qubit1, qubit2], &[]) }
    }

    /// Apply a Hadamard gate.
    pub fn h(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_H, &[qubit], &[]) }
    }

    /// Apply an Identity gate.
    pub fn id(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_I, &[qubit], &[]) }
    }

    /// Apply an iSWAP gate.
    pub fn iswap(&mut self, qubit1: u32, qubit2: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_ISwap, &[qubit1, qubit2], &[]) }
    }

    /// Apply a Phase gate, a single-qubit rotation about the Z axis.
    pub fn p(&mut self, theta: f64, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_Phase, &[qubit], &[theta]) }
    }

    /// Apply an RGate.
    pub fn r(&mut self, theta: f64, phi: f64, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_R, &[qubit], &[theta, phi]) }
    }

    /// Apply a simplified 3-controlled Toffoli gate.
    pub fn rcccx(
        &mut self,
        control_qubit1: u32,
        control_qubit2: u32,
        control_qubit3: u32,
        target_qubit: u32,
    ) -> Result<(), QiskitError> {
        unsafe {
            self.gate(
                qiskit_sys::QkGate_QkGate_RC3X,
                &[control_qubit1, control_qubit2, control_qubit3, target_qubit],
                &[],
            )
        }
    }

    /// Apply a simplified Toffoli gate.
    ///
    /// # Arguments
    ///
    /// * `control_qubit1`: First control qubit
    /// * `control_qubit2`: Second control qubit
    /// * `target_qubit`: Qubit to apply the gate to
    ///
    /// # Example
    ///
    /// ```
    /// use qiskit_rs::circuit::QuantumCircuit;
    /// use std::f64::consts::PI;
    ///
    /// let mut qc = QuantumCircuit::new(3, 3);
    /// qc.rccx(0, 1, 2).unwrap();
    /// ```
    pub fn rccx(
        &mut self,
        control_qubit1: u32,
        control_qubit2: u32,
        target_qubit: u32,
    ) -> Result<(), QiskitError> {
        unsafe {
            self.gate(
                qiskit_sys::QkGate_QkGate_RCCX,
                &[control_qubit1, control_qubit2, target_qubit],
                &[],
            )
        }
    }

    /// Apply a single-qubit rotation about the X axis.
    ///
    /// # Arguments
    ///
    /// * `theta`: Rotation angle
    /// * `qubit`: Qubit to apply the gate to
    ///
    /// # Example
    ///
    /// ```
    /// use qiskit_rs::circuit::QuantumCircuit;
    /// use std::f64::consts::PI;
    ///
    /// let mut qc = QuantumCircuit::new(1, 1);
    /// qc.rx(PI / 2.0, 0).unwrap();
    /// ```
    pub fn rx(&mut self, theta: f64, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_RX, &[qubit], &[theta]) }
    }

    /// Apply a 2-qubit rotation about XX.
    ///
    /// # Arguments
    ///
    /// * `theta`: Rotation angle
    /// * `qubit1`: First qubit to apply the gate to
    /// * `qubit2`: Second qubit to apply the gate to
    ///
    /// # Example
    ///
    /// ```
    /// use qiskit_rs::circuit::QuantumCircuit;
    /// use std::f64::consts::PI;
    ///
    /// let mut qc = QuantumCircuit::new(2, 2);
    /// qc.rxx(PI / 2.0, 0, 1).unwrap();
    /// ```
    pub fn rxx(&mut self, theta: f64, qubit1: u32, qubit2: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_RXX, &[qubit1, qubit2], &[theta]) }
    }

    /// Apply a single-qubit rotation about the Y axis.
    pub fn ry(&mut self, theta: f64, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_RY, &[qubit], &[theta]) }
    }

    /// Apply a 2-qubit rotation about YY.
    pub fn ryy(&mut self, theta: f64, qubit1: u32, qubit2: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_RYY, &[qubit1, qubit2], &[theta]) }
    }

    /// Apply a single-qubit rotation about the Z axis.
    pub fn rz(&mut self, phi: f64, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_RZ, &[qubit], &[phi]) }
    }

    /// Apply a 2-qubit rotation about ZX.
    pub fn rzx(&mut self, theta: f64, qubit1: u32, qubit2: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_RZX, &[qubit1, qubit2], &[theta]) }
    }

    /// Apply a 2-qubit rotation about ZZ.
    pub fn rzz(&mut self, theta: f64, qubit1: u32, qubit2: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_RZZ, &[qubit1, qubit2], &[theta]) }
    }

    /// Apply a single qubit S gate.
    pub fn s(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_S, &[qubit], &[]) }
    }

    /// Apply a single qubit S-adjoint gate.
    pub fn sdg(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_Sdg, &[qubit], &[]) }
    }

    /// Apply a single-qubit Sqrt(X) gate.
    pub fn sx(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_SX, &[qubit], &[]) }
    }

    /// Apply an inverse single-qubit Sqrt(X) gate.
    pub fn sxdg(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_SXdg, &[qubit], &[]) }
    }

    /// Apply a single qubit T gate.
    pub fn t(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_T, &[qubit], &[]) }
    }

    /// Apply a single qubit T-adjoint gate.
    pub fn tdg(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_Tdg, &[qubit], &[]) }
    }

    /// Apply a generic single-qubit rotation.
    pub fn u(&mut self, theta: f64, phi: f64, lam: f64, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_U, &[qubit], &[theta, phi, lam]) }
    }

    /// Apply a single-qubit Pauli-X gate.
    pub fn x(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_X, &[qubit], &[]) }
    }

    /// Apply a single-qubit Pauli-Y gate.
    pub fn y(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_Y, &[qubit], &[]) }
    }

    /// Apply a single-qubit Pauli-Z gate.
    pub fn z(&mut self, qubit: u32) -> Result<(), QiskitError> {
        unsafe { self.gate(qiskit_sys::QkGate_QkGate_Z, &[qubit], &[]) }
    }

    /// Apply a controlled-X gate.
    pub fn cx(&mut self, control_qubit: u32, target_qubit: u32) -> Result<(), QiskitError> {
        unsafe {
            self.gate(
                qiskit_sys::QkGate_QkGate_CX,
                &[control_qubit, target_qubit],
                &[],
            )
        }
    }

    /// Measure a qubit in the Z basis into a classical bit.
    ///
    /// # Errors
    ///
    /// Returns an error if `qubit` is not a qubit of the circuit or if `clbit`
    /// is not a classical bit of the circuit.
    pub fn measure(&mut self, qubit: u32, clbit: u32) -> Result<(), QiskitError> {
        self.check_qubits(&[qubit])?;
        let num_clbits = self.num_clbits();
        if clbit >= num_clbits {
            return Err(QiskitError::ClbitOutOfRange { clbit, num_clbits });
        }
        let code = unsafe { qiskit_sys::qk_circuit_measure(self.circuit, qubit, clbit) };
        check_exit_code(code)
    }

    /// Add a quantum register to the circuit.
    ///
    /// The circuit keeps its own copy of the register; the caller retains
    /// ownership of `register`.
    ///
    /// This is a no-op if the register name is already used in the circuit or
    /// if adding the register would exceed the maximum number of qubits
    /// supported by libqiskit. The Qiskit C API does not report these
    /// conditions.
    pub fn add_quantum_register(&mut self, register: &QuantumRegister) {
        unsafe { qiskit_sys::qk_circuit_add_quantum_register(self.circuit, register.register) };
    }

    /// Add a classical register to the circuit.
    ///
    /// The circuit keeps its own copy of the register; the caller retains
    /// ownership of `register`.
    ///
    /// This is a no-op if the register name is already used in the circuit or
    /// if adding the register would exceed the maximum number of classical
    /// bits supported by libqiskit. The Qiskit C API does not report these
    /// conditions.
    pub fn add_classical_register(&mut self, register: &ClassicalRegister) {
        unsafe { qiskit_sys::qk_circuit_add_classical_register(self.circuit, register.register) };
    }

    /// Create a deep copy of the circuit.
    pub fn copy(&self) -> QuantumCircuit {
        QuantumCircuit {
            circuit: unsafe { qiskit_sys::qk_circuit_copy(self.circuit) },
        }
    }

    /// Return the number of instructions in the circuit.
    pub fn num_instructions(&self) -> usize {
        unsafe { qiskit_sys::qk_circuit_num_instructions(self.circuit) }
    }

    /// Return an iterator of all the instructions in the circuit.
    pub fn instructions(&self) -> impl ExactSizeIterator<Item = CircuitInstruction<'_>> + '_ {
        let num_inst = self.num_instructions();
        CircuitInstructions {
            len: num_inst,
            circuit: self,
            index: 0,
        }
    }
}

impl Clone for QuantumCircuit {
    fn clone(&self) -> Self {
        self.copy()
    }
}

impl Drop for QuantumCircuit {
    fn drop(&mut self) {
        unsafe { qiskit_sys::qk_circuit_free(self.circuit) };
    }
}

/// A view of an instruction in a [`QuantumCircuit`]
///
/// This struct contains references to all the standard data
/// about an instruction in the circuit.
#[derive(Debug)]
pub struct CircuitInstruction<'a> {
    /// The name of the operation for the instruction
    pub name: &'a str,
    /// The qubits the instruction acts upon
    pub qubits: &'a [u32],
    /// The clbits the instruction acts upon
    pub clbits: &'a [u32],
    /// The parameters for the instruction
    // TODO: Use proper rust native QkParam alternative
    pub params: &'a [*mut QkParam],
    inst: qiskit_sys::QkCircuitInstruction,
}

impl<'a> Drop for CircuitInstruction<'a> {
    fn drop(&mut self) {
        unsafe {
            qiskit_sys::qk_circuit_instruction_clear(&mut self.inst);
        }
    }
}

/// A list of circuit instructions for a QuantumCircuit
pub struct CircuitInstructions<'a> {
    len: usize,
    index: usize,
    circuit: &'a QuantumCircuit,
}

impl<'a> ExactSizeIterator for CircuitInstructions<'a> {
    fn len(&self) -> usize {
        self.len - self.index
    }
}

impl<'a> Iterator for CircuitInstructions<'a> {
    type Item = CircuitInstruction<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.index >= self.len {
            return None;
        }
        let out = unsafe {
            let mut inst = qiskit_sys::QkCircuitInstruction {
                name: std::ptr::null_mut(),
                qubits: std::ptr::null_mut(),
                clbits: std::ptr::null_mut(),
                params: std::ptr::null_mut(),
                num_qubits: u32::MAX,
                num_clbits: u32::MAX,
                num_params: u32::MAX,
            };

            qiskit_sys::qk_circuit_get_instruction(self.circuit.circuit, self.index, &mut inst);
            let qubits = std::slice::from_raw_parts(inst.qubits, inst.num_qubits as usize);
            let clbits = std::slice::from_raw_parts(inst.clbits, inst.num_clbits as usize);
            let params = std::slice::from_raw_parts(inst.params, inst.num_params as usize);
            let name = CStr::from_ptr(inst.name).to_str().unwrap();
            Some(CircuitInstruction {
                name,
                qubits,
                clbits,
                params,
                inst,
            })
        };
        self.index += 1;
        out
    }
}
