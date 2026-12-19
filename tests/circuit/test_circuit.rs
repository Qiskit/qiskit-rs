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

use std::f64::consts::FRAC_PI_2;

use qiskit_rs::{QiskitError, QuantumCircuit};
use qiskit_sys::qk_param_as_real;

type SingleQubitGate = fn(&mut QuantumCircuit, u32) -> Result<(), QiskitError>;
type TwoQubitGate = fn(&mut QuantumCircuit, u32, u32) -> Result<(), QiskitError>;
type SingleParamGate = fn(&mut QuantumCircuit, f64, u32) -> Result<(), QiskitError>;
type TwoQubitParamGate = fn(&mut QuantumCircuit, f64, u32, u32) -> Result<(), QiskitError>;

const SINGLE_QUBIT_GATES: &[SingleQubitGate] = &[
    QuantumCircuit::id,
    QuantumCircuit::x,
    QuantumCircuit::y,
    QuantumCircuit::z,
    QuantumCircuit::h,
    QuantumCircuit::s,
    QuantumCircuit::sx,
    QuantumCircuit::sdg,
    QuantumCircuit::sxdg,
    QuantumCircuit::t,
    QuantumCircuit::tdg,
];

const TWO_QUBIT_GATES: &[TwoQubitGate] = &[
    QuantumCircuit::dcx,
    QuantumCircuit::ecr,
    QuantumCircuit::iswap,
    QuantumCircuit::cx,
];

const SINGLE_PARAM_GATES: &[SingleParamGate] = &[
    QuantumCircuit::p,
    QuantumCircuit::rx,
    QuantumCircuit::ry,
    QuantumCircuit::rz,
];

const TWO_QUBIT_PARAM_GATES: &[TwoQubitParamGate] = &[
    QuantumCircuit::rxx,
    QuantumCircuit::ryy,
    QuantumCircuit::rzz,
    QuantumCircuit::rzx,
];

#[test]
fn test_ghz() {
    let num_qubits = 10;
    let mut qc = QuantumCircuit::new(num_qubits, num_qubits);
    qc.h(0).unwrap();
    for i in 0..(num_qubits - 1) {
        qc.cx(i, i + 1).unwrap();
    }
    for i in 0..num_qubits {
        qc.measure(i, i).unwrap();
    }
    assert_eq!(qc.num_qubits(), num_qubits);
    assert_eq!(qc.num_clbits(), num_qubits);
}

#[test]
fn test_circuit_instructions() {
    let mut qc = QuantumCircuit::new(100, 100);
    qc.rz(FRAC_PI_2, 0).unwrap();
    qc.sx(0).unwrap();
    qc.rz(FRAC_PI_2, 0).unwrap();
    for target in 1..100u32 {
        qc.cx(0, target).unwrap();
        qc.measure(target, target).unwrap();
    }
    let res = qc.instructions();
    let mut target: u32 = 1;
    for (idx, inst) in res.enumerate() {
        if idx == 0 || idx == 2 {
            assert_eq!(inst.name, "rz");
            assert_eq!(&[0,], inst.qubits);
            assert_eq!(inst.clbits, &[]);
            // TODO: Use a proper QkParam rust alternative.
            assert_eq!(
                &[FRAC_PI_2,],
                &[unsafe { qk_param_as_real(inst.params[0]) }]
            );
        } else if idx == 1 {
            assert_eq!(inst.name, "sx");
            assert_eq!(&[0,], inst.qubits);
            assert_eq!(inst.clbits, &[]);
            assert_eq!(inst.params, &[]);
        } else {
            let expected_name = if (idx - 3) % 2 == 0 { "cx" } else { "measure" };
            assert_eq!(expected_name, inst.name);
            assert_eq!(inst.params, &[]);
            if expected_name == "measure" {
                assert_eq!(inst.qubits, &[target]);
                assert_eq!(inst.clbits, &[target]);
                target += 1;
            } else {
                assert_eq!(inst.qubits, &[0, target]);
                assert_eq!(inst.clbits, &[]);
            }
        }
    }
}

#[test]
fn gates_reject_qubits_outside_an_empty_circuit() {
    let expected = Err(QiskitError::QubitOutOfRange {
        qubit: 0,
        num_qubits: 0,
    });
    let mut qc = QuantumCircuit::new(0, 0);
    for gate in SINGLE_QUBIT_GATES {
        assert_eq!(gate(&mut qc, 0), expected);
    }
    for gate in TWO_QUBIT_GATES {
        assert_eq!(gate(&mut qc, 0, 1), expected);
    }
    for gate in SINGLE_PARAM_GATES {
        assert_eq!(gate(&mut qc, 1.0, 0), expected);
    }
    for gate in TWO_QUBIT_PARAM_GATES {
        assert_eq!(gate(&mut qc, 1.0, 0, 1), expected);
    }
    assert_eq!(qc.u(1.0, 1.0, 1.0, 0), expected);
    assert_eq!(qc.r(1.0, 1.0, 0), expected);
    assert_eq!(qc.rccx(0, 1, 2), expected);
    assert_eq!(qc.rcccx(0, 1, 2, 3), expected);
}

#[test]
fn single_qubit_gates_need_one_qubit() {
    let mut qc = QuantumCircuit::new(1, 1);
    for gate in SINGLE_QUBIT_GATES {
        assert_eq!(gate(&mut qc, 0), Ok(()));
    }
    for gate in SINGLE_PARAM_GATES {
        assert_eq!(gate(&mut qc, 1.0, 0), Ok(()));
    }
    assert_eq!(qc.u(1.0, 1.0, 1.0, 0), Ok(()));
    assert_eq!(qc.r(1.0, 1.0, 0), Ok(()));
}

#[test]
fn two_qubit_gates_need_two_qubits() {
    let mut qc = QuantumCircuit::new(1, 1);
    let expected = Err(QiskitError::QubitOutOfRange {
        qubit: 1,
        num_qubits: 1,
    });
    for gate in TWO_QUBIT_GATES {
        assert_eq!(gate(&mut qc, 0, 1), expected);
    }
    for gate in TWO_QUBIT_PARAM_GATES {
        assert_eq!(gate(&mut qc, 1.0, 0, 1), expected);
    }

    let mut qc = QuantumCircuit::new(2, 2);
    for gate in TWO_QUBIT_GATES {
        assert_eq!(gate(&mut qc, 0, 1), Ok(()));
    }
    for gate in TWO_QUBIT_PARAM_GATES {
        assert_eq!(gate(&mut qc, 1.0, 0, 1), Ok(()));
    }
}

#[test]
fn rccx_and_rcccx_need_enough_qubits() {
    let mut qc = QuantumCircuit::new(2, 2);
    assert_eq!(
        qc.rccx(0, 1, 2),
        Err(QiskitError::QubitOutOfRange {
            qubit: 2,
            num_qubits: 2
        })
    );
    assert_eq!(
        qc.rcccx(0, 1, 2, 3),
        Err(QiskitError::QubitOutOfRange {
            qubit: 2,
            num_qubits: 2
        })
    );

    let mut qc = QuantumCircuit::new(3, 3);
    assert_eq!(qc.rccx(0, 1, 2), Ok(()));
    assert_eq!(
        qc.rcccx(0, 1, 2, 3),
        Err(QiskitError::QubitOutOfRange {
            qubit: 3,
            num_qubits: 3
        })
    );

    let mut qc = QuantumCircuit::new(4, 4);
    assert_eq!(qc.rcccx(0, 1, 2, 3), Ok(()));
}

#[test]
fn gates_reject_absurd_qubit_indices() {
    let expected = Err(QiskitError::QubitOutOfRange {
        qubit: u32::MAX,
        num_qubits: 5,
    });
    let mut qc = QuantumCircuit::new(5, 0);
    for gate in SINGLE_QUBIT_GATES {
        assert_eq!(gate(&mut qc, u32::MAX), expected);
    }
    for gate in TWO_QUBIT_GATES {
        assert_eq!(gate(&mut qc, u32::MAX, 1), expected);
    }
    for gate in SINGLE_PARAM_GATES {
        assert_eq!(gate(&mut qc, 1.0, u32::MAX), expected);
    }
    for gate in TWO_QUBIT_PARAM_GATES {
        assert_eq!(gate(&mut qc, 1.0, u32::MAX, 1), expected);
    }
    assert_eq!(qc.u(1.0, 1.0, 1.0, u32::MAX), expected);
    assert_eq!(qc.r(1.0, 1.0, u32::MAX), expected);
    assert_eq!(qc.rccx(u32::MAX, 1, 2), expected);
    assert_eq!(qc.rcccx(u32::MAX, 1, 2, 3), expected);
}

#[test]
fn duplicate_qubits_are_rejected() {
    let mut qc = QuantumCircuit::new(2, 0);
    assert_eq!(qc.cx(1, 1), Err(QiskitError::DuplicateQubit { qubit: 1 }));
    assert_eq!(qc.rccx(0, 0, 1), Err(QiskitError::DuplicateQubit { qubit: 0 }));
}

#[test]
fn measure_validates_indices() {
    let mut qc = QuantumCircuit::new(1, 1);
    assert_eq!(
        qc.measure(1, 0),
        Err(QiskitError::QubitOutOfRange {
            qubit: 1,
            num_qubits: 1
        })
    );
    assert_eq!(
        qc.measure(0, 1),
        Err(QiskitError::ClbitOutOfRange {
            clbit: 1,
            num_clbits: 1
        })
    );
    assert_eq!(qc.measure(0, 0), Ok(()));
}

#[test]
fn error_is_human_readable() {
    let err = QiskitError::QubitOutOfRange {
        qubit: 3,
        num_qubits: 2,
    };
    assert_eq!(
        err.to_string(),
        "qubit index 3 is out of range for a circuit with 2 qubit(s)"
    );
}

#[test]
fn circuit_is_cloneable() {
    let mut qc = QuantumCircuit::new(2, 2);
    qc.h(0).unwrap();
    qc.cx(0, 1).unwrap();
    let copy = qc.clone();
    assert_eq!(copy.num_qubits(), 2);
    assert_eq!(copy.num_instructions(), 2);
}
