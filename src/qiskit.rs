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

use thiserror::Error;

/// Errors from qiskit-rs and the Qiskit C API.
///
/// Some variants are raised by qiskit-rs itself before calling into libqiskit
/// (e.g. [`QubitOutOfRange`](QiskitError::QubitOutOfRange)); the rest come from
/// C API exit codes. Exit codes this version doesn't know about are kept in
/// [`Unknown`](QiskitError::Unknown) rather than panicking.
///
/// Marked `#[non_exhaustive]` because the C API keeps growing: add a wildcard
/// arm when matching.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[non_exhaustive]
pub enum QiskitError {
    // ------------------------------------------------------------------
    // Errors detected by qiskit-rs before calling into libqiskit.
    // ------------------------------------------------------------------
    /// A qubit index is not a qubit of the circuit.
    #[error("qubit index {qubit} is out of range for a circuit with {num_qubits} qubit(s)")]
    QubitOutOfRange {
        /// The invalid qubit index.
        qubit: u32,
        /// The number of qubits in the circuit.
        num_qubits: u32,
    },

    /// A classical bit index is not a classical bit of the circuit.
    #[error(
        "classical bit index {clbit} is out of range for a circuit with {num_clbits} classical bit(s)"
    )]
    ClbitOutOfRange {
        /// The invalid classical bit index.
        clbit: u32,
        /// The number of classical bits in the circuit.
        num_clbits: u32,
    },

    /// The same qubit index was passed more than once to a gate that requires
    /// distinct qubits.
    #[error("qubit index {qubit} is used more than once, but this gate requires distinct qubits")]
    DuplicateQubit {
        /// The repeated qubit index.
        qubit: u32,
    },

    // ------------------------------------------------------------------
    // Errors reported by the Qiskit C API.
    // ------------------------------------------------------------------
    /// Invalid argument passed to libqiskit.
    #[error("invalid argument passed to libqiskit")]
    InvalidInput,

    /// libqiskit unexpectedly returned a null pointer.
    #[error("libqiskit unexpectedly returned a null pointer")]
    NullPointer,

    /// libqiskit received a misaligned pointer.
    #[error("libqiskit received a misaligned pointer")]
    Alignment,

    /// An index was out of bounds.
    #[error("libqiskit reported an index out of bounds")]
    Index,

    /// A duplicate index was reported.
    #[error("libqiskit reported a duplicate index")]
    DuplicateIndex,

    /// An invalid operation kind was reported.
    #[error("libqiskit reported an invalid operation kind")]
    InvalidOperationKind,

    /// An arithmetic operation failed.
    #[error("libqiskit reported an arithmetic error")]
    Arithmetic,

    /// The number of qubits does not match the operation.
    #[error("the number of qubits does not match the operation")]
    MismatchedQubits,

    /// The provided matrix is not unitary.
    #[error("the provided matrix is not unitary")]
    ExpectedUnitary,

    /// A target related error was reported.
    #[error("libqiskit reported a target error")]
    Target,

    /// The instruction already exists in the target.
    #[error("the instruction already exists in the target")]
    TargetInstAlreadyExists,

    /// Target properties were added with incorrect qargs.
    #[error("target properties were added with incorrect qargs")]
    TargetQargMismatch,

    /// The target was queried with non-existent qargs.
    #[error("the target was queried with non-existent qargs")]
    TargetInvalidQargsKey,

    /// The target was queried for an operation that does not exist.
    #[error("the target was queried for an operation that does not exist")]
    TargetInvalidInstKey,

    /// Transpilation failed.
    #[error("transpilation failed")]
    Transpiler,

    /// Incompatible types were used together.
    #[error("incompatible types")]
    IncompatibleTypes,

    /// A type cast failed.
    #[error("type casting failed")]
    Casting,

    /// A DAG operation failed.
    #[error("libqiskit reported a DAG error")]
    Dag,

    /// The DAGs have mismatching qubit or clbit counts during compose.
    #[error("composed DAGs have mismatching qubit or clbit counts")]
    DagComposeMismatch,

    /// One or more bit indices were not found during compose.
    #[error("one or more bit indices were not found while composing DAGs")]
    DagComposeMissingBit,

    /// A parameter related error was reported.
    #[error("libqiskit reported a parameter error")]
    Parameter,

    /// A parameter name conflicts with an existing one.
    #[error("a parameter name conflicts with an existing one")]
    ParameterNameConflict,

    /// QPY serialization, deserialization, or file I/O failed.
    #[error("QPY serialization, deserialization, or file I/O failed")]
    Qpy,

    /// A circuit operation failed.
    #[error("libqiskit reported a circuit error")]
    Circuit,

    /// An incorrect delay unit was added to the circuit.
    #[error("an incorrect delay unit was added; use the specialized function for the delay unit")]
    IncorrectDelayUnit,

    /// A custom operation failed.
    #[error("libqiskit reported a custom operation error")]
    CustomOperation,

    /// A custom operation vtable slot was registered more than once.
    #[error("a custom operation vtable slot was registered more than once")]
    CustomOperationRepeatedSlot,

    /// libqiskit returned an exit code that this version of `qiskit-rs` does not
    /// know about.
    ///
    /// This usually means that `qiskit-sys` was built against a different
    /// version of libqiskit than the one loaded at runtime.
    #[error(
        "libqiskit returned an unrecognized exit code {code}; \
         qiskit-sys may be out of sync with the installed libqiskit"
    )]
    Unknown {
        /// The raw exit code returned by the C API.
        code: u32,
    },
}

/// Turns a raw exit code from the Qiskit C API into a [`Result`].
///
/// `0` is success. Known error codes map to their variant, and anything else
/// comes back as [`QiskitError::Unknown`] with the original code, so a
/// libqiskit/qiskit-sys version mismatch can never panic here.
///
/// # Examples
///
/// ```
/// use qiskit_rs::{QiskitError, check_exit_code};
///
/// // QkExitCode_Success
/// assert_eq!(check_exit_code(0), Ok(()));
///
/// // An arbitrary code is preserved rather than causing a panic.
/// assert_eq!(
///     check_exit_code(4242),
///     Err(QiskitError::Unknown { code: 4242 })
/// );
/// ```
pub fn check_exit_code(code: qiskit_sys::QkExitCode) -> Result<(), QiskitError> {
    match code {
        qiskit_sys::QkExitCode_QkExitCode_Success => Ok(()),
        qiskit_sys::QkExitCode_QkExitCode_CInputError => Err(QiskitError::InvalidInput),
        qiskit_sys::QkExitCode_QkExitCode_NullPointerError => Err(QiskitError::NullPointer),
        qiskit_sys::QkExitCode_QkExitCode_AlignmentError => Err(QiskitError::Alignment),
        qiskit_sys::QkExitCode_QkExitCode_IndexError => Err(QiskitError::Index),
        qiskit_sys::QkExitCode_QkExitCode_DuplicateIndexError => Err(QiskitError::DuplicateIndex),
        qiskit_sys::QkExitCode_QkExitCode_InvalidOperationKind => {
            Err(QiskitError::InvalidOperationKind)
        }
        qiskit_sys::QkExitCode_QkExitCode_ArithmeticError => Err(QiskitError::Arithmetic),
        qiskit_sys::QkExitCode_QkExitCode_MismatchedQubits => Err(QiskitError::MismatchedQubits),
        qiskit_sys::QkExitCode_QkExitCode_ExpectedUnitary => Err(QiskitError::ExpectedUnitary),
        qiskit_sys::QkExitCode_QkExitCode_TargetError => Err(QiskitError::Target),
        qiskit_sys::QkExitCode_QkExitCode_TargetInstAlreadyExists => {
            Err(QiskitError::TargetInstAlreadyExists)
        }
        qiskit_sys::QkExitCode_QkExitCode_TargetQargMismatch => {
            Err(QiskitError::TargetQargMismatch)
        }
        qiskit_sys::QkExitCode_QkExitCode_TargetInvalidQargsKey => {
            Err(QiskitError::TargetInvalidQargsKey)
        }
        qiskit_sys::QkExitCode_QkExitCode_TargetInvalidInstKey => {
            Err(QiskitError::TargetInvalidInstKey)
        }
        qiskit_sys::QkExitCode_QkExitCode_TranspilerError => Err(QiskitError::Transpiler),
        qiskit_sys::QkExitCode_QkExitCode_IncompatibleTypes => Err(QiskitError::IncompatibleTypes),
        qiskit_sys::QkExitCode_QkExitCode_CastingError => Err(QiskitError::Casting),
        qiskit_sys::QkExitCode_QkExitCode_DagError => Err(QiskitError::Dag),
        qiskit_sys::QkExitCode_QkExitCode_DagComposeMismatch => {
            Err(QiskitError::DagComposeMismatch)
        }
        qiskit_sys::QkExitCode_QkExitCode_DagComposeMissingBit => {
            Err(QiskitError::DagComposeMissingBit)
        }
        qiskit_sys::QkExitCode_QkExitCode_ParameterError => Err(QiskitError::Parameter),
        qiskit_sys::QkExitCode_QkExitCode_ParameterNameConflict => {
            Err(QiskitError::ParameterNameConflict)
        }
        qiskit_sys::QkExitCode_QkExitCode_QpyError => Err(QiskitError::Qpy),
        qiskit_sys::QkExitCode_QkExitCode_CircuitError => Err(QiskitError::Circuit),
        qiskit_sys::QkExitCode_QkExitCode_IncorrectDelayUnit => {
            Err(QiskitError::IncorrectDelayUnit)
        }
        qiskit_sys::QkExitCode_QkExitCode_CustomOperation => Err(QiskitError::CustomOperation),
        qiskit_sys::QkExitCode_QkExitCode_CustomOperationRepeatedSlot => {
            Err(QiskitError::CustomOperationRepeatedSlot)
        }
        other => Err(QiskitError::Unknown { code: other }),
    }
}

/// A complex, double-precision number representation.
pub type Complex64 = qiskit_sys::QkComplex64;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn success_code_is_not_an_error() {
        assert_eq!(
            check_exit_code(qiskit_sys::QkExitCode_QkExitCode_Success),
            Ok(())
        );
    }

    #[test]
    fn known_codes_map_to_typed_errors() {
        let cases = [
            (
                qiskit_sys::QkExitCode_QkExitCode_CInputError,
                QiskitError::InvalidInput,
            ),
            (
                qiskit_sys::QkExitCode_QkExitCode_NullPointerError,
                QiskitError::NullPointer,
            ),
            (
                qiskit_sys::QkExitCode_QkExitCode_AlignmentError,
                QiskitError::Alignment,
            ),
            (
                qiskit_sys::QkExitCode_QkExitCode_IndexError,
                QiskitError::Index,
            ),
            (
                qiskit_sys::QkExitCode_QkExitCode_DuplicateIndexError,
                QiskitError::DuplicateIndex,
            ),
            (
                qiskit_sys::QkExitCode_QkExitCode_ArithmeticError,
                QiskitError::Arithmetic,
            ),
            (
                qiskit_sys::QkExitCode_QkExitCode_MismatchedQubits,
                QiskitError::MismatchedQubits,
            ),
            (
                qiskit_sys::QkExitCode_QkExitCode_ExpectedUnitary,
                QiskitError::ExpectedUnitary,
            ),
            (
                qiskit_sys::QkExitCode_QkExitCode_TargetError,
                QiskitError::Target,
            ),
            (
                qiskit_sys::QkExitCode_QkExitCode_TranspilerError,
                QiskitError::Transpiler,
            ),
            (qiskit_sys::QkExitCode_QkExitCode_DagError, QiskitError::Dag),
            (
                qiskit_sys::QkExitCode_QkExitCode_ParameterError,
                QiskitError::Parameter,
            ),
            (qiskit_sys::QkExitCode_QkExitCode_QpyError, QiskitError::Qpy),
            (
                qiskit_sys::QkExitCode_QkExitCode_CircuitError,
                QiskitError::Circuit,
            ),
        ];
        for (code, expected) in cases {
            assert_eq!(check_exit_code(code), Err(expected));
        }
    }

    #[test]
    fn unknown_codes_are_preserved_and_do_not_panic() {
        for code in [1, 42, 999, u32::MAX] {
            assert_eq!(check_exit_code(code), Err(QiskitError::Unknown { code }));
        }
    }

    #[test]
    fn errors_are_displayable_and_implement_std_error() {
        fn assert_error<E: std::error::Error>(_: &E) {}
        let err = QiskitError::QubitOutOfRange {
            qubit: 3,
            num_qubits: 2,
        };
        assert_error(&err);
        assert_eq!(
            err.to_string(),
            "qubit index 3 is out of range for a circuit with 2 qubit(s)"
        );
    }
}
