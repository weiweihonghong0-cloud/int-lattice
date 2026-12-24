///|
/// Errors raised by exact integer matrix and lattice operations.
pub(all) suberror LatticeError {
  /// Two operands have incompatible matrix or vector dimensions.
  DimensionMismatch(String)
  /// A requested dimension or shape is non-positive or malformed.
  InvalidDimension(String)
  /// An algorithm parameter (e.g., Lovasz delta, BKZ block size, budget) is out of range.
  InvalidParameter(String)
  /// A matrix is singular or not unimodular when an exact inverse is required.
  SingularMatrix(String)
  /// Input matrix or basis has zero rows or columns where non-empty input is required.
  EmptyInput(String)
  /// Basis rows are linearly dependent when a full-row-rank lattice basis is required.
  NotFullRowRank(String)
  /// Division by zero in exact rational or integer arithmetic.
  DivisionByZero(String)
  /// Iteration or enumeration node budget was exhausted before completion.
  BudgetExceeded(String)
  /// Row or column index is outside the valid matrix bounds.
  IndexOutOfBounds(String)
} derive(Eq, Debug)

///|
/// Human-readable formatting for `LatticeError`.
pub impl Show for LatticeError with fn output(
  self : LatticeError,
  logger : &Logger,
) -> Unit {
  match self {
    DimensionMismatch(msg) => logger.write_string("DimensionMismatch(\{msg})")
    InvalidDimension(msg) => logger.write_string("InvalidDimension(\{msg})")
    InvalidParameter(msg) => logger.write_string("InvalidParameter(\{msg})")
    SingularMatrix(msg) => logger.write_string("SingularMatrix(\{msg})")
    EmptyInput(msg) => logger.write_string("EmptyInput(\{msg})")
    NotFullRowRank(msg) => logger.write_string("NotFullRowRank(\{msg})")
    DivisionByZero(msg) => logger.write_string("DivisionByZero(\{msg})")
    BudgetExceeded(msg) => logger.write_string("BudgetExceeded(\{msg})")
    IndexOutOfBounds(msg) => logger.write_string("IndexOutOfBounds(\{msg})")
  }
}

///|
/// Construct `LatticeError::InvalidParameter`.
pub fn invalid_parameter(msg : String) -> LatticeError {
  InvalidParameter(msg)
}

///|
/// Construct `LatticeError::SingularMatrix`.
pub fn singular_matrix(msg : String) -> LatticeError {
  SingularMatrix(msg)
}

///|
/// Construct `LatticeError::EmptyInput`.
pub fn empty_input(msg : String) -> LatticeError {
  EmptyInput(msg)
}

///|
/// Construct `LatticeError::NotFullRowRank`.
pub fn not_full_row_rank(msg : String) -> LatticeError {
  NotFullRowRank(msg)
}

///|
/// Construct `LatticeError::BudgetExceeded`.
pub fn budget_exceeded(msg : String) -> LatticeError {
  BudgetExceeded(msg)
}
