use std::error::Error;
use std::fmt;

use crate::matrix::MatrixError;
use crate::quanc8::Quanc8Error;
use crate::spline::SplineError;

#[derive(Debug, Clone, PartialEq)]
pub enum FmmError {
    Spline(SplineError),
    Quanc8(Quanc8Error),
    Matrix(MatrixError),
}

impl fmt::Display for FmmError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Spline(err) => write!(f, "spline error: {err}"),
            Self::Quanc8(err) => write!(f, "quanc8 error: {err}"),
            Self::Matrix(err) => write!(f, "matrix error: {err}"),
        }
    }
}

impl Error for FmmError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Spline(err) => Some(err),
            Self::Quanc8(err) => Some(err),
            Self::Matrix(err) => Some(err),
        }
    }
}

impl From<SplineError> for FmmError {
    fn from(err: SplineError) -> Self {
        Self::Spline(err)
    }
}

impl From<Quanc8Error> for FmmError {
    fn from(err: Quanc8Error) -> Self {
        Self::Quanc8(err)
    }
}

impl From<MatrixError> for FmmError {
    fn from(err: MatrixError) -> Self {
        Self::Matrix(err)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CubicSpline, Matrix, quanc8};

    fn combined_pipeline() -> Result<f64, FmmError> {
        let x = [0.0_f64, 0.5, 1.0, 1.5, 2.0];
        let y: Vec<f64> = x.iter().map(|&t| t * t).collect();
        let s = CubicSpline::new(&x, &y)?;
        let q = quanc8(|t| s.eval(t), 0.0, 2.0, 1e-12, 1e-12)?;
        let m = Matrix::identity(2)?;
        Ok(q.result + m[(0, 0)])
    }

    #[test]
    fn composes_with_question_mark() {
        let val = combined_pipeline().unwrap();
        assert!((val - (8.0 / 3.0 + 1.0)).abs() < 1e-12);
    }

    #[test]
    fn converts_module_errors() {
        let e1: FmmError = SplineError::TooFewPoints(1).into();
        let e2: FmmError = Quanc8Error::InvalidTolerance {
            abserr: -1.0,
            relerr: 0.0,
        }
        .into();
        let e3: FmmError = MatrixError::Empty.into();

        assert!(matches!(e1, FmmError::Spline(_)));
        assert!(matches!(e2, FmmError::Quanc8(_)));
        assert!(matches!(e3, FmmError::Matrix(_)));
        assert!(e1.source().is_some());
        assert!(e2.source().is_some());
        assert!(e3.source().is_some());
    }
}
