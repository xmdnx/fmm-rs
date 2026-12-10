pub mod error;
pub mod matrix;
pub mod quanc8;
pub mod spline;

pub use error::FmmError;
pub use matrix::{Matrix, MatrixError};
pub use quanc8::{Quanc8Error, Quanc8Result, quanc8};
pub use spline::{CubicSpline, SplineCoeffs, SplineError, seval, spline};
