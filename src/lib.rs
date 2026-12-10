//! Библиотека численных методов **FMM** (*Forsythe, Malcolm, Moler — Computer Methods
//! for Mathematical Computations*, 1977) на чистом Rust без внешних зависимостей.
//!
//! Алгоритмы перенесены с оригинальных Fortran-исходников [Netlib FMM](https://www.netlib.org/fmm/)
//! и адаптированы под идиоматичный Rust (`f64`, срезы, `Result`, без глобального состояния).
//!
//! # Реализованные модули
//!
//! - [`spline`] — кубическая сплайн-интерполяция (`spline`, `seval`, [`CubicSpline`]).

pub mod spline;

pub use spline::{CubicSpline, SplineCoeffs, SplineError, seval, spline};
