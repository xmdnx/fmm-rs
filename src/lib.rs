//! Библиотека численных методов **FMM** (*Forsythe, Malcolm, Moler — Computer Methods
//! for Mathematical Computations*, 1977) на чистом Rust без внешних зависимостей.
//!
//! Алгоритмы перенесены с оригинальных Fortran-исходников [Netlib FMM](https://www.netlib.org/fmm/)
//! и адаптированы под идиоматичный Rust (`f64`, срезы, `Result`, замыкания, без глобального состояния).
//!
//! # Реализованные модули
//!
//! - [`spline`] — кубическая сплайн-интерполяция (`spline`, `seval`, [`CubicSpline`]).
//! - [`quanc8`] — адаптивное численное интегрирование (`quanc8`, [`Quanc8Result`]).

pub mod quanc8;
pub mod spline;

pub use quanc8::{Quanc8Error, Quanc8Result, quanc8};
pub use spline::{CubicSpline, SplineCoeffs, SplineError, seval, spline};
