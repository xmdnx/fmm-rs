//! Сверка `quanc8` с эталонными значениями оригинального Fortran-исходника
//! Netlib FMM (`quanc8.f`), скомпилированного через `gfortran 16.2.0`.

#![allow(clippy::excessive_precision)]

use fmm_rs::quanc8;

fn assert_close(actual: f64, expected: f64, tol: f64, label: &str) {
    let diff = (actual - expected).abs();
    assert!(
        diff <= tol,
        "{label}: actual={actual:.17e}, expected={expected:.17e}, diff={diff:.3e} > tol={tol:.3e}"
    );
}

#[test]
fn matches_fortran_sinc() {
    let f = |x: f64| if x == 0.0 { 1.0 } else { x.sin() / x };
    let r = quanc8(f, 0.0, 2.0, 0.0, 1e-10).unwrap();

    assert_close(r.result, 1.60541297680269479e+00, 1e-14, "result");
    assert_close(r.errest, 1.13735457459155819e-16, 1e-15, "errest");
    assert_eq!(r.nofun, 33);
    assert_eq!(r.flag, 0.0);
    assert!(r.is_converged());
}

#[test]
fn matches_fortran_sharp_peak() {
    let r = quanc8(|x| 1.0 / (1.0 + 100.0 * x * x), -1.0, 1.0, 1e-12, 1e-12).unwrap();

    assert_close(r.result, 2.94225534860697524e-01, 1e-14, "result");
    assert_close(r.errest, 4.19949201540175160e-14, 1e-14, "errest");
    assert_eq!(r.nofun, 289);
    assert_eq!(r.flag, 0.0);
}

#[test]
fn matches_fortran_reversed_bounds() {
    let r = quanc8(|x| x.exp(), 1.0, 0.0, 1e-12, 1e-12).unwrap();

    assert_close(r.result, -1.71828182845904531e+00, 1e-14, "result");
    assert_close(r.errest, 1.66696242993571891e-16, 1e-15, "errest");
    assert_eq!(r.nofun, 33);
    assert_eq!(r.flag, 0.0);
}

#[test]
fn matches_fortran_degree_9_polynomial() {
    let r = quanc8(|x| x.powi(9), 0.0, 2.0, 1e-12, 1e-12).unwrap();

    assert_close(r.result, 1.02400000000000006e+02, 1e-12, "result");
    assert_close(r.errest, 7.11931871118379950e-15, 1e-13, "errest");
    assert_eq!(r.nofun, 33);
    assert_eq!(r.flag, 0.0);
}

#[test]
fn matches_fortran_singular_integrand_flag() {
    let f = |x: f64| if x <= 0.0 { 0.0 } else { 1.0 / x.sqrt() };
    let r = quanc8(f, 0.0, 1.0, 0.0, 1e-12).unwrap();

    assert_close(r.result, 1.99999110219130682e+00, 1e-12, "result");
    assert_close(r.errest, 3.60423636838074154e-09, 1e-12, "errest");
    assert_eq!(r.nofun, 1345);
    assert_close(r.flag, 8.0, 1e-15, "flag");
    assert!(!r.is_converged());
}
