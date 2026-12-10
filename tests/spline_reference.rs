//! Сверка `spline` и `seval` с эталонными значениями оригинальных Fortran-исходников
//! Netlib FMM (`spline.f`, `seval.f`), скомпилированных через `gfortran 16.2.0`.

#![allow(clippy::excessive_precision)]

use fmm_rs::{CubicSpline, seval, spline};

fn assert_close(actual: f64, expected: f64, tol: f64, label: &str) {
    let diff = (actual - expected).abs();
    assert!(
        diff <= tol,
        "{label}: actual={actual:.17e}, expected={expected:.17e}, diff={diff:.3e} > tol={tol:.3e}"
    );
}

#[test]
fn matches_fortran_n2() {
    let x = [1.0, 4.0];
    let y = [2.0, 11.0];
    let (b, c, d) = spline(&x, &y).unwrap();

    for i in 0..2 {
        assert_close(b[i], 3.0, 1e-15, "b");
        assert_close(c[i], 0.0, 1e-15, "c");
        assert_close(d[i], 0.0, 1e-15, "d");
    }
    assert_close(seval(2.5, &x, &y, &b, &c, &d), 6.5, 1e-15, "seval(2.5)");
}

#[test]
fn matches_fortran_n3_nonuniform() {
    let x = [0.0, 1.0, 3.0];
    let y = [1.0, 3.0, 13.0]; // x^2 + x + 1
    let (b, c, d) = spline(&x, &y).unwrap();

    let b_ref = [1.0, 3.0, 7.0];
    let c_ref = [1.0, 1.0, 1.0];
    let d_ref = [0.0, 2.77555756156289135e-17, 2.77555756156289135e-17];

    for i in 0..3 {
        assert_close(b[i], b_ref[i], 1e-14, &format!("b[{i}]"));
        assert_close(c[i], c_ref[i], 1e-14, &format!("c[{i}]"));
        assert_close(d[i], d_ref[i], 1e-14, &format!("d[{i}]"));
    }
    assert_close(seval(2.0, &x, &y, &b, &c, &d), 7.0, 1e-14, "seval(2.0)");
}

#[test]
fn matches_fortran_n5_nonuniform_and_extrapolation() {
    let x = [0.0_f64, 0.3, 1.1, 2.5, 4.0];
    let y: Vec<f64> = x.iter().map(|&t| t.sin() + (-t).exp()).collect();

    let s = CubicSpline::new(&x, &y).unwrap();

    // Эталонные коэффициенты из Netlib spline.f (gfortran double precision)
    let b_ref = [
        1.75176299292765583e-02,
        2.10829487957583273e-01,
        8.02531992095640856e-02,
        -7.42988844056069686e-01,
        -1.09385746729780653e+00,
    ];
    let c_ref = [
        3.91731752048124271e-01,
        2.52641108046231522e-01,
        -4.15861468981255644e-01,
        -1.72168561922768554e-01,
        -6.17438535717227260e-02,
    ];
    let d_ref = [
        -1.54545160002103055e-01,
        -2.78542740428119606e-01,
        5.80221207282112170e-02,
        2.45388240780101824e-02,
        2.45388240780101824e-02,
    ];

    for i in 0..5 {
        assert_close(s.b()[i], b_ref[i], 1e-14, &format!("b[{i}]"));
        assert_close(s.c()[i], c_ref[i], 1e-14, &format!("c[{i}]"));
        assert_close(s.d()[i], d_ref[i], 1e-14, &format!("d[{i}]"));
    }

    // Проверка точек: экстраполяция слева, узлы, внутренние точки, экстраполяция справа
    let eval_cases = [
        (-0.50, 1.10849226804765566e+00),
        (0.00, 1.00000000000000000e+00),
        (0.15, 1.01092001899546724e+00),
        (1.10, 1.22407844375951491e+00),
        (1.80, 1.09638515081517096e+00),
        (4.00, -7.38486856419194093e-01),
        (4.50, -1.29778420045127674e+00),
    ];

    for (u, expected) in eval_cases {
        assert_close(s.eval(u), expected, 1e-14, &format!("eval({u})"));
    }
}
