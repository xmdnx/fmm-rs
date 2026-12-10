use std::f64::consts::PI;

use fmm_rs::{CubicSpline, seval, spline};

fn main() {
    // Интерполяция f(x) = sin(x) на [0, pi] по 7 узлам
    let n = 7;
    let x: Vec<f64> = (0..n).map(|k| PI * (k as f64) / ((n - 1) as f64)).collect();
    let y: Vec<f64> = x.iter().map(|&t| t.sin()).collect();

    // Способ 1: идиоматичная структура CubicSpline
    let s = CubicSpline::new(&x, &y).expect("корректные узлы");
    println!("=== CubicSpline для sin(x) на [0, pi] ===");
    for k in 0..=10 {
        let u = PI * (k as f64) / 10.0;
        let approx = s.eval(u);
        let exact = u.sin();
        println!(
            "u = {u:8.5} | S(u) = {approx:12.9} | sin(u) = {exact:12.9} | err = {:.3e}",
            (approx - exact).abs()
        );
    }
    println!(
        "\nИнтеграл сплайна: {:.12} (точное значение = 2.0)",
        s.integrate()
    );

    // Способ 2: классический интерфейс FMM (spline + seval)
    let (b, c, d) = spline(&x, &y).expect("корректные узлы");
    let u = 1.0;
    let val = seval(u, &x, &y, &b, &c, &d);
    println!("seval({u}) = {val:.12}, sin({u}) = {:.12}", u.sin());
}
