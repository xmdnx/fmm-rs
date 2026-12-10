use std::f64::consts::PI;

use fmm_rs::{CubicSpline, seval, spline};

fn main() {
    let n = 7;
    let x: Vec<f64> = (0..n).map(|k| PI * (k as f64) / ((n - 1) as f64)).collect();
    let y: Vec<f64> = x.iter().map(|&t| t.sin()).collect();

    let s = CubicSpline::new(&x, &y).expect("valid knots");
    println!("=== CubicSpline for sin(x) on [0, pi] ===");
    for k in 0..=10 {
        let u = PI * (k as f64) / 10.0;
        let approx = s.eval(u);
        let exact = u.sin();
        println!(
            "u = {u:8.5} | S(u) = {approx:12.9} | sin(u) = {exact:12.9} | err = {:.3e}",
            (approx - exact).abs()
        );
    }
    println!("\nSpline integral: {:.12} (exact = 2.0)", s.integrate());

    let (b, c, d) = spline(&x, &y).expect("valid knots");
    let u = 1.0;
    let val = seval(u, &x, &y, &b, &c, &d);
    println!("seval({u}) = {val:.12}, sin({u}) = {:.12}", u.sin());
}
