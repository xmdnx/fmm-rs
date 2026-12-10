use std::error::Error;
use std::fmt;

pub type SplineCoeffs = (Vec<f64>, Vec<f64>, Vec<f64>);

#[derive(Debug, Clone, PartialEq)]
pub enum SplineError {
    LengthMismatch { x_len: usize, y_len: usize },
    TooFewPoints(usize),
    NonIncreasingKnots { index: usize, prev: f64, next: f64 },
    NonFiniteInput,
}

impl fmt::Display for SplineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::LengthMismatch { x_len, y_len } => {
                write!(f, "x length ({x_len}) does not match y length ({y_len})")
            }
            Self::TooFewPoints(n) => {
                write!(f, "at least 2 knots are required, got {n}")
            }
            Self::NonIncreasingKnots { index, prev, next } => {
                write!(
                    f,
                    "knots must be strictly increasing: x[{index}] = {prev} >= x[{}] = {next}",
                    index + 1
                )
            }
            Self::NonFiniteInput => {
                write!(f, "input arrays x and y must contain only finite values")
            }
        }
    }
}

impl Error for SplineError {}

#[derive(Debug, Clone, PartialEq)]
pub struct CubicSpline {
    x: Vec<f64>,
    y: Vec<f64>,
    b: Vec<f64>,
    c: Vec<f64>,
    d: Vec<f64>,
}

impl CubicSpline {
    pub fn new(x: &[f64], y: &[f64]) -> Result<Self, SplineError> {
        let (b, c, d) = spline(x, y)?;
        Ok(Self {
            x: x.to_vec(),
            y: y.to_vec(),
            b,
            c,
            d,
        })
    }

    #[inline]
    #[must_use]
    pub fn eval(&self, u: f64) -> f64 {
        let i = find_interval(u, &self.x);
        let dx = u - self.x[i];
        self.y[i] + dx * (self.b[i] + dx * (self.c[i] + dx * self.d[i]))
    }

    #[inline]
    #[must_use]
    pub fn derivative(&self, u: f64) -> f64 {
        let i = find_interval(u, &self.x);
        let dx = u - self.x[i];
        self.b[i] + dx * (2.0 * self.c[i] + 3.0 * dx * self.d[i])
    }

    #[inline]
    #[must_use]
    pub fn second_derivative(&self, u: f64) -> f64 {
        let i = find_interval(u, &self.x);
        let dx = u - self.x[i];
        2.0 * self.c[i] + 6.0 * dx * self.d[i]
    }

    #[must_use]
    pub fn integrate(&self) -> f64 {
        let mut total = 0.0;
        for i in 0..self.x.len() - 1 {
            let h = self.x[i + 1] - self.x[i];
            total += h
                * (self.y[i]
                    + h * (self.b[i] / 2.0 + h * (self.c[i] / 3.0 + h * (self.d[i] / 4.0))));
        }
        total
    }

    #[inline]
    #[must_use]
    pub fn len(&self) -> usize {
        self.x.len()
    }

    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.x.is_empty()
    }

    #[inline]
    #[must_use]
    pub fn x(&self) -> &[f64] {
        &self.x
    }

    #[inline]
    #[must_use]
    pub fn y(&self) -> &[f64] {
        &self.y
    }

    #[inline]
    #[must_use]
    pub fn b(&self) -> &[f64] {
        &self.b
    }

    #[inline]
    #[must_use]
    pub fn c(&self) -> &[f64] {
        &self.c
    }

    #[inline]
    #[must_use]
    pub fn d(&self) -> &[f64] {
        &self.d
    }
}

pub fn spline(x: &[f64], y: &[f64]) -> Result<SplineCoeffs, SplineError> {
    let n = x.len();
    if n != y.len() {
        return Err(SplineError::LengthMismatch {
            x_len: n,
            y_len: y.len(),
        });
    }
    if n < 2 {
        return Err(SplineError::TooFewPoints(n));
    }
    if x.iter().any(|v| !v.is_finite()) || y.iter().any(|v| !v.is_finite()) {
        return Err(SplineError::NonFiniteInput);
    }
    for i in 0..n - 1 {
        if x[i] >= x[i + 1] {
            return Err(SplineError::NonIncreasingKnots {
                index: i,
                prev: x[i],
                next: x[i + 1],
            });
        }
    }

    if n == 2 {
        let slope = (y[1] - y[0]) / (x[1] - x[0]);
        return Ok((vec![slope, slope], vec![0.0, 0.0], vec![0.0, 0.0]));
    }

    let nm1 = n - 1;
    let mut b = vec![0.0; n];
    let mut c = vec![0.0; n];
    let mut d = vec![0.0; n];

    d[0] = x[1] - x[0];
    c[1] = (y[1] - y[0]) / d[0];
    for i in 1..nm1 {
        d[i] = x[i + 1] - x[i];
        b[i] = 2.0 * (d[i - 1] + d[i]);
        c[i + 1] = (y[i + 1] - y[i]) / d[i];
        c[i] = c[i + 1] - c[i];
    }

    b[0] = -d[0];
    b[n - 1] = -d[n - 2];
    c[0] = 0.0;
    c[n - 1] = 0.0;
    if n > 3 {
        c[0] = c[2] / (x[3] - x[1]) - c[1] / (x[2] - x[0]);
        c[n - 1] = c[n - 2] / (x[n - 1] - x[n - 3]) - c[n - 3] / (x[n - 2] - x[n - 4]);
        c[0] = c[0] * d[0] * d[0] / (x[3] - x[0]);
        c[n - 1] = -c[n - 1] * d[n - 2] * d[n - 2] / (x[n - 1] - x[n - 4]);
    }

    for i in 1..n {
        let t = d[i - 1] / b[i - 1];
        b[i] -= t * d[i - 1];
        c[i] -= t * c[i - 1];
    }

    c[n - 1] /= b[n - 1];
    for i in (0..nm1).rev() {
        c[i] = (c[i] - d[i] * c[i + 1]) / b[i];
    }

    b[n - 1] = (y[n - 1] - y[n - 2]) / d[n - 2] + d[n - 2] * (c[n - 2] + 2.0 * c[n - 1]);
    for i in 0..nm1 {
        b[i] = (y[i + 1] - y[i]) / d[i] - d[i] * (c[i + 1] + 2.0 * c[i]);
        d[i] = (c[i + 1] - c[i]) / d[i];
        c[i] *= 3.0;
    }
    c[n - 1] *= 3.0;
    d[n - 1] = d[n - 2];

    Ok((b, c, d))
}

#[must_use]
pub fn seval(u: f64, x: &[f64], y: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> f64 {
    let n = x.len();
    assert!(n > 0, "knot array x must not be empty");
    assert!(
        y.len() == n && b.len() == n && c.len() == n && d.len() == n,
        "arrays x, y, b, c, d must have the same length"
    );

    let i = find_interval(u, x);
    let dx = u - x[i];
    y[i] + dx * (b[i] + dx * (c[i] + dx * d[i]))
}

#[inline]
fn find_interval(u: f64, x: &[f64]) -> usize {
    let mut i = 0;
    let mut j = x.len();
    while j > i + 1 {
        let k = i + (j - i) / 2;
        if u < x[k] {
            j = k;
        } else {
            i = k;
        }
    }
    i
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn errors_on_invalid_input() {
        assert_eq!(
            spline(&[0.0, 1.0], &[0.0]),
            Err(SplineError::LengthMismatch { x_len: 2, y_len: 1 })
        );
        assert_eq!(spline(&[1.0], &[2.0]), Err(SplineError::TooFewPoints(1)));
        assert_eq!(
            spline(&[0.0, 2.0, 2.0], &[1.0, 2.0, 3.0]),
            Err(SplineError::NonIncreasingKnots {
                index: 1,
                prev: 2.0,
                next: 2.0,
            })
        );
        assert_eq!(
            spline(&[0.0, f64::NAN], &[1.0, 2.0]),
            Err(SplineError::NonFiniteInput)
        );
    }

    #[test]
    fn reproduces_exact_cubic_polynomial() {
        let x = [-2.0_f64, -0.5, 0.3, 1.7, 3.2, 5.0];
        let poly = |t: f64| 2.5 * t.powi(3) - 1.2 * t.powi(2) + 0.7 * t - 4.0;
        let dpoly = |t: f64| 7.5 * t.powi(2) - 2.4 * t + 0.7;
        let ddpoly = |t: f64| 15.0 * t - 2.4;

        let y: Vec<f64> = x.iter().map(|&t| poly(t)).collect();
        let s = CubicSpline::new(&x, &y).unwrap();

        for &u in &[-3.0, -2.0, -1.1, 0.0, 1.0, 2.5, 5.0, 6.2] {
            assert!((s.eval(u) - poly(u)).abs() < 1e-11, "eval({u})");
            assert!((s.derivative(u) - dpoly(u)).abs() < 1e-11, "d({u})");
            assert!(
                (s.second_derivative(u) - ddpoly(u)).abs() < 1e-11,
                "dd({u})"
            );
        }

        let antideriv = |t: f64| 0.625 * t.powi(4) - 0.4 * t.powi(3) + 0.35 * t.powi(2) - 4.0 * t;
        let exact_integral = antideriv(5.0) - antideriv(-2.0);
        assert!((s.integrate() - exact_integral).abs() < 1e-11);
    }

    #[test]
    fn continuity_at_interior_knots() {
        let x = [0.0_f64, 0.4, 1.1, 1.9, 3.0, 4.5];
        let y: Vec<f64> = x
            .iter()
            .map(|&t| (t * 1.3).sin() + (-0.5 * t).exp())
            .collect();
        let s = CubicSpline::new(&x, &y).unwrap();

        for i in 1..x.len() - 1 {
            let h = x[i] - x[i - 1];
            let s_left = s.y()[i - 1] + h * (s.b()[i - 1] + h * (s.c()[i - 1] + h * s.d()[i - 1]));
            let sp_left = s.b()[i - 1] + h * (2.0 * s.c()[i - 1] + 3.0 * h * s.d()[i - 1]);
            let spp_left = 2.0 * s.c()[i - 1] + 6.0 * h * s.d()[i - 1];

            assert!((s_left - s.y()[i]).abs() < 1e-13);
            assert!((sp_left - s.b()[i]).abs() < 1e-13);
            assert!((spp_left - 2.0 * s.c()[i]).abs() < 1e-12);
        }
    }
}
