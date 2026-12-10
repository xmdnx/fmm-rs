//! Кубическая сплайн-интерполяция (алгоритмы `SPLINE` и `SEVAL` из библиотеки FMM).
//!
//! Реализация основана на классическом алгоритме Форсайта, Малькольма и Моулера
//! (*Computer Methods for Mathematical Computations*, 1977, Netlib FMM `spline.f`, `seval.f`).
//!
//! На каждом отрезке `[x[i], x[i + 1]]` сплайн имеет вид:
//!
//! ```text
//! S(u) = y[i] + b[i]*(u - x[i]) + c[i]*(u - x[i])^2 + d[i]*(u - x[i])^3
//! ```
//!
//! Используется граничное условие *not-a-knot*: третьи производные на концах `x[0]` и `x[n - 1]`
//! оцениваются по разделённым разностям (при `n == 3` строится парабола с `d == 0`,
//! при `n == 2` — линейная функция с `c == 0, d == 0`).

use std::error::Error;
use std::fmt;

/// Тип возвращаемого кортежа коэффициентов `(b, c, d)` для классического интерфейса [`spline`].
pub type SplineCoeffs = (Vec<f64>, Vec<f64>, Vec<f64>);

/// Ошибки построения кубического сплайна.
#[derive(Debug, Clone, PartialEq)]
pub enum SplineError {
    /// Длины массивов узлов `x` и значений `y` не совпадают.
    LengthMismatch { x_len: usize, y_len: usize },
    /// Недостаточно узлов для построения сплайна (требуется не менее 2).
    TooFewPoints(usize),
    /// Узлы `x` не упорядочены строго по возрастанию (`x[i] >= x[i + 1]`).
    NonIncreasingKnots { index: usize, prev: f64, next: f64 },
    /// Среди входных координат встретились `NaN` или бесконечность.
    NonFiniteInput,
}

impl fmt::Display for SplineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::LengthMismatch { x_len, y_len } => {
                write!(
                    f,
                    "длины массивов x ({x_len}) и y ({y_len}) должны совпадать"
                )
            }
            Self::TooFewPoints(n) => {
                write!(f, "требуется минимум 2 узла для сплайна, получено {n}")
            }
            Self::NonIncreasingKnots { index, prev, next } => {
                write!(
                    f,
                    "узлы x должны строго возрастать: x[{index}] = {prev} >= x[{}] = {next}",
                    index + 1
                )
            }
            Self::NonFiniteInput => {
                write!(f, "входные массивы x и y не должны содержать NaN или Inf")
            }
        }
    }
}

impl Error for SplineError {}

/// Интерполирующий кубический сплайн с граничным условием *not-a-knot* (FMM `SPLINE` / `SEVAL`).
///
/// Хранит узлы `(x, y)` и предвычисленные коэффициенты `(b, c, d)` в одной структуре,
/// гарантируя согласованность длин массивов и корректность узлов на этапе создания.
///
/// # Пример
///
/// ```
/// use fmm_rs::CubicSpline;
///
/// let x = [0.0, 1.0, 2.0, 3.0];
/// let y: Vec<f64> = x.iter().map(|&t| t * t * t).collect();
///
/// let s = CubicSpline::new(&x, &y).unwrap();
/// // Сплайн с условием not-a-knot воспроизводит любой кубический полином точно.
/// assert!((s.eval(1.5) - 1.5_f64.powi(3)).abs() < 1e-12);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct CubicSpline {
    x: Vec<f64>,
    y: Vec<f64>,
    b: Vec<f64>,
    c: Vec<f64>,
    d: Vec<f64>,
}

impl CubicSpline {
    /// Строит кубический сплайн по узлам `x` (строго возрастающим) и значениям `y`.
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

    /// Вычисляет значение сплайна $S(u)$ в точке `u` по схеме Горнера (аналог FMM `SEVAL`).
    ///
    /// При `u < x[0]` используется полином первого интервала, при `u >= x[n - 1]` —
    /// разложение в правом конце `x[n - 1]` (в точности как в оригинальном `seval.f`).
    pub fn eval(&self, u: f64) -> f64 {
        seval(u, &self.x, &self.y, &self.b, &self.c, &self.d)
    }

    /// Вычисляет первую производную $S'(u)$ в точке `u`.
    pub fn derivative(&self, u: f64) -> f64 {
        let i = find_interval(u, &self.x);
        let dx = u - self.x[i];
        self.b[i] + dx * (2.0 * self.c[i] + 3.0 * dx * self.d[i])
    }

    /// Вычисляет вторую производную $S''(u)$ в точке `u`.
    pub fn second_derivative(&self, u: f64) -> f64 {
        let i = find_interval(u, &self.x);
        let dx = u - self.x[i];
        2.0 * self.c[i] + 6.0 * dx * self.d[i]
    }

    /// Вычисляет точный определённый интеграл сплайна $\int_{x_0}^{x_{n-1}} S(x)\,dx$.
    ///
    /// На каждом отрезке $[x_i, x_{i+1}]$ длины $h_i = x_{i+1} - x_i$ интегрирует
    /// кубический полином аналитически.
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

    /// Возвращает число узлов `n`.
    pub fn len(&self) -> usize {
        self.x.len()
    }

    /// Всегда возвращает `false`, так как валидный сплайн имеет не менее 2 узлов.
    pub fn is_empty(&self) -> bool {
        self.x.is_empty()
    }

    /// Абсциссы узлов `x`.
    pub fn x(&self) -> &[f64] {
        &self.x
    }

    /// Ординаты узлов `y`.
    pub fn y(&self) -> &[f64] {
        &self.y
    }

    /// Коэффициенты `b` (первые производные $S'(x_i)$).
    pub fn b(&self) -> &[f64] {
        &self.b
    }

    /// Коэффициенты `c` ($S''(x_i) / 2$).
    pub fn c(&self) -> &[f64] {
        &self.c
    }

    /// Коэффициенты `d` ($S'''(x_i) / 6$, правосторонняя производная).
    pub fn d(&self) -> &[f64] {
        &self.d
    }
}

/// Вычисляет коэффициенты `(b, c, d)` кубического сплайна (классический интерфейс FMM `SPLINE`).
///
/// Для каждого узла `i = 0..n` справедливы соотношения:
/// - `y[i] = S(x[i])`
/// - `b[i] = S'(x[i])`
/// - `c[i] = S''(x[i]) / 2`
/// - `d[i] = S'''(x[i]) / 6` (правосторонняя производная; `d[n - 1] = d[n - 2]`).
///
/// # Пример
///
/// ```
/// use fmm_rs::{spline, seval};
///
/// let x = [0.0, 1.0, 2.0, 3.0];
/// let y = [1.0, 2.0, 5.0, 10.0]; // x^2 + 1
/// let (b, c, d) = spline(&x, &y).unwrap();
///
/// let val = seval(1.5, &x, &y, &b, &c, &d);
/// assert!((val - (1.5 * 1.5 + 1.0)).abs() < 1e-12);
/// ```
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

    // Вырожденный случай: линейная интерполяция по двум точкам.
    if n == 2 {
        let slope = (y[1] - y[0]) / (x[1] - x[0]);
        return Ok((vec![slope, slope], vec![0.0, 0.0], vec![0.0, 0.0]));
    }

    let nm1 = n - 1;
    let mut b = vec![0.0; n];
    let mut c = vec![0.0; n];
    let mut d = vec![0.0; n];

    // 1. Формирование трёхдиагональной СЛАУ:
    //    b — главная диагональ, d — наддиагональ (шаги h_i), c — правая часть.
    d[0] = x[1] - x[0];
    c[1] = (y[1] - y[0]) / d[0];
    for i in 1..nm1 {
        d[i] = x[i + 1] - x[i];
        b[i] = 2.0 * (d[i - 1] + d[i]);
        c[i + 1] = (y[i + 1] - y[i]) / d[i];
        c[i] = c[i + 1] - c[i];
    }

    // 2. Граничные условия (not-a-knot): третьи производные на концах через разделённые разности.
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

    // 3. Прямой ход метода прогонки.
    for i in 1..n {
        let t = d[i - 1] / b[i - 1];
        b[i] -= t * d[i - 1];
        c[i] -= t * c[i - 1];
    }

    // 4. Обратный ход метода прогонки (после него c[i] содержит величины sigma_i).
    c[n - 1] /= b[n - 1];
    for i in (0..nm1).rev() {
        c[i] = (c[i] - d[i] * c[i + 1]) / b[i];
    }

    // 5. Вычисление полиномиальных коэффициентов b, c, d.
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

/// Вычисляет значение кубического сплайна в точке `u` по схеме Горнера
/// (классический интерфейс FMM `SEVAL`).
///
/// Поведение на границах полностью совпадает с оригинальным `seval.f`:
/// - если `u < x[0]`, используется индекс `i = 0`;
/// - если `u >= x[n - 1]`, используется индекс `i = n - 1`.
///
/// # Паника
///
/// Паникует, если массивы пусты или имеют разную длину.
/// Для безопасного интерфейса без проверок на каждом вызове используйте [`CubicSpline`].
pub fn seval(u: f64, x: &[f64], y: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> f64 {
    let n = x.len();
    assert!(n > 0, "массив узлов x не может быть пустым");
    assert!(
        y.len() == n && b.len() == n && c.len() == n && d.len() == n,
        "массивы x, y, b, c, d должны иметь одинаковую длину"
    );

    let i = find_interval(u, x);
    let dx = u - x[i];
    y[i] + dx * (b[i] + dx * (c[i] + dx * d[i]))
}

/// Двоичный поиск индекса интервала `i` такого, что `x[i] <= u < x[i + 1]`,
/// с граничными правилами FMM: `0` при `u < x[0]` и `n - 1` при `u >= x[n - 1]`.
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
        let x = [-2.0, -0.5, 0.3, 1.7, 3.2, 5.0];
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

        // Интеграл от -2 до 5: [2.5/4 t^4 - 0.4 t^3 + 0.35 t^2 - 4 t]_{-2}^{5}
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
            // Значение, 1-я и 2-я производная слева от x[i] должны совпадать со значениями в x[i]
            let s_left = s.y()[i - 1] + h * (s.b()[i - 1] + h * (s.c()[i - 1] + h * s.d()[i - 1]));
            let sp_left = s.b()[i - 1] + h * (2.0 * s.c()[i - 1] + 3.0 * h * s.d()[i - 1]);
            let spp_left = 2.0 * s.c()[i - 1] + 6.0 * h * s.d()[i - 1];

            assert!((s_left - s.y()[i]).abs() < 1e-13);
            assert!((sp_left - s.b()[i]).abs() < 1e-13);
            assert!((spp_left - 2.0 * s.c()[i]).abs() < 1e-12);
        }
    }
}
