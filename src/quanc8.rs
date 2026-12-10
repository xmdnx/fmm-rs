//! Адаптивное численное интегрирование (алгоритм `QUANC8` из библиотеки FMM).
//!
//! Реализация основана на классическом алгоритме Форсайта, Малькольма и Моулера
//! (*Computer Methods for Mathematical Computations*, 1977, Netlib FMM `quanc8.f`).
//!
//! Алгоритм использует замкнутую 8-интервальную (9-узловую) квадратурную формулу
//! Ньютона–Котеса (точную для полиномов до 9-й степени включительно) с адаптивным
//! делением отрезка пополам и экстраполяцией Ричардсона (поправка `qdiff / 1023`).

use std::error::Error;
use std::fmt;

/// Ошибки вызова [`quanc8`].
#[derive(Debug, Clone, PartialEq)]
pub enum Quanc8Error {
    /// Пределы интегрирования `a` или `b` не конечны (`NaN` или `Inf`).
    NonFiniteBounds { a: f64, b: f64 },
    /// Допуск `abserr` или `relerr` отрицательный либо не конечный.
    InvalidTolerance { abserr: f64, relerr: f64 },
}

impl fmt::Display for Quanc8Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFiniteBounds { a, b } => {
                write!(
                    f,
                    "пределы интегрирования должны быть конечными: a={a}, b={b}"
                )
            }
            Self::InvalidTolerance { abserr, relerr } => {
                write!(
                    f,
                    "допуски abserr ({abserr}) и relerr ({relerr}) должны быть конечными и >= 0"
                )
            }
        }
    }
}

impl Error for Quanc8Error {}

/// Результат адаптивного интегрирования [`quanc8`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quanc8Result {
    /// Приближённое значение определённого интеграла $\int_a^b f(x)\,dx$.
    pub result: f64,
    /// Оценка абсолютной погрешности вычисленного результата.
    pub errest: f64,
    /// Число вычислений подынтегральной функции.
    pub nofun: usize,
    /// Индикатор надёжности (классический формат `xxx.yyy` из FMM):
    /// - `0.0` — все подынтервалы успешно сошлись с заданной точностью;
    /// - целая часть `xxx` — число подынтервалов, на которых достигнут предел глубины;
    /// - дробная часть `0.yyy` — доля оставшегося отрезка при приближении к лимиту `nofun`.
    pub flag: f64,
}

impl Quanc8Result {
    /// Возвращает `true`, если интегрирование завершилось с полной сходимостью (`flag == 0.0`).
    pub fn is_converged(&self) -> bool {
        self.flag == 0.0
    }
}

/// Вычисляет определённый интеграл $\int_a^b f(x)\,dx$ адаптивной квадратурой
/// Ньютона–Котеса 8-го порядка (классический алгоритм FMM `QUANC8`).
///
/// Допускается `b < a` (результат меняет знак) и `a == b` (возвращается `0.0` за 0 вызовов).
/// Заданная точность проверяется по наименее жёсткому из двух критериев: `abserr` или
/// `relerr * |area|`.
///
/// # Пример
///
/// ```
/// use fmm_rs::quanc8;
///
/// let res = quanc8(|x| x.sin(), 0.0, std::f64::consts::PI, 1e-12, 1e-12).unwrap();
/// assert!(res.is_converged());
/// assert!((res.result - 2.0).abs() < 1e-12);
/// ```
pub fn quanc8<F>(
    mut fun: F,
    a: f64,
    b: f64,
    abserr: f64,
    relerr: f64,
) -> Result<Quanc8Result, Quanc8Error>
where
    F: FnMut(f64) -> f64,
{
    if !a.is_finite() || !b.is_finite() {
        return Err(Quanc8Error::NonFiniteBounds { a, b });
    }
    if !abserr.is_finite() || !relerr.is_finite() || abserr < 0.0 || relerr < 0.0 {
        return Err(Quanc8Error::InvalidTolerance { abserr, relerr });
    }

    // Этап 1. Константы алгоритма и веса 8-интервальной формулы Ньютона–Котеса.
    const LEVMIN: usize = 1;
    const LEVMAX_INIT: usize = 30;
    const LEVOUT: usize = 6;
    const NOMAX: usize = 5000;

    const W0: f64 = 3956.0 / 14175.0;
    const W1: f64 = 23552.0 / 14175.0;
    const W2: f64 = -3712.0 / 14175.0;
    const W3: f64 = 41984.0 / 14175.0;
    const W4: f64 = -18160.0 / 14175.0;

    let mut levmax = LEVMAX_INIT;
    let mut nofin = NOMAX - 8 * (LEVMAX_INIT - LEVOUT + (1 << (LEVOUT + 1)));

    let mut flag = 0.0;
    let mut result = 0.0;
    let mut cor11 = 0.0;
    let mut errest = 0.0;
    let mut area = 0.0;

    if a == b {
        return Ok(Quanc8Result {
            result,
            errest,
            nofun: 0,
            flag,
        });
    }

    // Этап 2. Инициализация первого интервала (чётные узлы x[0], x[2], ..., x[16]).
    // Используем массивы длины 17: индекс 0 соответствует x0/f0 из Fortran,
    // а индексы 1..=16 — массивам x(1..16)/f(1..16).
    let mut x = [0.0; 17];
    let mut f = [0.0; 17];
    let mut qright = [0.0; LEVMAX_INIT + 1];
    let mut fsave = [[0.0; 8]; LEVMAX_INIT];
    let mut xsave = [[0.0; 8]; LEVMAX_INIT];

    let mut lev: usize = 0;
    let mut nim: u64 = 1;
    let mut qprev = 0.0;

    x[0] = a;
    x[16] = b;
    f[0] = fun(x[0]);
    let stone = (b - a) / 16.0;

    x[8] = (x[0] + x[16]) / 2.0;
    x[4] = (x[0] + x[8]) / 2.0;
    x[12] = (x[8] + x[16]) / 2.0;
    x[2] = (x[0] + x[4]) / 2.0;
    x[6] = (x[4] + x[8]) / 2.0;
    x[10] = (x[8] + x[12]) / 2.0;
    x[14] = (x[12] + x[16]) / 2.0;

    for j in (2..=16).step_by(2) {
        f[j] = fun(x[j]);
    }
    let mut nofun: usize = 9;

    'main: loop {
        // Этап 3. Вычисление нечётных узлов и интегралов по левой и правой половинам.
        for j in (1..=15).step_by(2) {
            x[j] = (x[j - 1] + x[j + 1]) / 2.0;
            f[j] = fun(x[j]);
        }
        nofun += 8;

        let step = (x[16] - x[0]) / 16.0;
        let qleft = (W0 * (f[0] + f[8])
            + W1 * (f[1] + f[7])
            + W2 * (f[2] + f[6])
            + W3 * (f[3] + f[5])
            + W4 * f[4])
            * step;
        qright[lev] = (W0 * (f[8] + f[16])
            + W1 * (f[9] + f[15])
            + W2 * (f[10] + f[14])
            + W3 * (f[11] + f[13])
            + W4 * f[12])
            * step;

        let qnow = qleft + qright[lev];
        let qdiff = qnow - qprev;
        area += qdiff;

        // Этап 4. Проверка сходимости на текущем интервале.
        let esterr = qdiff.abs() / 1023.0;
        let tolerr = abserr.max(relerr * area.abs()) * (step / stone);

        let accepted = if lev < LEVMIN {
            false
        } else if lev >= levmax {
            // Этап 6 (ветка 62): достигнута максимальная глубина разбиения.
            flag += 1.0;
            true
        } else if nofun > nofin {
            // Этап 6 (ветка 60): число вычислений функции приближается к лимиту.
            nofin *= 2;
            levmax = LEVOUT;
            flag += (b - x[0]) / (b - a);
            true
        } else {
            esterr <= tolerr
        };

        if !accepted {
            // Этап 5. Сходимость не достигнута — делим интервал пополам:
            // правую половину сохраняем в стек, переходим к левой.
            nim *= 2;
            lev += 1;

            fsave[lev - 1].copy_from_slice(&f[9..17]);
            xsave[lev - 1].copy_from_slice(&x[9..17]);

            qprev = qleft;
            for k in (1..=8).rev() {
                f[2 * k] = f[k];
                x[2 * k] = x[k];
            }
            continue;
        }

        // Этап 7. Интервал принят — накапливаем суммы и переходим к следующему.
        result += qnow;
        errest += esterr;
        cor11 += qdiff / 1023.0;

        while !nim.is_multiple_of(2) {
            nim /= 2;
            if lev == 0 {
                break 'main;
            }
            lev -= 1;
        }
        nim += 1;

        // Восстанавливаем отложенную правую половину со стека.
        qprev = qright[lev - 1];
        x[0] = x[16];
        f[0] = f[16];
        for i in 0..8 {
            f[2 * (i + 1)] = fsave[lev - 1][i];
            x[2 * (i + 1)] = xsave[lev - 1][i];
        }
    }

    // Этап 8. Финальная поправка Ричардсона и учёт уровня ошибок округления.
    result += cor11;
    if errest != 0.0 && errest.is_finite() && result.is_finite() {
        let abs_res = result.abs();
        while abs_res + errest == abs_res {
            errest *= 2.0;
            if !errest.is_finite() {
                break;
            }
        }
    }

    Ok(Quanc8Result {
        result,
        errest,
        nofun,
        flag,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn validates_inputs() {
        assert!(matches!(
            quanc8(|x| x, f64::NAN, 1.0, 1e-8, 1e-8),
            Err(Quanc8Error::NonFiniteBounds { .. })
        ));
        assert_eq!(
            quanc8(|x| x, 0.0, f64::INFINITY, 1e-8, 1e-8),
            Err(Quanc8Error::NonFiniteBounds {
                a: 0.0,
                b: f64::INFINITY,
            })
        );
        assert_eq!(
            quanc8(|x| x, 0.0, 1.0, -1e-6, 1e-8),
            Err(Quanc8Error::InvalidTolerance {
                abserr: -1e-6,
                relerr: 1e-8,
            })
        );
    }

    #[test]
    fn zero_length_interval() {
        let res = quanc8(|x| x.sin(), 2.0, 2.0, 1e-12, 1e-12).unwrap();
        assert_eq!(res.result, 0.0);
        assert_eq!(res.errest, 0.0);
        assert_eq!(res.nofun, 0);
        assert!(res.is_converged());
    }

    #[test]
    fn integrates_closure_capturing_state() {
        let coeff = 3.5_f64;
        let res = quanc8(|x| coeff * x * x, 0.0, 2.0, 1e-12, 1e-12).unwrap();
        let exact = coeff * 8.0 / 3.0;
        assert!(res.is_converged());
        assert!((res.result - exact).abs() < 1e-12);
    }
}
