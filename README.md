# fmm-rs

[English](#english) | [Српски](#српски) | [API Reference](API.md)

---

## English

Pure Rust implementation of the classic **FMM** numerical methods library (*George E. Forsythe, Michael A. Malcolm, Cleve B. Moler — "Computer Methods for Mathematical Computations"*, 1977) with zero external dependencies.

Based on the original Fortran sources from [Netlib FMM](https://www.netlib.org/fmm/), with each routine verified against `gfortran` reference outputs to `f64` machine precision.

Detailed signatures, error types, and field descriptions are available in [API.md](API.md).

### Installation

Add this to your project's `Cargo.toml`:

```toml
[dependencies]
fmm-rs = { git = "https://github.com/xmdnx/fmm-rs", branch = "main" }
```

### Library Status

| Module / FMM Routine | Description | Status |
|---|---|---|
| `error` (`FmmError`) | Unified error type across all library modules | Done |
| `matrix` (`Matrix`) | Row-major dense `f64` matrix (ops, norms, indexing) | Done |
| `spline` / `seval` | Cubic spline interpolation (*not-a-knot*) | Done |
| `quanc8` | Adaptive 8-panel Newton–Cotes quadrature | Done |
| `decomp` / `solve` | LU decomposition, condition number estimate `cond`, linear system solver | Planned |
| `rkf45` | Runge–Kutta–Fehlberg 4th/5th order ODE solver | Planned |
| `zeroin` | Root finding on a bracketed interval (Brent's method) | Planned |
| `fmin` | Local minimization on an interval (Brent's method) | Planned |
| `svd` | Singular value decomposition | Planned |
| `urand` | Uniform pseudorandom number generator | Planned |

### Usage

#### `spline` / `seval`

```rust
use fmm_rs::{CubicSpline, seval, spline};

fn main() {
    let x = [0.0_f64, 0.5, 1.0, 1.5, 2.0];
    let y: Vec<f64> = x.iter().map(|&t| t.sin()).collect();

    let s = CubicSpline::new(&x, &y).unwrap();
    println!("S(0.75) = {}", s.eval(0.75));
    println!("Integral on [0, 2] = {}", s.integrate());

    let (b, c, d) = spline(&x, &y).unwrap();
    println!("seval(0.75) = {}", seval(0.75, &x, &y, &b, &c, &d));
}
```

#### `quanc8`

```rust
use fmm_rs::quanc8;

fn main() {
    let res = quanc8(|x| x.sin(), 0.0, std::f64::consts::PI, 1e-12, 1e-12).unwrap();
    println!(
        "result = {}, errest = {:e}, nofun = {}, flag = {}",
        res.result, res.errest, res.nofun, res.flag
    );
}
```

### Running Tests and Examples

```bash
cargo test
cargo run --example spline_demo
cargo run --example quanc8_demo
```

### References and License

Algorithms are based on *G. E. Forsythe, M. A. Malcolm, C. B. Moler, Computer Methods for Mathematical Computations, Prentice-Hall, 1977* and [Netlib FMM](https://www.netlib.org/fmm/).
This Rust implementation is distributed under the [MIT License](LICENSE).

---

## Српски

Имплементација класичне библиотеке нумеричких метода **FMM** (*George E. Forsythe, Michael A. Malcolm, Cleve B. Moler — "Computer Methods for Mathematical Computations"*, 1977) у чистом Rust-у без спољашњих зависности.

Засновано на оригиналном Fortran изворном коду из архиве [Netlib FMM](https://www.netlib.org/fmm/), при чему се свака метода верификује у односу на референцу (`gfortran`) до машинске прецизности (`f64`).

Детаљна документација функција, структура и грешака налази се у [API.md](API.md).

### Инсталација

Додајте у `Cargo.toml` вашег пројекта:

```toml
[dependencies]
fmm-rs = { git = "https://github.com/xmdnx/fmm-rs", branch = "main" }
```

### Садржај библиотеке

| Модул / Метода FMM | Намена | Статус |
|---|---|---|
| `error` (`FmmError`) | Обједињени тип грешке за све модуле библиотеке | Готово |
| `matrix` (`Matrix`) | Густа `f64` матрица (операције, норме, индексирање) | Готово |
| `spline` / `seval` | Кубна сплајн интерполација (*not-a-knot*) | Готово |
| `quanc8` | Адаптивна Њутн–Котесова квадратура 8. реда | Готово |
| `decomp` / `solve` | LU декомпозиција, процена броја условљености `cond`, решавање СЛАЈ | У плану |
| `rkf45` | Решавање система ОДЈ методом Рунге–Кута–Фелберг 4–5. реда | У плану |
| `zeroin` | Проналажење корена функције на интервалу (Брентова метода) | У плану |
| `fmin` | Проналажење минимума функције на интервалу (Брентова метода) | У плану |
| `svd` | Сингуларна декомпозиција матрице | У плану |
| `urand` | Генератор униформних псеудослучајних бројева | У плану |

### Примери коришћења

#### `spline` / `seval`

```rust
use fmm_rs::{CubicSpline, seval, spline};

fn main() {
    let x = [0.0_f64, 0.5, 1.0, 1.5, 2.0];
    let y: Vec<f64> = x.iter().map(|&t| t.sin()).collect();

    let s = CubicSpline::new(&x, &y).unwrap();
    println!("S(0.75) = {}", s.eval(0.75));
    println!("Интеграл на [0, 2] = {}", s.integrate());

    let (b, c, d) = spline(&x, &y).unwrap();
    println!("seval(0.75) = {}", seval(0.75, &x, &y, &b, &c, &d));
}
```

#### `quanc8`

```rust
use fmm_rs::quanc8;

fn main() {
    let res = quanc8(|x| x.sin(), 0.0, std::f64::consts::PI, 1e-12, 1e-12).unwrap();
    println!(
        "result = {}, errest = {:e}, nofun = {}, flag = {}",
        res.result, res.errest, res.nofun, res.flag
    );
}
```

### Покретање тестова и примера

```bash
cargo test
cargo run --example spline_demo
cargo run --example quanc8_demo
```

### Извори и лиценца

Алгоритми су засновани на књизи *G. E. Forsythe, M. A. Malcolm, C. B. Moler, Computer Methods for Mathematical Computations, Prentice-Hall, 1977* и изворном коду [Netlib FMM](https://www.netlib.org/fmm/).
Ова Rust имплементација дистрибуира се под [MIT лиценцом](LICENSE).
