# fmm-rs

Реализация классической библиотеки численных методов **FMM** (*George E. Forsythe, Michael A. Malcolm, Cleve B. Moler — «Computer Methods for Mathematical Computations», 1977*) на чистом Rust без внешних зависимостей.

За основу взяты оригинальные Fortran-исходники из архива [Netlib FMM](https://www.netlib.org/fmm/), а каждый метод сверяется с эталоном (`gfortran`) до машинной точности (`f64`).

## Подключение

Добавьте в `Cargo.toml` вашего проекта:

```toml
[dependencies]
fmm-rs = { git = "https://github.com/xmdnx/fmm-rs", branch = "f7ntan1l" }
```

## Состав библиотеки

| Метод FMM | Назначение | Статус |
|---|---|---|
| `spline` / `seval` | Кубическая сплайн-интерполяция (*not-a-knot*) | Готово |
| `quanc8` | Адаптивная квадратура Ньютона–Котеса 8-го порядка | Готово |
| `decomp` / `solve` | LU-разложение, оценка числа обусловленности `cond`, решение СЛАУ | В планах |
| `rkf45` | Решение систем ОДУ методом Рунге–Кутты–Фельберга 4–5 порядка | В планах |
| `zeroin` | Поиск корня функции на отрезке (метод Брента) | В планах |
| `fmin` | Поиск минимума функции на отрезке (метод Брента) | В планах |
| `svd` | Сингулярное разложение матрицы | В планах |
| `urand` | Генератор равномерных псевдослучайных чисел | В планах |

## Пример использования (`spline` / `seval`)

```rust
use fmm_rs::{CubicSpline, seval, spline};

fn main() {
    let x = [0.0_f64, 0.5, 1.0, 1.5, 2.0];
    let y: Vec<f64> = x.iter().map(|&t| t.sin()).collect();

    // Идиоматичный Rust-интерфейс
    let s = CubicSpline::new(&x, &y).unwrap();
    println!("S(0.75) = {}", s.eval(0.75));
    println!("Интеграл S(x) на [0, 2] = {}", s.integrate());

    // Классический интерфейс FMM
    let (b, c, d) = spline(&x, &y).unwrap();
    println!("seval(0.75) = {}", seval(0.75, &x, &y, &b, &c, &d));
}
```

## Пример использования (`quanc8`)

```rust
use fmm_rs::quanc8;

fn main() {
    let res = quanc8(|x| x.sin(), 0.0, std::f64::consts::PI, 1e-12, 1e-12).unwrap();
    println!("result = {}, errest = {:e}, nofun = {}, flag = {}", res.result, res.errest, res.nofun, res.flag);
}
```

## Запуск тестов и примеров

```bash
cargo test
cargo run --example spline_demo
cargo run --example quanc8_demo
cargo doc --open
```

## Источники и лицензия

Алгоритмы основаны на книге *G. E. Forsythe, M. A. Malcolm, C. B. Moler, Computer Methods for Mathematical Computations, Prentice-Hall, 1977* и исходном коде [Netlib FMM](https://www.netlib.org/fmm/).
Код данной Rust-реализации распространяется под лицензией [MIT](LICENSE).
