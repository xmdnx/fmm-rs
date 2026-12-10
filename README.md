# fmm-rs

[English](#english) | [Srpski](#srpski)

---

## English

Pure Rust implementation of the classic **FMM** numerical methods library (*George E. Forsythe, Michael A. Malcolm, Cleve B. Moler — "Computer Methods for Mathematical Computations"*, 1977) with zero external dependencies.

Based on the original Fortran sources from [Netlib FMM](https://www.netlib.org/fmm/), with each routine verified against `gfortran` reference outputs to `f64` machine precision.

### Installation

Add this to your project's `Cargo.toml`:

```toml
[dependencies]
fmm-rs = { git = "https://github.com/xmdnx/fmm-rs", branch = "main" }
```

### Library Status

| FMM Routine | Description | Status |
|---|---|---|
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

## Srpski

Implementacija klasične biblioteke numeričkih metoda **FMM** (*George E. Forsythe, Michael A. Malcolm, Cleve B. Moler — "Computer Methods for Mathematical Computations"*, 1977) u čistom Rust-u bez spoljašnjih zavisnosti.

Zasnovano na originalnom Fortran izvornom kodu iz arhive [Netlib FMM](https://www.netlib.org/fmm/), pri čemu se svaka metoda verifikuje u odnosu na referencu (`gfortran`) do mašinske preciznosti (`f64`).

### Instalacija

Dodajte u `Cargo.toml` vašeg projekta:

```toml
[dependencies]
fmm-rs = { git = "https://github.com/xmdnx/fmm-rs", branch = "main" }
```

### Sadržaj biblioteke

| Metoda FMM | Namena | Status |
|---|---|---|
| `spline` / `seval` | Kubna splajn interpolacija (*not-a-knot*) | Gotovo |
| `quanc8` | Adaptivna Njutn–Kotesova kvadratura 8. reda | Gotovo |
| `decomp` / `solve` | LU dekompozicija, procena broja uslovljenosti `cond`, rešavanje SLAJ | U planu |
| `rkf45` | Rešavanje sistema ODJ metodom Runge–Kuta–Felberg 4–5. reda | U planu |
| `zeroin` | Pronalaženje korena funkcije na intervalu (Brentova metoda) | U planu |
| `fmin` | Pronalaženje minimuma funkcije na intervalu (Brentova metoda) | U planu |
| `svd` | Singularna dekompozicija matrice | U planu |
| `urand` | Generator uniformnih pseudoslučajnih brojeva | U planu |

### Primeri korišćenja

#### `spline` / `seval`

```rust
use fmm_rs::{CubicSpline, seval, spline};

fn main() {
    let x = [0.0_f64, 0.5, 1.0, 1.5, 2.0];
    let y: Vec<f64> = x.iter().map(|&t| t.sin()).collect();

    let s = CubicSpline::new(&x, &y).unwrap();
    println!("S(0.75) = {}", s.eval(0.75));
    println!("Integral na [0, 2] = {}", s.integrate());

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

### Pokretanje testova i primera

```bash
cargo test
cargo run --example spline_demo
cargo run --example quanc8_demo
```

### Izvori i licenca

Algoritmi su zasnovani na knjizi *G. E. Forsythe, M. A. Malcolm, C. B. Moler, Computer Methods for Mathematical Computations, Prentice-Hall, 1977* i izvornom kodu [Netlib FMM](https://www.netlib.org/fmm/).
Ova Rust implementacija distribuira se pod [MIT licencom](LICENSE).
