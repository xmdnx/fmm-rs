# fmm-rs API Reference

[English](#english) | [Српски](#српски)

---

## English

All public items are re-exported at the crate root (`use fmm_rs::...`).

### Unified Error (`fmm_rs::error`)

#### `enum FmmError`
Unified error type implementing `std::error::Error`, `Display`, and `From<...>` for every module error, enabling seamless `?` composition across modules.

- `FmmError::Spline(SplineError)`
- `FmmError::Quanc8(Quanc8Error)`
- `FmmError::Matrix(MatrixError)`

---

### Cubic Spline (`fmm_rs::spline`)

Implements Forsythe–Malcolm–Moler `SPLINE` and `SEVAL` (*not-a-knot* boundary conditions):

$$S(u) = y_i + b_i (u - x_i) + c_i (u - x_i)^2 + d_i (u - x_i)^3, \quad u \in [x_i, x_{i+1}]$$

- For `n == 2`, constructs a linear interpolant (`c = 0`, `d = 0`).
- For `n == 3`, constructs an exact parabola (`d = 0`).
- For `n >= 4`, third derivatives at endpoints are estimated from divided differences (*not-a-knot*).

#### `struct CubicSpline`
Safe wrapper storing knots `(x, y)` together with coefficients `(b, c, d)`.

| Method | Signature | Description |
|---|---|---|
| `CubicSpline::new` | `(x: &[f64], y: &[f64]) -> Result<Self, SplineError>` | Builds the cubic spline; validates lengths, finiteness, `n >= 2`, and strict ordering `x[i] < x[i+1]`. |
| `eval` | `(&self, u: f64) -> f64` | Evaluates $S(u)$ using Horner's rule. Extrapolates with segment `0` when `u < x[0]` and endpoint `n - 1` when `u >= x[n - 1]`. |
| `derivative` | `(&self, u: f64) -> f64` | Evaluates $S'(u)$. |
| `second_derivative` | `(&self, u: f64) -> f64` | Evaluates $S''(u)$. |
| `integrate` | `(&self) -> f64` | Computes the exact analytical integral $\int_{x_0}^{x_{n-1}} S(x)\,dx$. |
| `len`, `is_empty` | `(&self) -> usize` / `bool` | Number of knots `n`. |
| `x`, `y`, `b`, `c`, `d` | `(&self) -> &[f64]` | Read-only slices of knots and polynomial coefficients ($b_i = S'(x_i)$, $c_i = S''(x_i)/2$, $d_i = S'''(x_i)/6$). |

#### Classic Functions
- `spline(x: &[f64], y: &[f64]) -> Result<SplineCoeffs, SplineError>` — returns `(b, c, d)` vectors (`type SplineCoeffs = (Vec<f64>, Vec<f64>, Vec<f64>)`).
- `seval(u: f64, x: &[f64], y: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> f64` — evaluates spline at `u` via binary search + Horner's rule. Panics if slices are empty or have mismatched lengths.

#### `enum SplineError`
- `LengthMismatch { x_len, y_len }`
- `TooFewPoints(usize)`
- `NonIncreasingKnots { index, prev, next }`
- `NonFiniteInput`

---

### Adaptive Quadrature (`fmm_rs::quanc8`)

Implements Forsythe–Malcolm–Moler `QUANC8`: adaptive 8-panel (9-node) closed Newton–Cotes quadrature with Richardson extrapolation (`cor11 = qdiff / 1023`). Exact for polynomials up to degree 9.

#### `fn quanc8`
```rust
pub fn quanc8<F>(
    fun: F,
    a: f64,
    b: f64,
    abserr: f64,
    relerr: f64,
) -> Result<Quanc8Result, Quanc8Error>
where
    F: FnMut(f64) -> f64
```
- Supports `b < a` (sign reverses) and `a == b` (returns `0.0` with `nofun = 0`).
- Uses the less stringent of `abserr` and `relerr * |area|`.

#### `struct Quanc8Result`
| Field / Method | Type | Description |
|---|---|---|
| `result` | `f64` | Approximate value of $\int_a^b f(x)\,dx$. |
| `errest` | `f64` | Estimated magnitude of absolute error. |
| `nofun` | `usize` | Number of integrand evaluations (soft cap `5000`). |
| `flag` | `f64` | Reliability indicator in FMM `xxx.yyy` format: `0.0` = full convergence; integer part `xxx` = number of subintervals that hit max subdivision depth (`30`); fractional part `0.yyy` = fraction of interval remaining when `nofun` limit was approached. |
| `is_converged(&self)` | `bool` | Returns `true` when `flag == 0.0`. |

#### `enum Quanc8Error`
- `NonFiniteBounds { a, b }`
- `InvalidTolerance { abserr, relerr }`

---

### Dense Matrix (`fmm_rs::matrix`)

Row-major dense `f64` matrix used across linear algebra modules (`decomp` / `solve`, `svd`).

#### `struct Matrix`
Supports `Index<(usize, usize)>`, `IndexMut<(usize, usize)>` (`a[(row, col)]`), and `Display`.

| Method | Signature | Description |
|---|---|---|
| `Matrix::zeros` | `(rows: usize, cols: usize) -> Result<Self, MatrixError>` | Zero-filled `rows x cols` matrix. |
| `Matrix::identity` | `(n: usize) -> Result<Self, MatrixError>` | `n x n` identity matrix. |
| `Matrix::from_vec` | `(rows: usize, cols: usize, data: Vec<f64>) -> Result<Self, MatrixError>` | Builds from row-major flat vector. |
| `Matrix::from_rows` | `<R: AsRef<[f64]>>(rows: &[R]) -> Result<Self, MatrixError>` | Builds from slice of equal-length rows. |
| `Matrix::from_fn` | `<F: FnMut(usize, usize) -> f64>(rows: usize, cols: usize, f: F) -> Result<Self, MatrixError>` | Builds by element formula `f(row, col)`. |
| `rows`, `cols`, `shape`, `is_square` | `(&self) -> ...` | Dimension metadata. |
| `as_slice`, `as_mut_slice` | `(&self) -> &[f64]` / `&mut [f64]` | Underlying contiguous row-major buffer. |
| `get`, `row`, `col` | `(&self, ...) -> ...` | Checked element access, row slice, owned column vector. |
| `swap_rows` | `(&mut self, r1: usize, r2: usize)` | Swaps two rows in place. |
| `transpose` | `(&self) -> Matrix` | Matrix transpose $A^T$. |
| `add`, `sub`, `mul` | `(&self, rhs: &Matrix) -> Result<Matrix, MatrixError>` | Matrix addition, subtraction, and multiplication. |
| `scale` | `(&self, factor: f64) -> Result<Matrix, MatrixError>` | Scalar multiplication. |
| `mul_vec` | `(&self, x: &[f64]) -> Result<Vec<f64>, MatrixError>` | Matrix–vector product $Ax$. |
| `norm_inf` | `(&self) -> f64` | Infinity norm $\max_i \sum_j \|a_{ij}\|$. |
| `norm_one` | `(&self) -> f64` | 1-norm $\max_j \sum_i \|a_{ij}\|$. |
| `norm_frobenius` | `(&self) -> f64` | Frobenius norm $\sqrt{\sum_{i,j} a_{ij}^2}$. |

#### `enum MatrixError`
- `Empty`
- `DimensionsOverflow { rows, cols }`
- `DataLengthMismatch { expected, actual }`
- `RaggedRows { row, expected, actual }`
- `DimensionMismatch { lhs, rhs }`
- `NonSquare { rows, cols }`
- `NonFiniteInput`

---

## Српски

Сви јавни типови и функције реекспортовани су у корену крејта (`use fmm_rs::...`).

### Обједињена грешка (`fmm_rs::error`)

#### `enum FmmError`
Јединствени тип грешке који имплементира `std::error::Error`, `Display` и `From<...>` за грешку сваког модула, што омогућава једноставно повезивање позива оператором `?`.

- `FmmError::Spline(SplineError)`
- `FmmError::Quanc8(Quanc8Error)`
- `FmmError::Matrix(MatrixError)`

---

### Кубни сплајн (`fmm_rs::spline`)

Имплементира Форсајт–Малколм–Моулер алгоритме `SPLINE` и `SEVAL` са граничним условом *not-a-knot*:

$$S(u) = y_i + b_i (u - x_i) + c_i (u - x_i)^2 + d_i (u - x_i)^3, \quad u \in [x_i, x_{i+1}]$$

- За `n == 2` гради линеарну интерполацију (`c = 0`, `d = 0`).
- За `n == 3` гради тачну параболу (`d = 0`).
- За `n >= 4` трећи изводи на крајевима процењују се помоћу подељених разлика (*not-a-knot*).

#### `struct CubicSpline`
Безбедна структура која чува чворове `(x, y)` заједно са коефицијентима `(b, c, d)`.

| Метода | Потпис | Опис |
|---|---|---|
| `CubicSpline::new` | `(x: &[f64], y: &[f64]) -> Result<Self, SplineError>` | Гради кубни сплајн; проверава дужине, коначност, `n >= 2` и строго растући редослед `x[i] < x[i+1]`. |
| `eval` | `(&self, u: f64) -> f64` | Рачуна $S(u)$ Хорнеровом шемом. Екстраполира сегментом `0` за `u < x[0]` и крајњом тачком `n - 1` за `u >= x[n - 1]`. |
| `derivative` | `(&self, u: f64) -> f64` | Рачуна први извод $S'(u)$. |
| `second_derivative` | `(&self, u: f64) -> f64` | Рачуна други извод $S''(u)$. |
| `integrate` | `(&self) -> f64` | Рачуна тачан аналитички интеграл $\int_{x_0}^{x_{n-1}} S(x)\,dx$. |
| `len`, `is_empty` | `(&self) -> usize` / `bool` | Број чворова `n`. |
| `x`, `y`, `b`, `c`, `d` | `(&self) -> &[f64]` | Срезови чворова и коефицијената ($b_i = S'(x_i)$, $c_i = S''(x_i)/2$, $d_i = S'''(x_i)/6$). |

#### Класичне функције
- `spline(x: &[f64], y: &[f64]) -> Result<SplineCoeffs, SplineError>` — враћа векторе `(b, c, d)` (`type SplineCoeffs = (Vec<f64>, Vec<f64>, Vec<f64>)`).
- `seval(u: f64, x: &[f64], y: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> f64` — рачуна вредност сплајна у тачки `u` бинарном претрагом и Хорнеровом шемом. Паничи ако су низови празни или различитих дужина.

#### `enum SplineError`
- `LengthMismatch { x_len, y_len }`
- `TooFewPoints(usize)`
- `NonIncreasingKnots { index, prev, next }`
- `NonFiniteInput`

---

### Адаптивна квадратура (`fmm_rs::quanc8`)

Имплементира Форсајт–Малколм–Моулер алгоритам `QUANC8`: адаптивну затворену 8-интервалну (9-чворну) Њутн–Котесову квадратуру са Ричардсоновом екстраполацијом (`cor11 = qdiff / 1023`). Тачна је за полиноме до 9. степена.

#### `fn quanc8`
```rust
pub fn quanc8<F>(
    fun: F,
    a: f64,
    b: f64,
    abserr: f64,
    relerr: f64,
) -> Result<Quanc8Result, Quanc8Error>
where
    F: FnMut(f64) -> f64
```
- Подржава `b < a` (знак се обрће) и `a == b` (враћа `0.0` са `nofun = 0`).
- Користи мање строг од два критеријума: `abserr` или `relerr * |area|`.

#### `struct Quanc8Result`
| Поље / Метода | Тип | Опис |
|---|---|---|
| `result` | `f64` | Приближна вредност интеграла $\int_a^b f(x)\,dx$. |
| `errest` | `f64` | Процена апсолутне грешке. |
| `nofun` | `usize` | Број израчунавања подинтегралне функције (гранична вредност `5000`). |
| `flag` | `f64` | Индикатор поузданости у FMM формату `xxx.yyy`: `0.0` = потпуна конвергенција; цели део `xxx` = број подинтервала који су достигли максималну дубину дељења (`30`); разломљени део `0.yyy` = удео преосталог интервала при приближавању лимиту `nofun`. |
| `is_converged(&self)` | `bool` | Враћа `true` када је `flag == 0.0`. |

#### `enum Quanc8Error`
- `NonFiniteBounds { a, b }`
- `InvalidTolerance { abserr, relerr }`

---

### Густа матрица (`fmm_rs::matrix`)

Густа `f64` матрица у row-major формату, предвиђена за модуле линеарне алгебре (`decomp` / `solve`, `svd`).

#### `struct Matrix`
Подржава `Index<(usize, usize)>`, `IndexMut<(usize, usize)>` (`a[(row, col)]`) и `Display`.

| Метода | Потпис | Опис |
|---|---|---|
| `Matrix::zeros` | `(rows: usize, cols: usize) -> Result<Self, MatrixError>` | Нула-матрица димензија `rows x cols`. |
| `Matrix::identity` | `(n: usize) -> Result<Self, MatrixError>` | Јединична матрица димензија `n x n`. |
| `Matrix::from_vec` | `(rows: usize, cols: usize, data: Vec<f64>) -> Result<Self, MatrixError>` | Конструкција из равног row-major вектора. |
| `Matrix::from_rows` | `<R: AsRef<[f64]>>(rows: &[R]) -> Result<Self, MatrixError>` | Конструкција из низа редова исте дужине. |
| `Matrix::from_fn` | `<F: FnMut(usize, usize) -> f64>(rows: usize, cols: usize, f: F) -> Result<Self, MatrixError>` | Конструкција по формули `f(row, col)`. |
| `rows`, `cols`, `shape`, `is_square` | `(&self) -> ...` | Димензије и провера квадратности. |
| `as_slice`, `as_mut_slice` | `(&self) -> &[f64]` / `&mut [f64]` | Приступ унутрашњем row-major низу. |
| `get`, `row`, `col` | `(&self, ...) -> ...` | Безбедан приступ елементу, срез реда, копија колоне. |
| `swap_rows` | `(&mut self, r1: usize, r2: usize)` | Замена два реда у месту. |
| `transpose` | `(&self) -> Matrix` | Транспоновање $A^T$. |
| `add`, `sub`, `mul` | `(&self, rhs: &Matrix) -> Result<Matrix, MatrixError>` | Сабирање, одузимање и множење матрица. |
| `scale` | `(&self, factor: f64) -> Result<Matrix, MatrixError>` | Множење скаларом. |
| `mul_vec` | `(&self, x: &[f64]) -> Result<Vec<f64>, MatrixError>` | Производ матрице и вектора $Ax$. |
| `norm_inf` | `(&self) -> f64` | Бесконачна норма $\max_i \sum_j \|a_{ij}\|$. |
| `norm_one` | `(&self) -> f64` | 1-норма $\max_j \sum_i \|a_{ij}\|$. |
| `norm_frobenius` | `(&self) -> f64` | Фробенијусова норма $\sqrt{\sum_{i,j} a_{ij}^2}$. |

#### `enum MatrixError`
- `Empty`
- `DimensionsOverflow { rows, cols }`
- `DataLengthMismatch { expected, actual }`
- `RaggedRows { row, expected, actual }`
- `DimensionMismatch { lhs, rhs }`
- `NonSquare { rows, cols }`
- `NonFiniteInput`
