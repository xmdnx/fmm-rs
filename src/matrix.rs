use std::error::Error;
use std::fmt;
use std::ops::{Index, IndexMut};

#[derive(Debug, Clone, PartialEq)]
pub enum MatrixError {
    Empty,
    DataLengthMismatch {
        expected: usize,
        actual: usize,
    },
    RaggedRows {
        row: usize,
        expected: usize,
        actual: usize,
    },
    DimensionMismatch {
        lhs: (usize, usize),
        rhs: (usize, usize),
    },
    NonSquare {
        rows: usize,
        cols: usize,
    },
    NonFiniteInput,
}

impl fmt::Display for MatrixError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "matrix dimensions must be non-zero"),
            Self::DataLengthMismatch { expected, actual } => {
                write!(f, "expected {expected} elements, got {actual}")
            }
            Self::RaggedRows {
                row,
                expected,
                actual,
            } => {
                write!(f, "row {row} has length {actual}, expected {expected}")
            }
            Self::DimensionMismatch { lhs, rhs } => {
                write!(
                    f,
                    "incompatible dimensions: ({}, {}) and ({}, {})",
                    lhs.0, lhs.1, rhs.0, rhs.1
                )
            }
            Self::NonSquare { rows, cols } => {
                write!(f, "expected a square matrix, got {rows}x{cols}")
            }
            Self::NonFiniteInput => {
                write!(f, "matrix entries must be finite")
            }
        }
    }
}

impl Error for MatrixError {}

#[derive(Debug, Clone, PartialEq)]
pub struct Matrix {
    rows: usize,
    cols: usize,
    data: Vec<f64>,
}

impl Matrix {
    pub fn zeros(rows: usize, cols: usize) -> Result<Self, MatrixError> {
        if rows == 0 || cols == 0 {
            return Err(MatrixError::Empty);
        }
        Ok(Self {
            rows,
            cols,
            data: vec![0.0; rows * cols],
        })
    }

    pub fn identity(n: usize) -> Result<Self, MatrixError> {
        let mut m = Self::zeros(n, n)?;
        for i in 0..n {
            m[(i, i)] = 1.0;
        }
        Ok(m)
    }

    pub fn from_vec(rows: usize, cols: usize, data: Vec<f64>) -> Result<Self, MatrixError> {
        if rows == 0 || cols == 0 {
            return Err(MatrixError::Empty);
        }
        let expected = rows * cols;
        if data.len() != expected {
            return Err(MatrixError::DataLengthMismatch {
                expected,
                actual: data.len(),
            });
        }
        if data.iter().any(|v| !v.is_finite()) {
            return Err(MatrixError::NonFiniteInput);
        }
        Ok(Self { rows, cols, data })
    }

    pub fn from_rows<R: AsRef<[f64]>>(rows: &[R]) -> Result<Self, MatrixError> {
        let nrows = rows.len();
        if nrows == 0 {
            return Err(MatrixError::Empty);
        }
        let ncols = rows[0].as_ref().len();
        if ncols == 0 {
            return Err(MatrixError::Empty);
        }
        let mut data = Vec::with_capacity(nrows * ncols);
        for (i, r) in rows.iter().enumerate() {
            let slice = r.as_ref();
            if slice.len() != ncols {
                return Err(MatrixError::RaggedRows {
                    row: i,
                    expected: ncols,
                    actual: slice.len(),
                });
            }
            if slice.iter().any(|v| !v.is_finite()) {
                return Err(MatrixError::NonFiniteInput);
            }
            data.extend_from_slice(slice);
        }
        Ok(Self {
            rows: nrows,
            cols: ncols,
            data,
        })
    }

    pub fn from_fn<F>(rows: usize, cols: usize, mut f: F) -> Result<Self, MatrixError>
    where
        F: FnMut(usize, usize) -> f64,
    {
        if rows == 0 || cols == 0 {
            return Err(MatrixError::Empty);
        }
        let mut data = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            for j in 0..cols {
                let val = f(i, j);
                if !val.is_finite() {
                    return Err(MatrixError::NonFiniteInput);
                }
                data.push(val);
            }
        }
        Ok(Self { rows, cols, data })
    }

    pub fn rows(&self) -> usize {
        self.rows
    }

    pub fn cols(&self) -> usize {
        self.cols
    }

    pub fn shape(&self) -> (usize, usize) {
        (self.rows, self.cols)
    }

    pub fn is_square(&self) -> bool {
        self.rows == self.cols
    }

    pub fn as_slice(&self) -> &[f64] {
        &self.data
    }

    pub fn as_mut_slice(&mut self) -> &mut [f64] {
        &mut self.data
    }

    pub fn get(&self, row: usize, col: usize) -> Option<f64> {
        if row < self.rows && col < self.cols {
            Some(self.data[row * self.cols + col])
        } else {
            None
        }
    }

    pub fn row(&self, row: usize) -> &[f64] {
        let start = row * self.cols;
        &self.data[start..start + self.cols]
    }

    pub fn col(&self, col: usize) -> Vec<f64> {
        assert!(col < self.cols, "column index {col} out of bounds");
        (0..self.rows).map(|i| self[(i, col)]).collect()
    }

    pub fn swap_rows(&mut self, r1: usize, r2: usize) {
        assert!(r1 < self.rows && r2 < self.rows, "row index out of bounds");
        if r1 == r2 {
            return;
        }
        let c = self.cols;
        let (first, second) = if r1 < r2 { (r1, r2) } else { (r2, r1) };
        let (left, right) = self.data.split_at_mut(second * c);
        left[first * c..(first + 1) * c].swap_with_slice(&mut right[..c]);
    }

    pub fn transpose(&self) -> Self {
        let mut out = vec![0.0; self.rows * self.cols];
        for i in 0..self.rows {
            for j in 0..self.cols {
                out[j * self.rows + i] = self.data[i * self.cols + j];
            }
        }
        Self {
            rows: self.cols,
            cols: self.rows,
            data: out,
        }
    }

    pub fn add(&self, rhs: &Self) -> Result<Self, MatrixError> {
        if self.shape() != rhs.shape() {
            return Err(MatrixError::DimensionMismatch {
                lhs: self.shape(),
                rhs: rhs.shape(),
            });
        }
        let data = self
            .data
            .iter()
            .zip(&rhs.data)
            .map(|(&a, &b)| a + b)
            .collect();
        Ok(Self {
            rows: self.rows,
            cols: self.cols,
            data,
        })
    }

    pub fn sub(&self, rhs: &Self) -> Result<Self, MatrixError> {
        if self.shape() != rhs.shape() {
            return Err(MatrixError::DimensionMismatch {
                lhs: self.shape(),
                rhs: rhs.shape(),
            });
        }
        let data = self
            .data
            .iter()
            .zip(&rhs.data)
            .map(|(&a, &b)| a - b)
            .collect();
        Ok(Self {
            rows: self.rows,
            cols: self.cols,
            data,
        })
    }

    pub fn scale(&self, factor: f64) -> Result<Self, MatrixError> {
        if !factor.is_finite() {
            return Err(MatrixError::NonFiniteInput);
        }
        let data = self.data.iter().map(|&a| a * factor).collect();
        Ok(Self {
            rows: self.rows,
            cols: self.cols,
            data,
        })
    }

    pub fn mul_vec(&self, x: &[f64]) -> Result<Vec<f64>, MatrixError> {
        if self.cols != x.len() {
            return Err(MatrixError::DimensionMismatch {
                lhs: self.shape(),
                rhs: (x.len(), 1),
            });
        }
        if x.iter().any(|v| !v.is_finite()) {
            return Err(MatrixError::NonFiniteInput);
        }
        let mut out = vec![0.0; self.rows];
        for (i, slot) in out.iter_mut().enumerate() {
            let row = self.row(i);
            let mut sum = 0.0;
            for (&a, &b) in row.iter().zip(x) {
                sum += a * b;
            }
            *slot = sum;
        }
        Ok(out)
    }

    pub fn mul(&self, rhs: &Self) -> Result<Self, MatrixError> {
        if self.cols != rhs.rows {
            return Err(MatrixError::DimensionMismatch {
                lhs: self.shape(),
                rhs: rhs.shape(),
            });
        }
        let mut data = vec![0.0; self.rows * rhs.cols];
        for i in 0..self.rows {
            for k in 0..self.cols {
                let aik = self[(i, k)];
                let rhs_row = rhs.row(k);
                let out_row = &mut data[i * rhs.cols..(i + 1) * rhs.cols];
                for j in 0..rhs.cols {
                    out_row[j] += aik * rhs_row[j];
                }
            }
        }
        Ok(Self {
            rows: self.rows,
            cols: rhs.cols,
            data,
        })
    }

    pub fn norm_inf(&self) -> f64 {
        let mut max_sum = 0.0_f64;
        for i in 0..self.rows {
            let row_sum: f64 = self.row(i).iter().map(|v| v.abs()).sum();
            if row_sum > max_sum {
                max_sum = row_sum;
            }
        }
        max_sum
    }

    pub fn norm_one(&self) -> f64 {
        let mut max_sum = 0.0_f64;
        for j in 0..self.cols {
            let col_sum: f64 = (0..self.rows).map(|i| self[(i, j)].abs()).sum();
            if col_sum > max_sum {
                max_sum = col_sum;
            }
        }
        max_sum
    }

    pub fn norm_frobenius(&self) -> f64 {
        self.data.iter().map(|v| v * v).sum::<f64>().sqrt()
    }
}

impl Index<(usize, usize)> for Matrix {
    type Output = f64;

    fn index(&self, (row, col): (usize, usize)) -> &Self::Output {
        assert!(
            row < self.rows && col < self.cols,
            "index ({row}, {col}) out of bounds for {}x{} matrix",
            self.rows,
            self.cols
        );
        &self.data[row * self.cols + col]
    }
}

impl IndexMut<(usize, usize)> for Matrix {
    fn index_mut(&mut self, (row, col): (usize, usize)) -> &mut Self::Output {
        assert!(
            row < self.rows && col < self.cols,
            "index ({row}, {col}) out of bounds for {}x{} matrix",
            self.rows,
            self.cols
        );
        &mut self.data[row * self.cols + col]
    }
}

impl fmt::Display for Matrix {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for i in 0..self.rows {
            write!(f, "[")?;
            for j in 0..self.cols {
                if j > 0 {
                    write!(f, ", ")?;
                }
                write!(f, "{:12.6}", self[(i, j)])?;
            }
            writeln!(f, "]")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constructs_and_validates() {
        assert_eq!(Matrix::zeros(0, 3), Err(MatrixError::Empty));
        assert_eq!(
            Matrix::from_vec(2, 2, vec![1.0, 2.0, 3.0]),
            Err(MatrixError::DataLengthMismatch {
                expected: 4,
                actual: 3,
            })
        );
        assert_eq!(
            Matrix::from_rows(&[&[1.0, 2.0][..], &[3.0][..]]),
            Err(MatrixError::RaggedRows {
                row: 1,
                expected: 2,
                actual: 1,
            })
        );
        assert_eq!(
            Matrix::from_vec(1, 2, vec![1.0, f64::NAN]),
            Err(MatrixError::NonFiniteInput)
        );
    }

    #[test]
    fn operations_and_norms() {
        let a = Matrix::from_rows(&[[1.0, -2.0, 3.0], [4.0, 5.0, -6.0]]).unwrap();
        let b = Matrix::from_rows(&[[7.0, 8.0], [9.0, 10.0], [11.0, 12.0]]).unwrap();

        let prod = a.mul(&b).unwrap();
        assert_eq!(prod.shape(), (2, 2));
        assert_eq!(prod[(0, 0)], 22.0);
        assert_eq!(prod[(0, 1)], 24.0);
        assert_eq!(prod[(1, 0)], 7.0);
        assert_eq!(prod[(1, 1)], 10.0);

        let v = a.mul_vec(&[1.0, 2.0, 3.0]).unwrap();
        assert_eq!(v, vec![6.0, -4.0]);

        assert_eq!(a.norm_inf(), 15.0);
        assert_eq!(a.norm_one(), 9.0);
        assert!((a.norm_frobenius() - 91.0_f64.sqrt()).abs() < 1e-14);

        let at = a.transpose();
        assert_eq!(at.shape(), (3, 2));
        assert_eq!(at[(2, 1)], -6.0);

        let mut id = Matrix::identity(3).unwrap();
        id.swap_rows(0, 2);
        assert_eq!(id.row(0), &[0.0, 0.0, 1.0]);
        assert_eq!(id.row(2), &[1.0, 0.0, 0.0]);
    }
}
