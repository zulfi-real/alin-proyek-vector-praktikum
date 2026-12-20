pub const EPS: f64 = 1e-6;

#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NonHomogenSolution {
    Unique(Vec<f64>),
    Infinite,
    Inconsistent,
}
#[derive(Clone, Debug, PartialEq)]
pub enum HomogenSolution {
    TrivialOnly,
    NonTrivial(Vec<f64>),
}

impl Matrix {
    pub fn new(rows: usize, cols: usize, data: Vec<f64>) -> Self {
        assert_eq!(rows.checked_mul(cols), Some(data.len()));
        Self { rows, cols, data }
    }
    pub fn get(&self, row: usize, col: usize) -> f64 {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col]
    }
    pub fn set(&mut self, row: usize, col: usize, value: f64) {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col] = value;
    }
    pub fn multiply(&self, rhs: &Matrix) -> Option<Matrix> {
        // A (m x n) * B (n x p) hanya terdefinisi jika kolom A = baris B.
        if self.cols != rhs.rows {
            return None;
        }
        let mut out = Matrix::new(self.rows, rhs.cols, vec![0.0; self.rows * rhs.cols]);
        for i in 0..self.rows {
            for j in 0..rhs.cols {
                let sum: f64 = (0..self.cols).map(|k| self.get(i, k) * rhs.get(k, j)).sum();
                out.set(i, j, sum);
            }
        }
        Some(out)
    }
    pub fn transpose(&self) -> Matrix {
        let mut out = Matrix::new(self.cols, self.rows, vec![0.0; self.data.len()]);
        for i in 0..self.rows {
            for j in 0..self.cols {
                out.set(j, i, self.get(i, j));
            }
        }
        out
    }
    pub fn det_obe(&self) -> Option<f64> {
        if self.rows != self.cols {
            return None;
        }
        let n = self.rows;
        let mut m = self.to_rows();
        let mut det = 1.0;
        for c in 0..n {
            // Pivot parsial: ambil baris dengan |nilai| terbesar pada kolom c.
            let p = (c..n).max_by(|&x, &y| m[x][c].abs().total_cmp(&m[y][c].abs()))?;
            if m[p][c].abs() <= EPS {
                return Some(0.0); // singular
            }
            if p != c {
                m.swap(p, c);
                det = -det; // setiap pertukaran baris membalik tanda determinan
            }
            det *= m[c][c];
            for r in c + 1..n {
                let f = m[r][c] / m[c][c];
                for k in c..n {
                    m[r][k] -= f * m[c][k];
                }
            }
        }
        Some(det + 0.0)
    }
    pub fn inverse_gauss_jordan(&self) -> Option<Matrix> {
        if self.rows != self.cols {
            return None;
        }
        let n = self.rows;
        // Matriks augmented [A | I].
        let mut m = self.to_rows();
        for (i, row) in m.iter_mut().enumerate() {
            row.extend((0..n).map(|j| if i == j { 1.0 } else { 0.0 }));
        }
        let pivots = rref(&mut m, n);
        if pivots.len() < n {
            return None; // singular
        }
        let mut data = Vec::with_capacity(n * n);
        for row in &m {
            data.extend(row[n..].iter().map(|x| x + 0.0));
        }
        Some(Matrix::new(n, n, data))
    }
    pub fn rank_and_nullity(&self) -> (usize, usize) {
        let mut m = self.to_rows();
        let rank = rref(&mut m, self.cols).len();
        (rank, self.cols - rank) // teorema rank-nulitas
    }

    fn to_rows(&self) -> Vec<Vec<f64>> {
        (0..self.rows)
            .map(|i| self.data[i * self.cols..(i + 1) * self.cols].to_vec())
            .collect()
    }
}

/// Reduksi baris ke bentuk eselon tereduksi (Gauss-Jordan). Pivot hanya dicari
/// pada `ncols` kolom pertama; kolom sisanya (mis. ruas kanan atau matriks
/// identitas) ikut terkena operasi baris. Mengembalikan indeks kolom pivot.
fn rref(m: &mut [Vec<f64>], ncols: usize) -> Vec<usize> {
    let rows = m.len();
    let mut pivots = Vec::new();
    let mut r = 0;
    for c in 0..ncols {
        if r >= rows {
            break;
        }
        let Some(p) = (r..rows).max_by(|&x, &y| m[x][c].abs().total_cmp(&m[y][c].abs())) else {
            break;
        };
        if m[p][c].abs() <= EPS {
            continue; // tidak ada pivot di kolom ini (variabel bebas)
        }
        m.swap(p, r);
        let d = m[r][c];
        for x in m[r].iter_mut() {
            *x /= d;
        }
        for i in 0..rows {
            if i != r {
                let f = m[i][c];
                if f != 0.0 {
                    let pivot_row = m[r].clone();
                    for (x, y) in m[i].iter_mut().zip(&pivot_row) {
                        *x -= f * y;
                    }
                }
            }
        }
        pivots.push(c);
        r += 1;
    }
    pivots
}

pub fn solve_spl_non_homogen(a: &Matrix, b: &[f64]) -> NonHomogenSolution {
    if b.len() != a.rows {
        return NonHomogenSolution::Inconsistent;
    }
    // Matriks augmented [A | b].
    let mut m = a.to_rows();
    for (row, &bi) in m.iter_mut().zip(b) {
        row.push(bi);
    }
    let pivots = rref(&mut m, a.cols);
    // Baris [0 ... 0 | c] dengan c != 0 berarti sistem tidak konsisten.
    if m.iter()
        .any(|row| row[..a.cols].iter().all(|x| x.abs() <= EPS) && row[a.cols].abs() > EPS)
    {
        return NonHomogenSolution::Inconsistent;
    }
    if pivots.len() < a.cols {
        return NonHomogenSolution::Infinite; // ada variabel bebas
    }
    NonHomogenSolution::Unique((0..a.cols).map(|i| m[i][a.cols] + 0.0).collect())
}

pub fn solve_spl_homogen(a: &Matrix) -> HomogenSolution {
    let mut m = a.to_rows();
    let pivots = rref(&mut m, a.cols);
    let Some(free) = (0..a.cols).find(|c| !pivots.contains(c)) else {
        return HomogenSolution::TrivialOnly;
    };
    // Variabel bebas pertama = 1, variabel bebas lain = 0, variabel pivot dari RREF.
    let mut v = vec![0.0; a.cols];
    v[free] = 1.0;
    for (row, &pc) in pivots.iter().enumerate() {
        v[pc] = -m[row][free] + 0.0;
    }
    HomogenSolution::NonTrivial(v)
}

pub fn cross_product_3d(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests;
