pub const EPS: f64 = 1e-6;

pub type Mat2 = [[f64; 2]; 2];
pub type Vec3 = [f64; 3];

// For Linear transformation
fn dot3(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

// For Matrix operator
fn mul2(x: Mat2, y: Mat2) -> Mat2 {
    let mut out = [[0.0; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            out[i][j] = x[i][0] * y[0][j] + x[i][1] * y[1][j];
        }
    }
    out
}

/// PROGRAM 8 (Minggu 10): Periksa syarat subruang pada sampel.
///
/// `in_set` adalah aturan keanggotaan himpunan bagian dari R^3.
/// Kembalikan `true` hanya jika ketiga syarat terpenuhi pada sampel:
/// 1. vektor nol anggota himpunan,
/// 2. untuk setiap pasangan sampel yang anggota, u + v juga anggota,
/// 3. untuk setiap skalar dan sampel yang anggota, k * u juga anggota.
///
/// Sampel yang bukan anggota diabaikan. Skalar `NaN` atau ±∞ membuat hasil `false`.
/// Hasil `true` hanya berlaku untuk sampel yang diperiksa.
pub fn is_subspace_under_samples(
    in_set: impl Fn(Vec3) -> bool,
    samples: &[Vec3],
    scalars: &[f64],
) -> bool {
    // Skalar tak berhingga atau NaN tidak bermakna: hasil selalu false
    if scalars.iter().any(|k| !k.is_finite()) {
        return false;
    }
    // Syarat 1: vektor nol harus anggota
    if !in_set([0.0; 3]) {
        return false;
    }
    // Hanya sampel yang anggota himpunan yang diperiksa.
    let members: Vec<Vec3> = samples.iter().copied().filter(|&u| in_set(u)).collect();
    // Syarat 2: u + v anggota untuk setiap pasangan anggota (termasuk u + u)
    let closed_add = members.iter().all(|&u| {
        members
            .iter()
            .all(|&v| in_set([u[0] + v[0], u[1] + v[1], u[2] + v[2]]))
    });
    // Syarat 3: k * u anggota untuk setiap skalar dan setiap anggota
    let closed_scale = scalars
        .iter()
        .all(|&k| members.iter().all(|&u| in_set([k * u[0], k * u[1], k * u[2]])));
    closed_add && closed_scale
}

/// PROGRAM 10 (Minggu 12): Ortogonalisasi dan normalisasi Gram-Schmidt di R^3.
///
/// Kembalikan `[e1, e2, e3]` yang ortonormal dan menjangkau ruang yang sama
/// dengan vektor input, dengan `e1` sejajar `v1` dan `span(e1, e2) = span(v1, v2)`.
/// Tanda tiap vektor basis bebas.
/// Kembalikan `None` jika ada residual yang normanya <= EPS atau ada masukan
/// yang tidak berhingga.
pub fn gram_schmidt_3d(v1: Vec3, v2: Vec3, v3: Vec3) -> Option<[Vec3; 3]> {
    if [v1, v2, v3].iter().flatten().any(|x| !x.is_finite()) {
        return None;
    }
    let mut basis: Vec<Vec3> = Vec::with_capacity(3);
    for v in [v1, v2, v3] {
        // Kurangi proyeksi v pada setiap basis ortonormal yang sudah ada
        let mut r = v;
        for e in &basis {
            let c = dot3(r, *e); // Modified Gram-Schmidt
            for i in 0..3 {
                r[i] -= c * e[i];
            }
        }
        let norm = dot3(r, r).sqrt();
        // Residual nol berarti vektor bergantung linear pada sebelumnya
        if !norm.is_finite() || norm <= EPS {
            return None;
        }
        basis.push([r[0] / norm, r[1] / norm, r[2] / norm]);
    }
    Some([basis[0], basis[1], basis[2]])
}

/// PROGRAM 11 (Minggu 13): Transformasi linear pada vektor, T(v) = A v.
///
/// `col0` dan `col1` adalah kolom pertama dan kedua dari A.
pub fn apply_linear_transform(col0: [f64; 2], col1: [f64; 2], v: [f64; 2]) -> [f64; 2] {
    // A v adalah kombinasi linear kolom-kolom A dengan komponen v sebagai bobot.
    [
        col0[0] * v[0] + col1[0] * v[1],
        col0[1] * v[0] + col1[1] * v[1],
    ]
}

/// Transformasi linear pada ruang matriks 2 x 2, T(M) = A M B.
///
/// `a`, `m`, `b` disimpan baris per baris: `a[0]` adalah baris pertama A.
/// Perkalian dari kiri (A) dan dari kanan (B) keduanya diterapkan.
pub fn apply_matrix_operator(a: Mat2, m: Mat2, b: Mat2) -> Mat2 {
    let am = mul2(a, m);
    mul2(am, b)
}

/// MINGGU 14: Nilai eigen matriks 2 x 2 dari persamaan karakteristik.
///
/// `det(A - lambda I) = lambda^2 - tr(A) lambda + det(A) = 0`.
/// Kembalikan `Some((kecil, besar))` terurut menaik. Diskriminan dalam toleransi
/// EPS dianggap nol. Kembalikan `None` jika nilai eigen kompleks atau masukan tak hingga.
pub fn eigenvalues_2x2(a: Mat2) -> Option<(f64, f64)> {
    if a.iter().flatten().any(|x| !x.is_finite()) {
        return None;
    }
    let trace = a[0][0] + a[1][1];
    let determinant = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    let mut discriminant = trace * trace - 4.0 * determinant;
    if !trace.is_finite() || !determinant.is_finite() || !discriminant.is_finite() {
        return None;
    }
    if discriminant < -EPS {
        return None;
    }
    if discriminant.abs() <= EPS {
        discriminant = 0.0;
    }
    let root = discriminant.sqrt();
    let values = ((trace - root) / 2.0, (trace + root) / 2.0);
    if values.0.is_finite() && values.1.is_finite() {
        Some(values)
    } else {
        None
    }
}

/// MINGGU 14: Satu vektor basis ruang eigen untuk `lambda`, yaitu penyelesaian
/// tak nol dari `(A - lambda I) x = 0`.
///
/// Kembalikan `None` jika `lambda` bukan nilai eigen dari A.
/// Kelipatan skalar tak nol dari vektor eigen juga merupakan jawaban yang benar.
pub fn eigenspace_basis_2x2(a: Mat2, lambda: f64) -> Option<[f64; 2]> {
    if !lambda.is_finite() || a.iter().flatten().any(|x| !x.is_finite()) {
        return None;
    }
    let shifted = [
        [a[0][0] - lambda, a[0][1]],
        [a[1][0], a[1][1] - lambda],
    ];
    if shifted.iter().flatten().any(|x| !x.is_finite()) {
        return None;
    }
    let scale = shifted
        .iter()
        .flatten()
        .fold(0.0_f64, |largest, x| largest.max(x.abs()));
    if scale == 0.0 {
        return Some([1.0, 0.0]);
    }
    let normalized = [
        [shifted[0][0] / scale, shifted[0][1] / scale],
        [shifted[1][0] / scale, shifted[1][1] / scale],
    ];
    let row_norms = [
        normalized[0][0].hypot(normalized[0][1]),
        normalized[1][0].hypot(normalized[1][1]),
    ];
    let row = if row_norms[0] >= row_norms[1] {
        normalized[0]
    } else {
        normalized[1]
    };
    let norm = row[0].hypot(row[1]);
    let candidate = [-row[1] / norm, row[0] / norm];
    let residual = (normalized[0][0] * candidate[0] + normalized[0][1] * candidate[1])
        .hypot(normalized[1][0] * candidate[0] + normalized[1][1] * candidate[1]);
    if residual <= EPS {
        Some(candidate)
    } else {
        None
    }
}

/// MINGGU 14: Periksa apakah `v` bukan nol adalah vektor eigen untuk `lambda`.
///
/// Syaratnya `||v|| > EPS` dan `||A v - lambda v|| <= tol * ||v||`.
/// Di atas ambang norma tersebut, toleransi residu bersifat relatif terhadap
/// skala vektor. Kembalikan `false` jika ada masukan yang tidak berhingga
/// atau jika `tol < 0`.
pub fn verify_eigenvector(a: Mat2, lambda: f64, v: [f64; 2], tol: f64) -> bool {
    if !lambda.is_finite()
        || !tol.is_finite()
        || tol < 0.0
        || v.iter().any(|x| !x.is_finite())
        || a.iter().flatten().any(|x| !x.is_finite())
    {
        return false;
    }
    let v_scale = v[0].abs().max(v[1].abs());
    if v_scale == 0.0 {
        return false;
    }
    let scaled_v = [v[0] / v_scale, v[1] / v_scale];
    let scaled_norm = scaled_v[0].hypot(scaled_v[1]);
    if v_scale <= EPS / scaled_norm {
        return false;
    }

    let coefficient_scale = a
        .iter()
        .flatten()
        .fold(lambda.abs(), |largest, x| largest.max(x.abs()));
    if coefficient_scale == 0.0 {
        return true;
    }
    let residual = [
        (a[0][0] / coefficient_scale) * scaled_v[0]
            + (a[0][1] / coefficient_scale) * scaled_v[1]
            - (lambda / coefficient_scale) * scaled_v[0],
        (a[1][0] / coefficient_scale) * scaled_v[0]
            + (a[1][1] / coefficient_scale) * scaled_v[1]
            - (lambda / coefficient_scale) * scaled_v[1],
    ]
    .into_iter()
    .fold(0.0_f64, |sum, x| sum.hypot(x));
    residual <= (tol / coefficient_scale) * scaled_norm
}

#[cfg(test)]
mod tests;
