//! Bicubic Hermite interpolation on a rectangular grid (spec 01 §3.1).
//!
//! Each node stores `f`, `∂f/∂x`, `∂f/∂y` and `∂²f/∂x∂y` in physical
//! coordinates, so the interpolant is C¹ across cells and across axis segments
//! of different spacing. NaN node data marks "no data"; it propagates to the
//! result of any cell that touches it.

/// Cubic Hermite basis on [0,1]: `(h00, h01, h10, h11)` and their derivatives.
#[inline]
fn basis(t: f64) -> ([f64; 4], [f64; 4]) {
    let t2 = t * t;
    let t3 = t2 * t;
    let h01 = -2.0 * t3 + 3.0 * t2;
    let d00 = 6.0 * t2 - 6.0 * t;
    (
        [1.0 - h01, h01, t3 - 2.0 * t2 + t, t3 - t2],
        [d00, -d00, 3.0 * t2 - 4.0 * t + 1.0, 3.0 * t2 - 2.0 * t],
    )
}

/// A scalar field with Hermite data, stored row-major as `[ix * ny + iy]`.
pub struct Field2 {
    pub ny: usize,
    pub f: Vec<f64>,
    pub fx: Vec<f64>,
    pub fy: Vec<f64>,
    pub fxy: Vec<f64>,
}

impl Field2 {
    /// Value and first derivatives `(f, ∂f/∂x, ∂f/∂y)` in cell `(i, j)` at local
    /// coordinates `(t, u) ∈ [0,1]²`; `dx`, `dy` are the cell widths.
    #[inline]
    pub fn eval(&self, i: usize, j: usize, t: f64, u: f64, dx: f64, dy: f64) -> (f64, f64, f64) {
        let (a, da) = basis(t);
        let (b, db) = basis(u);
        let k00 = i * self.ny + j;
        let corners = [k00, k00 + 1, k00 + self.ny, k00 + self.ny + 1]; // (m, n) = (0,0) (0,1) (1,0) (1,1)
        let (mut v, mut vx, mut vy) = (0.0, 0.0, 0.0);
        for (c, &k) in corners.iter().enumerate() {
            let (m, n) = (c >> 1, c & 1);
            let (f, fx, fy, fxy) = (
                self.f[k],
                self.fx[k] * dx,
                self.fy[k] * dy,
                self.fxy[k] * dx * dy,
            );
            // value-basis index m (0/1), slope-basis index m + 2
            let (am, asl, bn, bsl) = (a[m], a[m + 2], b[n], b[n + 2]);
            let (dam, dasl, dbn, dbsl) = (da[m], da[m + 2], db[n], db[n + 2]);
            v += f * am * bn + fx * asl * bn + fy * am * bsl + fxy * asl * bsl;
            vx += f * dam * bn + fx * dasl * bn + fy * dam * bsl + fxy * dasl * bsl;
            vy += f * am * dbn + fx * asl * dbn + fy * am * dbsl + fxy * asl * dbsl;
        }
        (v, vx / dx, vy / dy)
    }
}

/// Bilinear interpolation of node values stored as `[ix * ny + iy]`.
#[inline]
pub fn bilinear(f: &[f64], ny: usize, i: usize, j: usize, t: f64, u: f64) -> f64 {
    let k = i * ny + j;
    (1.0 - t) * ((1.0 - u) * f[k] + u * f[k + 1]) + t * ((1.0 - u) * f[k + ny] + u * f[k + ny + 1])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A bicubic polynomial is reproduced exactly, including its derivatives.
    #[test]
    fn reproduces_bicubic_polynomials() {
        let f = |x: f64, y: f64| {
            1.0 + 2.0 * x - y + 0.5 * x * y + x * x * y - 0.3 * x * x * x * y * y
                + 0.1 * y * y * y
                + 0.05 * x * x * x * y * y * y
        };
        let fx = |x: f64, y: f64| {
            2.0 + 0.5 * y + 2.0 * x * y - 0.9 * x * x * y * y + 0.15 * x * x * y * y * y
        };
        let fy = |x: f64, y: f64| {
            -1.0 + 0.5 * x + x * x - 0.6 * x * x * x * y + 0.3 * y * y + 0.15 * x * x * x * y * y
        };
        let fxy = |x: f64, y: f64| 0.5 + 2.0 * x - 1.8 * x * x * y + 0.45 * x * x * y * y;
        let xs = [0.3, 1.1, 1.4];
        let ys = [-0.5, 0.2, 2.0, 2.3];
        let mut field = Field2 {
            ny: ys.len(),
            f: vec![],
            fx: vec![],
            fy: vec![],
            fxy: vec![],
        };
        for &x in &xs {
            for &y in &ys {
                field.f.push(f(x, y));
                field.fx.push(fx(x, y));
                field.fy.push(fy(x, y));
                field.fxy.push(fxy(x, y));
            }
        }
        for i in 0..xs.len() - 1 {
            for j in 0..ys.len() - 1 {
                let (dx, dy) = (xs[i + 1] - xs[i], ys[j + 1] - ys[j]);
                for &(t, u) in &[
                    (0.0, 0.0),
                    (1.0, 1.0),
                    (0.37, 0.81),
                    (0.5, 0.5),
                    (0.9, 0.05),
                ] {
                    let (x, y) = (xs[i] + t * dx, ys[j] + u * dy);
                    let (v, vx, vy) = field.eval(i, j, t, u, dx, dy);
                    assert!((v - f(x, y)).abs() < 1e-12, "f at ({x},{y})");
                    assert!(
                        (vx - fx(x, y)).abs() < 1e-11,
                        "fx at ({x},{y}): {vx} vs {}",
                        fx(x, y)
                    );
                    assert!(
                        (vy - fy(x, y)).abs() < 1e-11,
                        "fy at ({x},{y}): {vy} vs {}",
                        fy(x, y)
                    );
                }
            }
        }
    }

    #[test]
    fn nan_nodes_poison_their_cells_only() {
        let mut field = Field2 {
            ny: 3,
            f: vec![1.0; 9],
            fx: vec![0.0; 9],
            fy: vec![0.0; 9],
            fxy: vec![0.0; 9],
        };
        field.f[8] = f64::NAN; // node (2, 2)
        assert!(field.eval(1, 1, 0.0, 0.0, 1.0, 1.0).0.is_nan());
        assert_eq!(field.eval(0, 0, 0.5, 0.5, 1.0, 1.0).0, 1.0);
        assert_eq!(field.eval(0, 1, 0.5, 0.5, 1.0, 1.0).0, 1.0);
    }
}
