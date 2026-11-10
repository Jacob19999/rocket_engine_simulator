//! Piecewise-uniform table axis: a few uniform segments, so cell location is
//! O(1) while resolution can differ between regions (dense liquid vs dilute gas).

use serde_json::Value;

#[derive(Clone, Debug)]
struct Segment {
    x0: f64,
    x1: f64,
    n: usize,
    dx: f64,
    /// Index of the segment's first cell on the whole axis.
    first: usize,
}

#[derive(Clone, Debug)]
pub struct Axis {
    segs: Vec<Segment>,
    n_cells: usize,
}

impl Axis {
    /// Segments as `(x0, x1, n_cells)`, contiguous and increasing.
    pub fn new(segments: &[(f64, f64, usize)]) -> Option<Self> {
        let mut segs = Vec::with_capacity(segments.len());
        let mut first = 0;
        for (k, &(x0, x1, n)) in segments.iter().enumerate() {
            if n == 0
                || !(x1 > x0)
                || (k > 0 && (x0 - segments[k - 1].1).abs() > 1e-12 * x0.abs().max(1.0))
            {
                return None;
            }
            segs.push(Segment {
                x0,
                x1,
                n,
                dx: (x1 - x0) / n as f64,
                first,
            });
            first += n;
        }
        (!segs.is_empty()).then_some(Self {
            segs,
            n_cells: first,
        })
    }

    /// From the table header: `{"segments": [{"x0":…, "x1":…, "n":…}, …]}`.
    pub fn from_header(v: &Value) -> Option<Self> {
        let segs: Option<Vec<(f64, f64, usize)>> = v
            .get("segments")?
            .as_array()?
            .iter()
            .map(|s| {
                Some((
                    s.get("x0")?.as_f64()?,
                    s.get("x1")?.as_f64()?,
                    s.get("n")?.as_u64()? as usize,
                ))
            })
            .collect();
        Self::new(&segs?)
    }

    pub fn n_cells(&self) -> usize {
        self.n_cells
    }
    pub fn n_nodes(&self) -> usize {
        self.n_cells + 1
    }
    pub fn min(&self) -> f64 {
        self.segs[0].x0
    }
    pub fn max(&self) -> f64 {
        self.segs[self.segs.len() - 1].x1
    }

    /// Cell containing `x`: `(cell index, local coordinate t ∈ [0,1], cell width)`.
    /// `None` outside the axis (including NaN).
    #[inline]
    pub fn locate(&self, x: f64) -> Option<(usize, f64, f64)> {
        if !(x >= self.min() && x <= self.max()) {
            return None;
        }
        let last = self.segs.len() - 1;
        for (k, s) in self.segs.iter().enumerate() {
            if x <= s.x1 || k == last {
                let r = (x - s.x0) / s.dx;
                let c = (r as usize).min(s.n - 1);
                return Some((s.first + c, r - c as f64, s.dx));
            }
        }
        None
    }

    /// Coordinate of node `i` (0..=n_cells).
    pub fn node(&self, i: usize) -> f64 {
        for s in &self.segs {
            if i == s.first + s.n {
                return s.x1; // exact: segment ends must not round past the axis
            }
            if i < s.first + s.n {
                return s.x0 + (s.x1 - s.x0) * (i - s.first) as f64 / s.n as f64;
            }
        }
        self.max()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn locate_and_node_agree() {
        let ax = Axis::new(&[(-2.0, 1.0, 6), (1.0, 2.0, 10), (2.0, 2.5, 2)]).unwrap();
        assert_eq!(ax.n_cells(), 18);
        assert_eq!(ax.node(0), -2.0);
        assert_eq!(ax.node(6), 1.0);
        assert!((ax.node(7) - 1.1).abs() < 1e-15);
        assert_eq!(ax.node(18), 2.5);
        for i in 0..ax.n_cells() {
            let (a, b) = (ax.node(i), ax.node(i + 1));
            for w in [0.0, 0.25, 0.999] {
                let x = a + w * (b - a);
                let (c, t, dx) = ax.locate(x).unwrap();
                // a point exactly on a node may be attributed to either neighbouring cell
                let xr = ax.node(c) + t * dx;
                assert!(
                    (xr - x).abs() < 1e-12,
                    "cell {i} w {w}: reconstructed {xr} vs {x}"
                );
                assert!((0.0..=1.0 + 1e-12).contains(&t));
                assert!(c == i || (w == 0.0 && c + 1 == i));
            }
        }
        assert_eq!(ax.locate(2.5).unwrap().0, 17);
        assert!(ax.locate(2.5000001).is_none());
        assert!(ax.locate(-2.0000001).is_none());
        assert!(ax.locate(f64::NAN).is_none());
    }

    #[test]
    fn rejects_gaps() {
        assert!(Axis::new(&[(0.0, 1.0, 4), (1.5, 2.0, 4)]).is_none());
        assert!(Axis::new(&[(0.0, 0.0, 4)]).is_none());
    }
}
