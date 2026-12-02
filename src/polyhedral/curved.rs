// SPDX-License-Identifier: Apache-2.0

//! Exact trimmed boundary of the unit cylinder cut by the plane `z = 2 + x`.
//!
//! ```
//! use rcct::polyhedral::{PolyhedralWork, curved::{Chart, TrimmedCylinder}};
//! let mut work = PolyhedralWork::new(100, 0);
//! let solid = TrimmedCylinder::new(&mut work)?;
//! let uv = solid.evaluate_trim(Chart::Top, 0, (1, 2), &mut work)?;
//! let rim = TrimmedCylinder::evaluate_chart(Chart::Top, uv, &mut work)?;
//! assert_eq!(rim, [(3, 5), (4, 5), (13, 5)]);
//! # Ok::<(), rcct::polyhedral::PolyhedralError>(())
//! ```

use super::{PolyhedralError, PolyhedralWork, exact::Q};

type R<T> = Result<T, PolyhedralError>;

/// A reduced rational numerator and positive denominator.
pub type Rational = (i128, i128);
/// A Cartesian point represented by exact rational coordinates.
pub type ExactPoint = [Rational; 3];

/// A face-local surface chart.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Chart {
    /// Counterclockwise quadrant, numbered from the positive x axis.
    Wall(u8),
    /// Upper cap chart in world (x,y).
    Top,
    /// Lower cap chart in world (x,y).
    Bottom,
}

/// An oriented use of a spatial edge in a face loop.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct EdgeUse {
    /// Zero-based spatial edge index.
    pub edge: u8,
    /// Whether the loop traverses the edge in reverse parameter direction.
    pub reversed: bool,
}

const fn usage(edge: u8, reversed: bool) -> EdgeUse {
    EdgeUse { edge, reversed }
}

#[derive(Clone, Copy, Debug)]
enum Edge {
    Bottom(u8),
    Top(u8),
    Seam(u8),
}

/// Owned analytic boundary with four wall patches, two caps and twelve edges.
#[derive(Debug)]
pub struct TrimmedCylinder {
    edges: [Edge; 12],
    loops: [[EdgeUse; 4]; 6],
    wall_top_numerators: [[i64; 3]; 4],
}

fn parameter(parts: Rational) -> R<Q> {
    if parts.1 == 0 {
        return Err(PolyhedralError::InvalidOperand);
    }
    let q = Q::ratio(parts.0, parts.1)?;
    if q.sign() < 0 || q.cmp_checked(Q::ONE)?.is_gt() {
        return Err(PolyhedralError::InvalidOperand);
    }
    Ok(q)
}

fn circle(k: u8, t: Q) -> R<[Q; 2]> {
    let tt = t.mul(t)?;
    let den = Q::ONE.add(tt)?;
    let x = Q::ONE.sub(tt)?.div(den)?;
    let y = Q::int(2).mul(t)?.div(den)?;
    match k {
        0 => Ok([x, y]),
        1 => Ok([y.neg()?, x]),
        2 => Ok([x.neg()?, y.neg()?]),
        3 => Ok([y, x.neg()?]),
        _ => Err(PolyhedralError::InvalidOperand),
    }
}

// Coefficients in ascending order for (2 + x_k(t)) * (1 + t²).
fn top_numerator(k: u8) -> [i64; 3] {
    let [a, b, c] = match k {
        0 => [1, 0, -1],
        1 => [0, -2, 0],
        2 => [-1, 0, 1],
        3 => [0, 2, 0],
        _ => unreachable!("validated quadrant"),
    };
    [2 + a, b, 2 + c]
}

fn rational_quadratic([a, b, c]: [i64; 3], t: Q) -> R<Q> {
    let numerator = Q::int(c).mul(t)?.add(Q::int(b))?.mul(t)?.add(Q::int(a))?;
    numerator.div(Q::ONE.add(t.mul(t)?)?)
}

fn height(x: Q) -> R<Q> {
    Q::int(2).add(x)
}

mod capped;
pub use capped::{CappedCylinder, HeightPlane, RetainSide};

fn cylinder_topology() -> ([Edge; 12], [[EdgeUse; 4]; 6]) {
    let edges = std::array::from_fn(|i| {
        let k = (i % 4) as u8;
        match i / 4 {
            0 => Edge::Bottom(k),
            1 => Edge::Top(k),
            _ => Edge::Seam(k),
        }
    });
    let loops = std::array::from_fn(|i| {
        let k = (i % 4) as u8;
        match i {
            4 => [
                usage(4, false),
                usage(5, false),
                usage(6, false),
                usage(7, false),
            ],
            5 => [
                usage(3, true),
                usage(2, true),
                usage(1, true),
                usage(0, true),
            ],
            _ => [
                usage(k, false),
                usage(8 + (k + 1) % 4, false),
                usage(4 + k, true),
                usage(8 + k, true),
            ],
        }
    });
    (edges, loops)
}

impl TrimmedCylinder {
    /// Constructs the exact cylinder boundary in its fixed analytic family.
    pub fn new(work: &mut PolyhedralWork<'_>) -> R<Self> {
        work.charge(1)?;
        let (edges, loops) = cylinder_topology();
        let wall_top_numerators = std::array::from_fn(|k| top_numerator(k as u8));
        let solid = Self {
            edges,
            loops,
            wall_top_numerators,
        };
        solid.validate(work)?;
        Ok(solid)
    }

    /// Returns the oriented edge uses of a chart's single trim loop.
    pub fn edge_uses(&self, chart: Chart) -> Option<&[EdgeUse; 4]> {
        self.loops.get(Self::face(chart)?)
    }

    fn face(chart: Chart) -> Option<usize> {
        match chart {
            Chart::Wall(k @ 0..=3) => Some(usize::from(k)),
            Chart::Wall(_) => None,
            Chart::Top => Some(4),
            Chart::Bottom => Some(5),
        }
    }

    fn direction(&self, chart: Chart, index: usize) -> R<(Edge, EdgeUse)> {
        let edge_use = *self
            .edge_uses(chart)
            .and_then(|uses| uses.get(index))
            .ok_or(PolyhedralError::InvalidOperand)?;
        let edge = *self
            .edges
            .get(usize::from(edge_use.edge))
            .ok_or(PolyhedralError::InvalidBoundary)?;
        Ok((edge, edge_use))
    }

    /// Evaluates a spatial edge in its canonical direction for `t` in `[0, 1]`.
    pub fn evaluate_edge(
        &self,
        edge: usize,
        t: Rational,
        work: &mut PolyhedralWork<'_>,
    ) -> R<ExactPoint> {
        work.charge(1)?;
        let edge = *self
            .edges
            .get(edge)
            .ok_or(PolyhedralError::InvalidOperand)?;
        Ok(Self::spatial(edge, parameter(t)?)?.map(Q::parts))
    }

    fn spatial(edge: Edge, t: Q) -> R<[Q; 3]> {
        Ok(match edge {
            Edge::Bottom(k) => {
                let [x, y] = circle(k, t)?;
                [x, y, Q::ZERO]
            }
            Edge::Top(k) => {
                let [x, y] = circle(k, t)?;
                [x, y, height(x)?]
            }
            Edge::Seam(k) => {
                let [x, y] = circle(k, Q::ZERO)?;
                [x, y, t.mul(height(x)?)?]
            }
        })
    }

    /// Evaluates a face-local trim in loop direction for `t` in `[0, 1]`.
    pub fn evaluate_trim(
        &self,
        chart: Chart,
        index: usize,
        t: Rational,
        work: &mut PolyhedralWork<'_>,
    ) -> R<[Rational; 2]> {
        work.charge(1)?;
        let (edge, edge_use) = self.direction(chart, index)?;
        let t = parameter(t)?;
        let t = if edge_use.reversed { Q::ONE.sub(t)? } else { t };
        let uv = match (chart, edge) {
            (Chart::Top, Edge::Top(k)) | (Chart::Bottom, Edge::Bottom(k)) => circle(k, t)?,
            (Chart::Wall(k), Edge::Top(_)) => [
                t,
                rational_quadratic(self.wall_top_numerators[usize::from(k)], t)?,
            ],
            (Chart::Wall(_), Edge::Bottom(_)) => [t, Q::ZERO],
            (Chart::Wall(k), Edge::Seam(j)) => {
                let u = if k == j { Q::ZERO } else { Q::ONE };
                [u, t.mul(height(circle(k, u)?[0])?)?]
            }
            _ => return Err(PolyhedralError::InvalidBoundary),
        };
        Ok(uv.map(Q::parts))
    }

    /// Lifts an exact point from the bounded face chart.
    pub fn evaluate_chart(
        chart: Chart,
        uv: [Rational; 2],
        work: &mut PolyhedralWork<'_>,
    ) -> R<ExactPoint> {
        work.charge(1)?;
        let [(a, b), (c, d)] = uv;
        if b == 0 || d == 0 {
            return Err(PolyhedralError::InvalidOperand);
        }
        let point = match chart {
            Chart::Wall(k) => {
                let [x, y] = circle(k, parameter((a, b))?)?;
                let h = Q::ratio(c, d)?;
                if h.sign() < 0 || h.cmp_checked(height(x)?)?.is_gt() {
                    return Err(PolyhedralError::InvalidOperand);
                }
                [x, y, h]
            }
            Chart::Top | Chart::Bottom => {
                let x = Q::ratio(a, b)?;
                let y = Q::ratio(c, d)?;
                if x.mul(x)?.add(y.mul(y)?)?.cmp_checked(Q::ONE)?.is_gt() {
                    return Err(PolyhedralError::InvalidOperand);
                }
                [
                    x,
                    y,
                    if chart == Chart::Top {
                        height(x)?
                    } else {
                        Q::ZERO
                    },
                ]
            }
        };
        Ok(point.map(Q::parts))
    }

    // The edge families are closed analytic forms. For rims, both lifts
    // substitute the same quadrant numerators over 1+t² and use the same
    // height expression. For seams, adjacent charts evaluate their common
    // quadrant endpoint and use the same affine height. Checking chart/edge
    // identity therefore checks the lift throughout the interval.
    fn validate(&self, work: &mut PolyhedralWork<'_>) -> R<()> {
        for (k, &numerator) in self.wall_top_numerators.iter().enumerate() {
            work.charge(1)?;
            // Both lifts have the strictly positive denominator 1+t².
            // Coefficient equality checks the lift over the entire interval.
            if numerator != top_numerator(k as u8) {
                return Err(PolyhedralError::InvalidBoundary);
            }
        }
        let mut edge_directions = [[0u8; 2]; 12];
        for chart in [
            Chart::Wall(0),
            Chart::Wall(1),
            Chart::Wall(2),
            Chart::Wall(3),
            Chart::Top,
            Chart::Bottom,
        ]
        .into_iter()
        {
            for i in 0..4 {
                work.charge(1)?;
                let (edge, u) = self.direction(chart, i)?;
                let correctly_oriented = match (chart, edge) {
                    (Chart::Top, Edge::Top(_)) => !u.reversed,
                    (Chart::Bottom, Edge::Bottom(_)) => u.reversed,
                    (Chart::Wall(k), Edge::Top(j)) => k == j && u.reversed,
                    (Chart::Wall(k), Edge::Bottom(j)) => k == j && !u.reversed,
                    (Chart::Wall(k), Edge::Seam(j)) => {
                        (k == j && u.reversed) || ((k + 1) % 4 == j && !u.reversed)
                    }
                    _ => false,
                };
                if !correctly_oriented {
                    return Err(PolyhedralError::InvalidBoundary);
                }
                edge_directions[usize::from(u.edge)][usize::from(u.reversed)] += 1;
                let (next_edge, next) = self.direction(chart, (i + 1) % 4)?;
                let end = Self::spatial(edge, if u.reversed { Q::ZERO } else { Q::ONE })?;
                let start = Self::spatial(next_edge, if next.reversed { Q::ONE } else { Q::ZERO })?;
                if end != start {
                    return Err(PolyhedralError::InvalidBoundary);
                }
            }
        }
        if edge_directions != [[1, 1]; 12] {
            return Err(PolyhedralError::NonManifoldResult);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interior_height_error_with_unchanged_endpoints_is_rejected() {
        let mut work = PolyhedralWork::new(1_000, 0);
        let mut solid = TrimmedCylinder::new(&mut work).unwrap();
        let correct = solid.wall_top_numerators[0];
        solid.wall_top_numerators[0][1] += 1;
        solid.wall_top_numerators[0][2] -= 1;
        for t in [Q::ZERO, Q::ONE] {
            assert_eq!(
                rational_quadratic(correct, t).unwrap(),
                rational_quadratic(solid.wall_top_numerators[0], t).unwrap()
            );
        }
        assert_eq!(
            solid.validate(&mut work),
            Err(PolyhedralError::InvalidBoundary)
        );
    }

    #[test]
    fn orientation_and_seam_damage_are_rejected() {
        let mut work = PolyhedralWork::new(1_000, 0);
        let mut solid = TrimmedCylinder::new(&mut work).unwrap();
        solid.loops[0][1].reversed = true;
        assert_eq!(
            solid.validate(&mut work),
            Err(PolyhedralError::InvalidBoundary)
        );
        solid.loops[0][1] = usage(8, false);
        assert_eq!(
            solid.validate(&mut work),
            Err(PolyhedralError::InvalidBoundary)
        );
    }
}
