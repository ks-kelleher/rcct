// SPDX-License-Identifier: Apache-2.0
use super::*;
use std::cmp::Ordering;

/// Coefficients `[a,b,c]` of a world-space height z = ax + by + c.
pub type HeightPlane = [Rational; 3];

/// Closed halfspace retained by a regularized plane cut.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RetainSide {
    /// Keep points at or above the height plane.
    KeepAbove,
    /// Keep points at or below the height plane.
    KeepBelow,
}

fn scalar((n, d): Rational) -> R<Q> {
    if d == 0 {
        return Err(PolyhedralError::InvalidOperand);
    }
    Q::ratio(n, d)
}

fn plane([a, b, c]: HeightPlane) -> R<[Q; 3]> {
    Ok([scalar(a)?, scalar(b)?, scalar(c)?])
}

fn lift([a, b, c]: [Q; 3], [x, y]: [Q; 2]) -> R<Q> {
    a.mul(x)?.add(b.mul(y)?)?.add(c)
}

/// Vertical exact circular cylinder bounded by two strictly separated affine caps.
#[derive(Clone, Debug)]
pub struct CappedCylinder {
    center: [Q; 2],
    radius: Q,
    lower: [Q; 3],
    upper: [Q; 3],
    edges: [Edge; 12],
    loops: [[EdgeUse; 4]; 6],
}

impl CappedCylinder {
    /// Admits positive radius and strict cap separation across the full closed disk.
    pub fn new(
        center: [Rational; 2],
        radius: Rational,
        lower: HeightPlane,
        upper: HeightPlane,
        work: &mut PolyhedralWork<'_>,
    ) -> R<Self> {
        work.charge(1)?;
        let (edges, loops) = cylinder_topology();
        let solid = Self {
            center: [scalar(center[0])?, scalar(center[1])?],
            radius: scalar(radius)?,
            lower: plane(lower)?,
            upper: plane(upper)?,
            edges,
            loops,
        };
        if solid.radius.sign() <= 0
            || solid.minimum_gap(solid.upper, solid.lower)? != Ordering::Greater
        {
            return Err(PolyhedralError::InvalidOperand);
        }
        Ok(solid)
    }

    // Sign of min_disk(high-low). Compare squared magnitudes only once the
    // center value is nonnegative; a negative center already witnesses failure.
    fn minimum_gap(&self, high: [Q; 3], low: [Q; 3]) -> R<Ordering> {
        let [u, v, c] = [
            high[0].sub(low[0])?,
            high[1].sub(low[1])?,
            high[2].sub(low[2])?,
        ];
        let d = lift([u, v, c], self.center)?;
        if d.sign() < 0 || (u == Q::ZERO && v == Q::ZERO) {
            return Ok(d.sign().cmp(&0));
        }
        let a = self.radius.mul(u)?;
        let b = self.radius.mul(v)?;
        d.mul(d)?.cmp_checked(a.mul(a)?.add(b.mul(b)?)?)
    }

    /// Reduced center coordinates.
    pub fn center(&self) -> [Rational; 2] {
        self.center.map(Q::parts)
    }
    /// Reduced radius.
    pub fn radius(&self) -> Rational {
        self.radius.parts()
    }
    /// Lower and upper cap coefficients, respectively.
    pub fn caps(&self) -> [HeightPlane; 2] {
        [self.lower.map(Q::parts), self.upper.map(Q::parts)]
    }

    /// A regularized empty intersection returns None. Partial caps or a pinched
    /// rim return UnsupportedFaceGeometry. The source remains reusable.
    pub fn clip(
        &self,
        cut: HeightPlane,
        side: RetainSide,
        work: &mut PolyhedralWork<'_>,
    ) -> R<Option<Self>> {
        work.charge(1)?;
        let cut = plane(cut)?;
        let (redundant, empty, whole, clear) = match side {
            RetainSide::KeepBelow => (
                (cut, self.upper),
                (self.lower, cut),
                (self.upper, cut),
                (cut, self.lower),
            ),
            RetainSide::KeepAbove => (
                (self.lower, cut),
                (cut, self.upper),
                (cut, self.lower),
                (self.upper, cut),
            ),
        };
        let gap = |(a, b)| self.minimum_gap(a, b);
        if gap(redundant)?.is_ge() {
            return Ok(Some(self.clone()));
        }
        if gap(empty)?.is_ge() {
            return Ok(None);
        }
        if gap(whole)?.is_lt() || !gap(clear)?.is_gt() {
            return Err(PolyhedralError::UnsupportedFaceGeometry);
        }
        let mut result = self.clone();
        match side {
            RetainSide::KeepAbove => result.lower = cut,
            RetainSide::KeepBelow => result.upper = cut,
        }
        Ok(Some(result))
    }

    fn xy(&self, k: u8, t: Q) -> R<[Q; 2]> {
        let [u, v] = circle(k, t)?;
        Ok([
            self.center[0].add(self.radius.mul(u)?)?,
            self.center[1].add(self.radius.mul(v)?)?,
        ])
    }

    fn spatial(&self, edge: Edge, t: Q) -> R<[Q; 3]> {
        let xy = match edge {
            Edge::Bottom(k) | Edge::Top(k) => self.xy(k, t)?,
            Edge::Seam(k) => self.xy(k, Q::ZERO)?,
        };
        let z = match edge {
            Edge::Bottom(_) => lift(self.lower, xy)?,
            Edge::Top(_) => lift(self.upper, xy)?,
            Edge::Seam(_) => {
                let lo = lift(self.lower, xy)?;
                lo.add(t.mul(lift(self.upper, xy)?.sub(lo)?)?)?
            }
        };
        Ok([xy[0], xy[1], z])
    }

    /// The four oriented uses around this face.
    pub fn edge_uses(&self, chart: Chart) -> Option<&[EdgeUse; 4]> {
        self.loops.get(TrimmedCylinder::face(chart)?)
    }

    /// Evaluate the canonical spatial edge at a rational parameter in `[0,1]`.
    pub fn evaluate_edge(
        &self,
        edge: usize,
        t: Rational,
        work: &mut PolyhedralWork<'_>,
    ) -> R<ExactPoint> {
        work.charge(1)?;
        Ok(self
            .spatial(
                *self
                    .edges
                    .get(edge)
                    .ok_or(PolyhedralError::InvalidOperand)?,
                parameter(t)?,
            )?
            .map(Q::parts))
    }
    /// Evaluate the trim in face loop direction.
    pub fn evaluate_trim(
        &self,
        chart: Chart,
        index: usize,
        t: Rational,
        work: &mut PolyhedralWork<'_>,
    ) -> R<[Rational; 2]> {
        work.charge(1)?;
        let usage = self
            .edge_uses(chart)
            .and_then(|uses| uses.get(index))
            .ok_or(PolyhedralError::InvalidOperand)?;
        let t = parameter(t)?;
        let t = if usage.reversed { Q::ONE.sub(t)? } else { t };
        let edge = self.edges[usize::from(usage.edge)];
        let [x, y, z] = self.spatial(edge, t)?;
        let uv = match chart {
            Chart::Bottom | Chart::Top => [x, y],
            Chart::Wall(k) => {
                let u = match edge {
                    Edge::Seam(j) if k == j => Q::ZERO,
                    Edge::Seam(_) => Q::ONE,
                    _ => t,
                };
                [u, z]
            }
        };
        Ok(uv.map(Q::parts))
    }
    /// Lift a bounded cap (world x,y) or wall (quadrant parameter, world z) point.
    pub fn evaluate_chart(
        &self,
        chart: Chart,
        uv: [Rational; 2],
        work: &mut PolyhedralWork<'_>,
    ) -> R<ExactPoint> {
        work.charge(1)?;
        let point = match chart {
            Chart::Top | Chart::Bottom => {
                let xy = [scalar(uv[0])?, scalar(uv[1])?];
                let dx = xy[0].sub(self.center[0])?;
                let dy = xy[1].sub(self.center[1])?;
                if dx
                    .mul(dx)?
                    .add(dy.mul(dy)?)?
                    .cmp_checked(self.radius.mul(self.radius)?)?
                    .is_gt()
                {
                    return Err(PolyhedralError::InvalidOperand);
                }
                [
                    xy[0],
                    xy[1],
                    lift(
                        if chart == Chart::Top {
                            self.upper
                        } else {
                            self.lower
                        },
                        xy,
                    )?,
                ]
            }
            Chart::Wall(k) => {
                let xy = self.xy(k, parameter(uv[0])?)?;
                let z = scalar(uv[1])?;
                if z.cmp_checked(lift(self.lower, xy)?)?.is_lt()
                    || z.cmp_checked(lift(self.upper, xy)?)?.is_gt()
                {
                    return Err(PolyhedralError::InvalidOperand);
                }
                [xy[0], xy[1], z]
            }
        };
        Ok(point.map(Q::parts))
    }
}
