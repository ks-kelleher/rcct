// SPDX-License-Identifier: Apache-2.0

use super::boundary::interior_sample;
use super::select::{emit_transition, split_by_line, split_polygon};
use super::{Facet, Operation3, Plane3h, PolyhedralWork, R, SolidBoundary};

fn support(plane: Plane3h) -> Plane3h {
    let [a, b, c, _] = plane.coefficients();
    if (a, b, c) < (0, 0, 0) {
        plane.reversed()
    } else {
        plane
    }
}

/// Applies a regularized Boolean to exact indexed planar solid boundaries.
///
/// Faces are convex planar patches. Conforming patches can represent concave
/// faces and faces with holes. The operands may have disconnected components
/// and cavity shells and may be results of earlier calls. There is no common
/// frame requirement. The result preserves exact coordinates and can be reused
/// directly. Checked arithmetic, work, storage and cancellation limits apply.
///
/// ```
/// use rcct::polyhedral::{Operation3, PolyhedralWork, SolidBoundary, boolean_boundary3};
/// let empty = SolidBoundary::empty();
/// let result = boolean_boundary3(
///     &empty, &empty, Operation3::Union, &mut PolyhedralWork::new(100, 0),
/// )?;
/// assert!(result.is_empty());
/// # Ok::<(), rcct::polyhedral::PolyhedralError>(())
/// ```
pub fn boolean_boundary3(
    a: &SolidBoundary,
    b: &SolidBoundary,
    op: Operation3,
    work: &mut PolyhedralWork<'_>,
) -> R<SolidBoundary> {
    work.charge(1)?;
    let mut supports = Vec::new();
    for face in a.faces.iter().chain(&b.faces) {
        work.charge(1)?;
        let plane = support(face.plane);
        work.charge(supports.len())?;
        if !supports.contains(&plane) {
            work.reserve(&mut supports, 1)?;
            supports.push(plane);
        }
    }

    let mut facets = Vec::new();
    select(a, b, true, &supports, op, &mut facets, work)?;
    select(b, a, false, &supports, op, &mut facets, work)?;
    SolidBoundary::from_facets(facets, work)
}

fn select(
    source: &SolidBoundary,
    other: &SolidBoundary,
    source_is_a: bool,
    supports: &[Plane3h],
    op: Operation3,
    facets: &mut Vec<Facet>,
    work: &mut PolyhedralWork<'_>,
) -> R<()> {
    for face in &source.faces {
        let plane = support(face.plane);
        let mut polygon = Vec::new();
        work.reserve(&mut polygon, face.indices.len())?;
        for &id in &face.indices {
            work.charge(1)?;
            polygon.push(source.vertices[id]);
        }
        let mut pieces = Vec::new();
        work.reserve(&mut pieces, 1)?;
        pieces.push(polygon);
        for &cutter in supports {
            work.charge(1)?;
            if cutter != plane {
                let mut next = Vec::new();
                for piece in pieces {
                    split_polygon(piece, cutter, &mut next, work)?;
                }
                pieces = next;
            }
        }

        // On a shared support, use both operands' trim lines for both
        // selections. A fragment's relative interior then cannot straddle
        // any boundary of either operand on this support.
        let mut shared = false;
        for patch in &other.faces {
            work.charge(1)?;
            if support(patch.plane) == plane {
                shared = true;
                break;
            }
        }
        if shared {
            let [x, y, _, _] = plane.coefficients();
            let axes = if x != 0 {
                [1, 2]
            } else if y != 0 {
                [2, 0]
            } else {
                [0, 1]
            };
            for boundary in [source, other] {
                for patch in &boundary.faces {
                    work.charge(1)?;
                    if support(patch.plane) != plane {
                        continue;
                    }
                    for (i, &id) in patch.indices.iter().enumerate() {
                        work.charge(1)?;
                        let a = boundary.vertices[id];
                        let b = boundary.vertices[patch.indices[(i + 1) % patch.indices.len()]];
                        let mut next = Vec::new();
                        for piece in pieces {
                            split_by_line(piece, axes, a, b, &mut next, work)?;
                        }
                        pieces = next;
                    }
                }
            }
        }

        for piece in pieces {
            let sides = if other.is_empty() {
                (false, false)
            } else {
                let point = interior_sample(face.plane, piece.iter().copied(), work)?;
                other.material_sides_at(point, face.plane, work)?
            };
            emit_transition(piece, face.plane, sides, source_is_a, op, facets, work)?;
        }
    }
    Ok(())
}
