// SPDX-License-Identifier: Apache-2.0

use rcct::polyhedral::{
    ConvexSolid, Operation3, Plane3h, PolyhedralWork, SolidBoundary, boolean_boundary3, boolean3,
};

fn work() -> PolyhedralWork<'static> {
    PolyhedralWork::new(20_000_000, 128_000_000)
}

fn solid(rows: &[[i64; 4]]) -> SolidBoundary {
    let planes: Vec<_> = rows
        .iter()
        .map(|&row| Plane3h::from_coefficients(row).unwrap())
        .collect();
    let convex = ConvexSolid::from_halfspaces(&planes, &mut work()).unwrap();
    boolean3(
        &convex,
        &ConvexSolid::empty(),
        Operation3::Union,
        &mut work(),
    )
    .unwrap()
}

fn tilted(x: i64, y: i64) -> SolidBoundary {
    solid(&[
        [-1, 0, 0, 0],
        [1, 0, 0, -x],
        [0, -1, 0, 0],
        [0, 1, 0, -y],
        [1, 1, -8, 0],
        [0, 0, 1, -2],
    ])
}

fn apply(a: &SolidBoundary, b: &SolidBoundary, op: Operation3) -> SolidBoundary {
    boolean_boundary3(a, b, op, &mut work()).unwrap()
}

#[test]
fn tilted_l_can_be_cut_twice() {
    use Operation3::{Difference, Intersection, Union};
    let a = apply(&tilted(2, 1), &tilted(1, 2), Union);
    assert_eq!(a.volume(), (43, 8));
    let b = solid(&[
        [-12, 0, 0, 1],
        [0, -12, 0, 1],
        [6, 6, 0, -7],
        [0, 0, -1, -1],
        [0, 0, 864, -727],
    ]);
    let intersection = apply(&a, &b, Intersection);
    assert_eq!(intersection.volume(), (637, 1728));
    assert_eq!(intersection.shell_count(), 1);
    let vertices: Vec<_> = (0..intersection.vertex_count())
        .map(|id| intersection.vertex(id).unwrap())
        .collect();
    for (x, y, low) in [
        ((1, 12), (1, 12), (1, 48)),
        ((13, 12), (1, 12), (7, 48)),
        ((1, 12), (13, 12), (7, 48)),
    ] {
        assert!(vertices.contains(&[x, y, low]));
        assert!(vertices.contains(&[x, y, (727, 864)]));
    }
    let difference = apply(&a, &b, Difference);
    assert_eq!(difference.volume(), (8651, 1728));
    let cutter = solid(&[
        [-1, 0, 0, -1],
        [1, 0, 0, -1],
        [0, -1, 0, -1],
        [0, 1, 0, -3],
        [0, 0, -1, -1],
        [0, 0, 1, -3],
    ]);
    assert_eq!(
        apply(&difference, &cutter, Difference).volume(),
        (108713, 62208)
    );
}
