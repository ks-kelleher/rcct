// SPDX-License-Identifier: Apache-2.0

use rcct::polyhedral::{
    PolyhedralError, PolyhedralWork,
    curved::{Chart, TrimmedCylinder},
};

#[test]
fn analytic_rims_and_seams_share_spatial_edges() {
    let mut work = PolyhedralWork::new(10_000, 0);
    let solid = TrimmedCylinder::new(&mut work).unwrap();
    let charts = [
        Chart::Wall(0),
        Chart::Wall(1),
        Chart::Wall(2),
        Chart::Wall(3),
        Chart::Top,
        Chart::Bottom,
    ];
    let mut vertices = std::collections::HashSet::new();
    let mut edges = std::collections::HashSet::new();
    for chart in charts {
        for (i, usage) in solid.edge_uses(chart).unwrap().iter().enumerate() {
            edges.insert(usage.edge);
            for (n, d) in [(0, 1), (1, 3), (1, 2), (3, 4), (1, 1)] {
                let uv = solid.evaluate_trim(chart, i, (n, d), &mut work).unwrap();
                let lifted = TrimmedCylinder::evaluate_chart(chart, uv, &mut work).unwrap();
                let parameter = if usage.reversed { (d - n, d) } else { (n, d) };
                assert_eq!(
                    solid
                        .evaluate_edge(usize::from(usage.edge), parameter, &mut work)
                        .unwrap(),
                    lifted
                );
                if n == 0 || n == d {
                    vertices.insert(lifted);
                }
            }
        }
    }
    assert_eq!((vertices.len(), edges.len(), charts.len()), (8, 12, 6));
    let expected = [
        [(3, 5), (4, 5), (13, 5)],
        [(-4, 5), (3, 5), (6, 5)],
        [(-3, 5), (-4, 5), (7, 5)],
        [(4, 5), (-3, 5), (14, 5)],
    ];
    for (k, expected) in expected.into_iter().enumerate() {
        assert_eq!(
            solid.evaluate_edge(k + 4, (1, 2), &mut work).unwrap(),
            expected
        );
    }
    assert_eq!(
        solid.evaluate_edge(0, (1, 0), &mut work),
        Err(PolyhedralError::InvalidOperand)
    );
    assert_eq!(
        solid.evaluate_edge(0, (1, i128::MAX), &mut work),
        Err(PolyhedralError::ArithmeticLimit)
    );
    assert_eq!(
        TrimmedCylinder::evaluate_chart(Chart::Wall(4), [(0, 1); 2], &mut work),
        Err(PolyhedralError::InvalidOperand)
    );
}

#[test]
fn spatial_edges_match_independent_fraction_samples() {
    let mut work = PolyhedralWork::new(10_000, 0);
    let solid = TrimmedCylinder::new(&mut work).unwrap();
    for row in include_str!("fixtures/trimmed_cylinder.tsv").lines() {
        let mut values = row.split('\t').map(|field| field.parse::<i128>().unwrap());
        let edge = usize::try_from(values.next().unwrap()).unwrap();
        let mut pair = || (values.next().unwrap(), values.next().unwrap());
        let t = pair();
        assert_eq!(
            solid.evaluate_edge(edge, t, &mut work).unwrap(),
            [pair(), pair(), pair()]
        );
    }
    let before = work.remaining().0;
    TrimmedCylinder::new(&mut work).unwrap();
    let units = before - work.remaining().0;
    assert!(TrimmedCylinder::new(&mut PolyhedralWork::new(units, 0)).is_ok());
    assert_eq!(
        TrimmedCylinder::new(&mut PolyhedralWork::new(units - 1, 0)).unwrap_err(),
        PolyhedralError::ResourceLimit
    );
}

#[test]
fn interior_chart_points_match_exact_witnesses() {
    let mut work = PolyhedralWork::new(10, 0);
    for (k, [x, y]) in [[3, 4], [-4, 3], [-3, -4], [4, -3]].into_iter().enumerate() {
        assert_eq!(
            TrimmedCylinder::evaluate_chart(Chart::Wall(k as u8), [(1, 2), (1, 2)], &mut work)
                .unwrap(),
            [(x, 5), (y, 5), (1, 2)]
        );
    }
    for (chart, h) in [(Chart::Bottom, (0, 1)), (Chart::Top, (9, 4))] {
        assert_eq!(
            TrimmedCylinder::evaluate_chart(chart, [(1, 4), (-1, 4)], &mut work).unwrap(),
            [(1, 4), (-1, 4), h]
        );
    }
}
