// SPDX-License-Identifier: Apache-2.0
use rcct::polyhedral::{
    PolyhedralError as Error, PolyhedralWork,
    curved::{CappedCylinder, Chart, HeightPlane, RetainSide::*},
    native::{self, NativeError},
};
fn work() -> PolyhedralWork<'static> {
    PolyhedralWork::new(20000, 20000)
}
fn flat(h: i128) -> HeightPlane {
    [(0, 1), (0, 1), (h, 1)]
}
fn unit(
    lo: HeightPlane,
    hi: HeightPlane,
    w: &mut PolyhedralWork<'_>,
) -> Result<CappedCylinder, Error> {
    CappedCylinder::new([(0, 1); 2], (1, 1), lo, hi, w)
}
#[test]
fn analytic_edges_lifts_and_orientation() {
    let w = &mut work();
    let s = CappedCylinder::new(
        [(1, 3), (-1, 2)],
        (3, 2),
        [(1, 2), (-1, 3), (-4, 1)],
        [(-1, 3), (1, 2), (4, 1)],
        w,
    )
    .unwrap();
    for line in include_str!("fixtures/capped_cylinder.tsv").lines() {
        let mut v = line.split_whitespace().map(|s| s.parse::<i128>().unwrap());
        let edge = v.next().unwrap() as usize;
        let mut pair = || (v.next().unwrap(), v.next().unwrap());
        let (n, d) = pair();
        let point = [pair(), pair(), pair()];
        assert_eq!(s.evaluate_edge(edge, (n, d), w).unwrap(), point);
        let mut directions = [0; 2];
        for chart in [
            Chart::Top,
            Chart::Bottom,
            Chart::Wall(0),
            Chart::Wall(1),
            Chart::Wall(2),
            Chart::Wall(3),
        ] {
            for (i, u) in s
                .edge_uses(chart)
                .unwrap()
                .iter()
                .enumerate()
                .filter(|(_, u)| usize::from(u.edge) == edge)
            {
                directions[usize::from(u.reversed)] += 1;
                let t = if u.reversed { (d - n, d) } else { (n, d) };
                let uv = s.evaluate_trim(chart, i, t, w).unwrap();
                assert_eq!(s.evaluate_chart(chart, uv, w).unwrap(), point);
            }
        }
        assert_eq!(directions, [1, 1]);
    }
    assert_eq!(
        s.evaluate_chart(Chart::Top, s.center(), w).unwrap()[2],
        (131, 36)
    );
    assert_eq!(
        s.evaluate_chart(Chart::Wall(0), [(1, 2), (0, 1)], w)
            .unwrap(),
        [(37, 30), (7, 10), (0, 1)]
    );
}

#[test]
fn full_disk_and_regularized_classification() {
    let w = &mut work();
    assert_eq!(
        unit(flat(0), [(1, 1), (1, 1), (5, 4)], w).unwrap_err(),
        Error::InvalidOperand
    );
    let s = unit(flat(0), flat(4), w).unwrap();
    for (side, sign, offset) in [(KeepBelow, 1, 0), (KeepAbove, -1, 4)] {
        // Mirror z about the midplane so every boundary is checked on both sides.
        let cut = |a: i128, c: i128, d: i128| [(sign * a, 1), (0, 1), (sign * c + offset * d, d)];
        for p in [cut(0, 4, 1), cut(1, 5, 1)] {
            assert_eq!(s.clip(p, side, w).unwrap().unwrap().caps(), s.caps());
        }
        for p in [cut(0, 0, 1), cut(1, -1, 1)] {
            assert!(s.clip(p, side, w).unwrap().is_none());
        }
        for p in [cut(1, 1, 1), cut(1, 4, 1), cut(1, 999999, 1000000)] {
            assert_eq!(
                s.clip(p, side, w).unwrap_err(),
                Error::UnsupportedFaceGeometry
            );
        }
        for p in [cut(1, 3, 1), cut(1, 1000001, 1000000)] {
            let result = s.clip(p, side, w).unwrap().unwrap();
            assert_eq!(result.caps()[usize::from(side == KeepBelow)], p);
        }
        assert_eq!(s.caps(), [flat(0), flat(4)]);
    }
}
#[test]
fn codec_and_resource_failures() {
    let w = &mut work();
    let s = unit(flat(0), flat(4), w).unwrap();
    let bytes = native::encode_cylinder(&s, w).unwrap();
    assert_eq!(bytes.len(), 294);
    for len in 0..bytes.len() {
        assert_eq!(
            native::decode_cylinder(&bytes[..len], w).unwrap_err(),
            NativeError::InvalidRecord
        );
        *w = work();
    }
    let mut bad = bytes.clone();
    bad.push(0);
    assert_eq!(
        native::decode_cylinder(&bad, w).unwrap_err(),
        NativeError::InvalidRecord
    );
    for (index, value, err) in [
        (0, 0, NativeError::InvalidRecord),
        (4, 2, NativeError::UnsupportedVersion),
        (5, 0, NativeError::UnsupportedGeometry),
        (22, 2, NativeError::InvalidRecord),
        (70, 0, NativeError::Boundary(Error::InvalidOperand)),
    ] {
        let mut bad = bytes.clone();
        bad[index] = value;
        assert_eq!(native::decode_cylinder(&bad, w).unwrap_err(), err);
    }
    assert_eq!(
        native::decode(&bytes, w).unwrap_err(),
        NativeError::UnsupportedGeometry
    );
    let start = w.remaining();
    native::encode_cylinder(&s, w).unwrap();
    let (units, storage) = (start.0 - w.remaining().0, start.1 - w.remaining().1);
    for (u, b) in [(units - 1, storage), (units, storage - 1)] {
        assert_eq!(
            native::encode_cylinder(&s, &mut PolyhedralWork::new(u, b)),
            Err(NativeError::Boundary(Error::ResourceLimit))
        );
    }
    assert_eq!(
        native::encode_cylinder(&s, &mut PolyhedralWork::new(units, storage)).unwrap(),
        bytes
    );
    assert_eq!(
        s.clip(flat(2), KeepBelow, &mut PolyhedralWork::new(0, 0))
            .unwrap_err(),
        Error::ResourceLimit
    );
    let flag = std::sync::atomic::AtomicBool::new(true);
    assert_eq!(
        s.clip(flat(2), KeepBelow, &mut work().with_cancellation(&flag))
            .unwrap_err(),
        Error::Cancelled
    );
    assert_eq!(
        s.clip([(i128::MAX, 1), (0, 1), (2, 1)], KeepBelow, w)
            .unwrap_err(),
        Error::ArithmeticLimit
    );
    assert_eq!(
        s.clip(flat(2), KeepBelow, &mut PolyhedralWork::new(1, 0))
            .unwrap()
            .unwrap()
            .caps()[1],
        flat(2)
    );
}
