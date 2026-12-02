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

fn connected_sliver() -> SolidBoundary {
    const SCALE: i64 = 1 << 51;
    use Operation3::Difference;
    let base = solid(&[
        [-1, 0, 0, 16],
        [2, 0, 0, -33],
        [0, -1, 0, 0],
        [0, 1, 0, -2],
        [0, 0, -1, 0],
        [0, 0, 1, -1],
    ]);
    let left = solid(&[
        [-1, 0, 0, 15],
        [SCALE, 0, 0, -(16 * SCALE + 1)],
        [0, -1, 0, 1],
        [0, 1, 0, -2],
        [0, 0, -1, 0],
        [0, 0, 1, -1],
    ]);
    let right = solid(&[
        [-SCALE, 0, 0, 16 * SCALE + 2],
        [1, 0, 0, -17],
        [0, -1, 0, 1],
        [0, 1, 0, -2],
        [0, 0, -1, 0],
        [0, 0, 1, -1],
    ]);
    let first = apply(&base, &left, Difference);
    let result = apply(&first, &right, Difference);
    assert_eq!(
        result.volume(),
        (i128::from(SCALE / 2 + 1), i128::from(SCALE))
    );
    assert_eq!(result.shell_count(), 1);
    result
}

#[test]
fn connected_sliver_survives_independent_processes() {
    use rcct::polyhedral::native::{decode, encode};
    use std::{env, fs, process::Command};

    let path = env::temp_dir().join(format!("rcct-sliver-{}.bin", std::process::id()));
    if let Some(mode) = env::var_os("RCCT_TEST_SLIVER_MODE") {
        let path = env::var_os("RCCT_TEST_SLIVER_PATH").unwrap();
        if mode == "produce" {
            fs::write(path, encode(&connected_sliver(), &mut work()).unwrap()).unwrap();
        } else {
            let bytes = fs::read(path).unwrap();
            let solid = decode(&bytes, &mut work()).unwrap();
            assert_eq!(encode(&solid, &mut work()).unwrap(), bytes);
            check_sliver_cuts(&solid);
        }
        return;
    }
    for mode in ["produce", "consume"] {
        let output = Command::new(env::current_exe().unwrap())
            .args(["--exact", "connected_sliver_survives_independent_processes"])
            .env("RCCT_TEST_SLIVER_MODE", mode)
            .env("RCCT_TEST_SLIVER_PATH", &path)
            .output()
            .unwrap();
        if !output.status.success() {
            let _ = fs::remove_file(&path);
            panic!("{mode}: {}", String::from_utf8_lossy(&output.stdout));
        }
    }
    fs::remove_file(path).unwrap();
    check_sliver_cuts(&connected_sliver());
}

fn check_sliver_cuts(solid_boundary: &SolidBoundary) {
    const SCALE: i128 = 1 << 51;
    use Operation3::Intersection;
    let wide = solid(&[
        [-8, 0, 0, 131],
        [1, 0, 0, -17],
        [0, -1, 0, -1],
        [0, 1, 0, -3],
        [0, 0, -1, -1],
        [0, 0, 1, -2],
    ]);
    let narrow = solid(&[
        [-1, 0, 0, 15],
        [1, 0, 0, -17],
        [0, -2, 0, 3],
        [0, 1, 0, -2],
        [0, 0, -1, 0],
        [0, 0, 1, -1],
    ]);
    assert_eq!(apply(solid_boundary, &wide, Intersection).volume(), (1, 8));
    let extension = apply(solid_boundary, &narrow, Intersection);
    assert_eq!(extension.volume(), (1, 2 * SCALE));
    for boundary in [solid_boundary, &extension] {
        for x in [(16 * SCALE + 1, SCALE), (8 * SCALE + 1, SCALE / 2)] {
            assert!((0..boundary.vertex_count()).any(|id| boundary.vertex(id).unwrap()[0] == x));
        }
    }
    assert!(!extension.as_convex(&mut work()).unwrap().is_empty());
    let supports: std::collections::HashSet<_> = (0..extension.face_count())
        .map(|i| extension.face_plane(i).unwrap())
        .collect();
    assert_eq!(supports.len(), 6);
}

#[test]
fn native_empty_golden_and_malformed_records() {
    use rcct::polyhedral::native::{NativeError, decode, encode};
    let empty = b"RCCT\x01\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00";
    assert_eq!(encode(&SolidBoundary::empty(), &mut work()).unwrap(), empty);
    for i in 0..empty.len() {
        assert_eq!(
            decode(&empty[..i], &mut work()).unwrap_err(),
            NativeError::InvalidRecord
        );
    }
    let mut bytes = *empty;
    bytes[4] = 2;
    assert_eq!(
        decode(&bytes, &mut work()).unwrap_err(),
        NativeError::UnsupportedVersion
    );
    bytes[4] = 1;
    bytes[5] = 1;
    assert_eq!(
        decode(&bytes, &mut work()).unwrap_err(),
        NativeError::UnsupportedGeometry
    );
    let mut bytes = encode(&connected_sliver(), &mut work()).unwrap();
    bytes[34..50].fill(0);
    assert_eq!(
        decode(&bytes, &mut work()).unwrap_err(),
        NativeError::InvalidRecord
    );
}

fn cube(lo: i64, hi: i64) -> SolidBoundary {
    solid(&[
        [-1, 0, 0, lo],
        [1, 0, 0, -hi],
        [0, -1, 0, lo],
        [0, 1, 0, -hi],
        [0, 0, -1, lo],
        [0, 0, 1, -hi],
    ])
}

#[test]
fn cavity_and_disconnected_shells_are_reusable_and_persistent() {
    use Operation3::{Difference, Intersection, Union};
    use rcct::polyhedral::native::{decode, encode};
    let outer = cube(0, 3);
    let core = cube(1, 2);
    let cavity = apply(&outer, &core, Difference);
    assert_eq!((cavity.volume(), cavity.shell_count()), ((26, 1), 2));
    assert!(apply(&cavity, &core, Intersection).is_empty());
    assert_eq!(apply(&cavity, &core, Union).volume(), (27, 1));
    let disconnected = apply(&cavity, &cube(4, 5), Union);
    assert_eq!(disconnected.shell_count(), 3);
    for solid in [cavity, disconnected] {
        let bytes = encode(&solid, &mut work()).unwrap();
        let reopened = decode(&bytes, &mut work()).unwrap();
        assert_eq!(reopened.shell_count(), solid.shell_count());
        assert_eq!(encode(&reopened, &mut work()).unwrap(), bytes);
        assert!(apply(&solid, &reopened, Difference).is_empty());
    }
}

#[test]
fn bounded_native_mutations_either_reject_or_reencode_canonically() {
    use rcct::polyhedral::native::{decode, encode};
    let bytes = encode(&cube(0, 1), &mut work()).unwrap();
    let mut candidate = bytes.clone();
    for i in (0..bytes.len()).step_by(7) {
        candidate[i] ^= 0x80;
        if let Ok(decoded) = decode(&candidate, &mut work()) {
            assert_eq!(encode(&decoded, &mut work()).unwrap(), candidate);
        }
        candidate[i] = bytes[i];
        assert!(decode(&bytes[..i], &mut work()).is_err());
    }
}

#[test]
fn generated_shifted_cubes_match_integer_overlap_oracle() {
    use Operation3::{Difference, Intersection, Union};
    for shift in -3i64..=3 {
        let a = cube(0, 4);
        let b = cube(shift, shift + 4);
        let overlap = i128::from(4 - shift.abs()).pow(3);
        for (op, expected) in [
            (Intersection, overlap),
            (Union, 128 - overlap),
            (Difference, 64 - overlap),
        ] {
            let result = apply(&a, &b, op);
            assert_eq!(result.volume(), (expected, 1), "{shift} {op:?}");
            if op != Difference {
                let swapped = apply(&b, &a, op);
                assert!(apply(&result, &swapped, Difference).is_empty());
                assert!(apply(&swapped, &result, Difference).is_empty());
            }
        }
    }
}

#[test]
fn general_boundary_distinguishes_contact_from_a_manifold_union() {
    use Operation3::{Intersection, Union};
    use rcct::polyhedral::PolyhedralError;
    let a = cube(0, 1);
    for (lo, hi, overlap) in [
        ([1, 0, 0], [2, 1, 1], true),
        ([1, 1, 0], [2, 2, 1], false),
        ([1, 1, 1], [2, 2, 2], false),
    ] {
        let [x, y, z] = lo;
        let [u, v, w] = hi;
        let b = solid(&[
            [-1, 0, 0, x],
            [1, 0, 0, -u],
            [0, -1, 0, y],
            [0, 1, 0, -v],
            [0, 0, -1, z],
            [0, 0, 1, -w],
        ]);
        assert!(apply(&a, &b, Intersection).is_empty());
        let union = boolean_boundary3(&a, &b, Union, &mut work());
        if overlap {
            let union = union.unwrap();
            assert_eq!(union.volume(), (2, 1));
            assert_eq!(union.shell_count(), 1);
            assert!(union.as_convex(&mut work()).is_ok());
        } else {
            assert_eq!(union.unwrap_err(), PolyhedralError::NonManifoldResult);
        }
    }
}

#[test]
fn general_and_native_exact_budget_boundaries() {
    use rcct::polyhedral::{
        PolyhedralError,
        native::{NativeError, decode, encode},
    };
    use std::sync::atomic::AtomicBool;
    let a = cube(0, 2);
    let b = cube(1, 3);
    let mut meter = work();
    let before = meter.remaining();
    let result = boolean_boundary3(&a, &b, Operation3::Difference, &mut meter).unwrap();
    let after = meter.remaining();
    let (units, bytes) = (before.0 - after.0, before.1 - after.1);
    let rerun = |units, bytes| {
        boolean_boundary3(
            &a,
            &b,
            Operation3::Difference,
            &mut PolyhedralWork::new(units, bytes),
        )
    };
    assert_eq!(rerun(units, bytes).unwrap().volume(), result.volume());
    for (u, b) in [(0, 0), (units - 1, bytes), (units, bytes - 1)] {
        assert_eq!(rerun(u, b).unwrap_err(), PolyhedralError::ResourceLimit);
    }
    let bytes = encode(&result, &mut work()).unwrap();
    let mut meter = work();
    let before = meter.remaining();
    decode(&bytes, &mut meter).unwrap();
    let after = meter.remaining();
    let (units, storage) = (before.0 - after.0, before.1 - after.1);
    assert!(decode(&bytes, &mut PolyhedralWork::new(units, storage)).is_ok());
    for (u, s) in [(0, 0), (units - 1, storage), (units, storage - 1)] {
        assert_eq!(
            decode(&bytes, &mut PolyhedralWork::new(u, s)).unwrap_err(),
            NativeError::Boundary(PolyhedralError::ResourceLimit)
        );
    }
    let cancelled = AtomicBool::new(true);
    assert_eq!(
        decode(&bytes, &mut work().with_cancellation(&cancelled)).unwrap_err(),
        NativeError::Boundary(PolyhedralError::Cancelled)
    );
}
