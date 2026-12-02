// SPDX-License-Identifier: Apache-2.0
//! Run with "write PATH" and then "reopen PATH" in separate processes.
use rcct::polyhedral::{
    PolyhedralWork,
    curved::{CappedCylinder, Chart, RetainSide},
    native,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args_os().skip(1);
    let mode = args.next().ok_or("expected write or reopen")?;
    let path = args.next().ok_or("expected file path")?;
    let mut work = PolyhedralWork::new(10_000, 10_000);
    let den = 1_i128 << 54;
    let cx = (den + 1, den);
    let center = [cx, (1, 2)];
    let radius = (3, 2);
    let bottom = [(0, 1), (1, 1), (-4, 1)];
    let top = [(0, 1), (1, 1), (4, 1)];
    let flat = |h| [(0, 1), (0, 1), (h, 1)];
    if mode == "write" {
        let cylinder = CappedCylinder::new(center, radius, bottom, top, &mut work)?;
        let cut = cylinder
            .clip(flat(2), RetainSide::KeepBelow, &mut work)?
            .ok_or("empty upper cut")?;
        let bytes = native::encode_cylinder(&cut, &mut work)?;
        use std::io::Write;
        std::fs::File::create_new(path)?.write_all(&bytes)?;
    } else if mode == "reopen" {
        let cut = native::decode_cylinder(&std::fs::read(path)?, &mut work)?;
        let final_solid = cut
            .clip(flat(-1), RetainSide::KeepAbove, &mut work)?
            .ok_or("empty lower cut")?;
        let direct = CappedCylinder::new(center, radius, flat(-1), flat(2), &mut work)?;
        assert_eq!(final_solid.center(), center);
        assert_eq!(final_solid.radius(), radius);
        assert_eq!(final_solid.caps(), direct.caps());
        assert_eq!(
            final_solid.evaluate_chart(Chart::Bottom, center, &mut work)?,
            [cx, (1, 2), (-1, 1)]
        );
        assert_eq!(
            final_solid.evaluate_edge(5, (0, 1), &mut work)?,
            [cx, (2, 1), (2, 1)]
        );
        assert_eq!(
            native::encode_cylinder(&final_solid, &mut work)?,
            native::encode_cylinder(&direct, &mut work)?
        );
    } else {
        return Err("expected write or reopen".into());
    }
    Ok(())
}
