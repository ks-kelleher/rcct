// SPDX-License-Identifier: Apache-2.0

//! Exact native planar boundary records, version 1.
//!
//! ```
//! use rcct::polyhedral::{PolyhedralWork, SolidBoundary, native};
//! let solid = SolidBoundary::empty();
//! let mut work = PolyhedralWork::new(10_000, 10_000);
//! let bytes = native::encode(&solid, &mut work)?;
//! let path = std::env::temp_dir().join(format!("rcct-example-{}.bin", std::process::id()));
//! let mut file = std::fs::File::create_new(&path)?;
//! std::io::Write::write_all(&mut file, &bytes)?;
//! drop(file);
//! let bytes = std::fs::read(&path)?;
//! std::fs::remove_file(path)?;
//! assert!(native::decode(&bytes, &mut work)?.is_empty());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use super::{IndexedFace, Plane3h, PolyhedralError, PolyhedralWork, SolidBoundary, exact::Q};

const MAGIC: &[u8; 4] = b"RCCT";

/// Native record or exact boundary validation failure.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NativeError {
    /// Invalid, truncated or noncanonical record.
    InvalidRecord,
    /// Unrecognized format version.
    UnsupportedVersion,
    /// Geometry kind outside the selected codec.
    UnsupportedGeometry,
    /// Exact validation, resource or cancellation failure.
    Boundary(PolyhedralError),
}

impl From<PolyhedralError> for NativeError {
    fn from(error: PolyhedralError) -> Self {
        Self::Boundary(error)
    }
}

impl std::fmt::Display for NativeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for NativeError {}

type R<T> = Result<T, NativeError>;

fn put(out: &mut Vec<u8>, bytes: &[u8], work: &mut PolyhedralWork<'_>) -> R<()> {
    work.charge(bytes.len())?;
    work.reserve(out, bytes.len())?;
    out.extend_from_slice(bytes);
    Ok(())
}

fn put_index(out: &mut Vec<u8>, n: usize, work: &mut PolyhedralWork<'_>) -> R<()> {
    let n = u32::try_from(n).map_err(|_| PolyhedralError::ResourceLimit)?;
    put(out, &n.to_le_bytes(), work)
}

/// Encodes a validated planar boundary in indexed order, preserving exact values.
pub fn encode(solid: &SolidBoundary, work: &mut PolyhedralWork<'_>) -> R<Vec<u8>> {
    let limited = || PolyhedralError::ResourceLimit;
    let mut size = solid
        .vertex_count()
        .checked_mul(96)
        .and_then(|n| n.checked_add(18))
        .ok_or_else(limited)?;
    for face in &solid.faces {
        work.charge(1)?;
        size = face
            .indices
            .len()
            .checked_mul(4)
            .and_then(|n| n.checked_add(72))
            .and_then(|n| size.checked_add(n))
            .ok_or_else(limited)?;
    }
    let mut out = Vec::new();
    work.reserve(&mut out, size)?;
    put(&mut out, MAGIC, work)?;
    put(&mut out, &[1, 0], work)?;
    put_index(&mut out, solid.vertex_count(), work)?;
    put_index(&mut out, solid.face_count(), work)?;
    put_index(&mut out, solid.shell_count(), work)?;
    for p in &solid.vertices {
        for q in p {
            let (n, d) = q.parts();
            put(&mut out, &n.to_le_bytes(), work)?;
            put(&mut out, &d.to_le_bytes(), work)?;
        }
    }
    for (face, &shell) in solid.faces.iter().zip(&solid.face_shells) {
        put_index(&mut out, shell, work)?;
        for n in face.plane.coefficients() {
            put(&mut out, &n.to_le_bytes(), work)?;
        }
        put_index(&mut out, face.indices.len(), work)?;
        for &id in &face.indices {
            put_index(&mut out, id, work)?;
        }
    }
    Ok(out)
}

struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn take<const N: usize>(&mut self, work: &mut PolyhedralWork<'_>) -> R<[u8; N]> {
        work.charge(N)?;
        let (head, rest) = self
            .0
            .split_first_chunk()
            .ok_or(NativeError::InvalidRecord)?;
        self.0 = rest;
        Ok(*head)
    }

    fn index(&mut self, work: &mut PolyhedralWork<'_>) -> R<usize> {
        usize::try_from(u32::from_le_bytes(self.take(work)?))
            .map_err(|_| NativeError::InvalidRecord)
    }

    fn rational(&mut self, work: &mut PolyhedralWork<'_>) -> R<(i128, i128)> {
        let n = self.integer(work)?;
        let d = self.integer(work)?;
        if d <= 0 || Q::ratio(n, d).ok().map(Q::parts) != Some((n, d)) {
            return Err(NativeError::InvalidRecord);
        }
        Ok((n, d))
    }
    fn integer(&mut self, work: &mut PolyhedralWork<'_>) -> R<i128> {
        Ok(i128::from_le_bytes(self.take(work)?))
    }
}

fn header(reader: &mut Reader<'_>, kind: u8, work: &mut PolyhedralWork<'_>) -> R<()> {
    if &reader.take(work)? != MAGIC {
        return Err(NativeError::InvalidRecord);
    }
    if reader.take(work)? != [1] {
        return Err(NativeError::UnsupportedVersion);
    }
    if reader.take(work)? != [kind] {
        return Err(NativeError::UnsupportedGeometry);
    }
    Ok(())
}

/// Decodes a complete version 1 record and independently validates its boundary.
pub fn decode(bytes: &[u8], work: &mut PolyhedralWork<'_>) -> R<SolidBoundary> {
    let mut reader = Reader(bytes);
    header(&mut reader, 0, work)?;
    let vertices = reader.index(work)?;
    let faces = reader.index(work)?;
    let shells = reader.index(work)?;
    if shells > faces
        || vertices > reader.0.len() / 96
        || faces > (reader.0.len() - vertices * 96) / 84
    {
        return Err(NativeError::InvalidRecord);
    }
    let mut coordinates = Vec::new();
    work.reserve(&mut coordinates, vertices)?;
    for _ in 0..vertices {
        let mut point = [(0, 1); 3];
        for coordinate in &mut point {
            *coordinate = reader.rational(work)?;
        }
        coordinates.push(point);
    }
    let mut records = Vec::new();
    work.reserve(&mut records, faces)?;
    for _ in 0..faces {
        let shell = reader.index(work)?;
        if shell == 0 || shell > shells {
            return Err(NativeError::InvalidRecord);
        }
        let mut coefficients = [0; 4];
        for n in &mut coefficients {
            *n = reader.integer(work)?;
        }
        let plane = Plane3h::from_primitive(coefficients).ok_or(NativeError::InvalidRecord)?;
        let count = reader.index(work)?;
        if count < 3 || count > vertices || count > reader.0.len() / 4 {
            return Err(NativeError::InvalidRecord);
        }
        let mut indices = Vec::new();
        work.reserve(&mut indices, count)?;
        for _ in 0..count {
            let id = reader.index(work)?;
            if id >= vertices {
                return Err(NativeError::InvalidRecord);
            }
            indices.push(id);
        }
        records.push((shell, plane, indices));
    }
    if !reader.0.is_empty() {
        return Err(NativeError::InvalidRecord);
    }
    let mut indexed = Vec::new();
    work.reserve(&mut indexed, faces)?;
    for (_, plane, indices) in &records {
        work.charge(1)?;
        indexed.push(IndexedFace {
            plane: *plane,
            vertices: indices,
        });
    }
    let solid = SolidBoundary::from_indexed_faces(&coordinates, &indexed, work)?;
    work.charge(faces)?;
    if solid.shell_count() != shells
        || !solid
            .face_shells
            .iter()
            .copied()
            .eq(records.iter().map(|r| r.0))
    {
        return Err(NativeError::InvalidRecord);
    }
    Ok(solid)
}

/// Encodes the nine reduced construction parameters of a capped cylinder.
pub fn encode_cylinder(
    solid: &super::curved::CappedCylinder,
    work: &mut PolyhedralWork<'_>,
) -> R<Vec<u8>> {
    let mut out = Vec::new();
    work.reserve(&mut out, 294)?;
    put(&mut out, MAGIC, work)?;
    put(&mut out, &[1, 1], work)?;
    for (n, d) in solid
        .center()
        .into_iter()
        .chain([solid.radius()])
        .chain(solid.caps().into_iter().flatten())
    {
        put(&mut out, &n.to_le_bytes(), work)?;
        put(&mut out, &d.to_le_bytes(), work)?;
    }
    Ok(out)
}

/// Decodes a complete canonical cylinder record and rechecks full-disk admission.
pub fn decode_cylinder(
    bytes: &[u8],
    work: &mut PolyhedralWork<'_>,
) -> R<super::curved::CappedCylinder> {
    let mut reader = Reader(bytes);
    header(&mut reader, 1, work)?;
    let mut fields = [(0, 1); 9];
    for field in &mut fields {
        *field = reader.rational(work)?;
    }
    if !reader.0.is_empty() {
        return Err(NativeError::InvalidRecord);
    }
    let [x, y, r, a, b, c, d, e, f] = fields;
    Ok(super::curved::CappedCylinder::new(
        [x, y],
        r,
        [a, b, c],
        [d, e, f],
        work,
    )?)
}
