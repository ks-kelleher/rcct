# Analytic trimmed cylinder

`polyhedral::curved::TrimmedCylinder` owns the six oriented faces of
the unit cylinder between z=0 and z=2+x. Its four wall charts meet along
shared vertical edges. These seams are chart boundaries within the solid.

The cap chart coordinates are (x,y). The wall chart coordinates are (t,h).
The quadrant parametrization has numerators 1−t² and 2t over 1+t², rotated
by successive quarter turns. The denominator is at least 1, and the sum of
squared numerators equals (1+t²)². On [0,1] the first coordinate is strictly
decreasing and the curve spans the first quadrant from (1,0) to (0,1).
Rotating gives four injective arcs with only shared quadrant endpoints.
The upper height 2+x is at least 1.

Each rim has one spatial edge. Its cap trim uses the two circle functions,
and lifting supplies the corresponding cap height. The wall trim uses t
and that same height, and lifting supplies the identical circle functions.
Thus both compositions give the spatial edge identically on the interval.
The checker restricts every edge use to the corresponding analytic
chart and direction. Reversed uses substitute 1−t. Adjacent wall charts
lift each seam using the common endpoint and the same affine height.
The checker also requires exact endpoint closure and opposite uses.

The top cap traverses the rim counterclockwise from above and the bottom
traverses it clockwise. Each wall loop runs forward on the bottom rim,
up the next seam, backward on the upper rim and down the initial seam.
This follows the outward orientation of the wall chart since its
circumferential tangent crossed with the positive vertical direction
points outward.

The bounded scalar arithmetic can report capacity failures during exact
evaluation. This analytic slice has no curved Boolean or persistence API.

## Editable cylinders in 0.4.0

`CappedCylinder::new(center, radius, lower, upper, work)` takes world XY
coordinates, a positive radius, and two triples [a,b,c] for z = ax + by + c.
Each scalar is a rational numerator and denominator. The top must exceed the
bottom everywhere on the closed disk. For affine gap slopes u,v and gap d at
the center, admission requires d > 0 and d² > r²(u²+v²). Checked intermediate
overflow returns ArithmeticLimit. No square root or tolerance is used.

The shared quadrant functions U,V map to (cx+rU, cy+rV). Substituting into
a cap gives a quadratic numerator over 1+t². Each rim trim uses the same
spatial function: its cap chart projects to world XY, its wall chart to
(t,z). Thus lifting either use gives identical coefficients throughout the
interval. A reversed use substitutes 1−t. Fixed seam endpoints carry affine
height interpolation. The topology and outward orientation follow the unit
model since radius and cap separation are strictly positive.

For the unit disk with caps 0 and 4, keeping below 3+x replaces the whole
upper cap, including its tangency to the old cap at x=1. Keeping below 5+x
is redundant. Keeping below x−1 leaves only a point, yielding regularized
empty. Keeping below 4+x needs two cap patches. Keeping below 1+x makes the
new cap touch the bottom. These last two cases return UnsupportedFaceGeometry.
KeepAbove uses the mirrored conditions. A successful nonempty result can enter
another clip directly. Admission, clipping and evaluation have fixed-size
storage and check caller work and cancellation.

## Native cylinder record

The 294-byte record starts with ASCII RCCT, version byte 1, kind byte 1,
then nine rationals in order: center x, center y, radius, lower a,b,c,
upper a,b,c. Each rational is two little-endian signed 128-bit integers,
reduced with positive denominator. Zero is 0/1. The reader consumes exactly
one record, checks canonical form, rebuilds topology and repeats admission.
An empty clip has no cylinder record. Planar records use kind 0.

Run the example from the source checkout with a new output path:

```sh
cargo run --example cylinder_cut -- write cut.rcct
cargo run --example cylinder_cut -- reopen cut.rcct
```
