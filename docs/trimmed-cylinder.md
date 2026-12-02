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
