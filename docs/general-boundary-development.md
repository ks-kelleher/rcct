# General boundary Boolean development

The additive `boolean_boundary3` API accepts the existing owned
`SolidBoundary` type. Closed trims may be subdivided into conforming convex
patches. A support-plane arrangement overpartitions the boundary using exact
support traces. Shared coplanar supports also use both operands' projected
edge lines. These lines contain every trim boundary, so fragment interiors
have constant opposing coverage. Synthetic seams have no effect on material
labels. Two strict ray parities give the adjacent material labels, and the
selector emits each exposed fragment once. The existing assembly path
unifies exact vertices, refines seams and validates the assembled boundary.

Development checkpoint on v0.2.1 base
`b928cad4170dc47481ec2c1663f76593d59bc192`. Baseline Rust 1.100.0 and
Python 3.15.2. Formatting, Clippy, debug and release suites, rustdoc,
generators, Python unit tests, package and downstream checks passed.
Official Rust metadata reports stable 1.100.1, so the 1.100.0 pin differs
from current stable.

The independently specified tilted-cap L fixture passes the intersection,
difference and second cut via `cargo test --test general_boundary`. Next
check the full planar acceptance matrix, starting with the narrow connected
extension in the native persistence fixture and any arithmetic limit it
exposes. Case-by-case mapping of the released acceptance suite, persistence,
curved geometry and candidate qualification remain pending.

The native codec and independent-process sliver test now pass. The codec
stores connected-shell IDs per face and validates them against reconstructed
connectivity. Next expand parser adversarial coverage and the planar matrix,
then implement and validate the analytic curved slice. Current package version
remains 0.2.1 during development.

The analytic cylinder construction and exact rim and seam evaluation are
implemented. The focused tests cover all six face charts, analytic midpoint
coordinates, edge sharing, malformed parameters, and damaged orientation or
seam uses. The cavity/disconnected round trips and deterministic byte mutations
also pass. Remaining acceptance work includes the independent curved fixture
generator, interior trim perturbation coverage, full general Boolean matrix
and released case mapping, exact resource boundaries for all new lanes, and
candidate packaging, metrics and hosted verification.
