# RCCT 0.3.0 review and verification

Base: v0.2.1, `b928cad4170dc47481ec2c1663f76593d59bc192`.
The Rust 1.100.0 baseline passed formatting, lint, debug and release suites,
rustdoc, generators, Python tests, packaging and downstream checks.
The candidate uses Rust 1.100.1 with a separately exercised Rust 1.100.0 floor.

## General boundary review

`boolean_boundary3` accepts the existing owned `SolidBoundary` type.
Conforming convex patches can represent concave faces and faces with holes.
The support-plane arrangement overpartitions boundaries using exact support
traces. Shared coplanar supports also use both operands' projected edge lines.
These contain every trim boundary, so relative fragment interiors have
constant opposing coverage. Synthetic seams have no effect on material labels.
Two strict ray parities give adjacent labels by excluding the origin and
ambiguous nonzero hits. Selection emits each exposed fragment once. Assembly
unifies exact vertices, refines seams and validates the embedded boundary.
Capacity is limited by existing signed 128-bit scalar and intermediate bounds,
the primitive support representation, and the caller's work/storage budgets.

The tilted L fixture checks exact corners, intersection volume, and two cuts.
Generated integer cube shifts check exact volumes and mutual directed differences
under operand exchange. Contact, shell reuse, and exact and one-short budget
tests exercise the general entry point. The native tests cover independent
producer/reader processes, cavity and disconnected round trips, canonical empty
bytes, truncations, deterministic mutations, and exact budgets. The cylinder
tests compare 60 Python Fraction edge witnesses and every incident trim lift.
The checker rejects an upper wall numerator perturbation that preserves
endpoints.

The general route also checks both oblique ceiling supports and their exact
ridge in an independent two-cap fixture. The analytic oracle integrates the
two linear ceiling segments over a unit-width footprint. A determinant −1
shear and reflection repeats the entire tilted L chain, including exact
transformed corners, support orientation and reuse. The released P05 shared
coplanar seam oracle compares the general and prismatic routes. The P14
indexed boundary oracle also exercises vertex-ID permutations, changed face
order and loop starts, and equivalent rational and plane scalings. Further
checks cover an island nested in a cavity, an exact through-hole subdivision,
a slab that splits the result into reusable components, and the oriented
supports of both boxes cut after native reopen. Native negative cases include
oversized counts, invalid and duplicate indices, and a syntactically valid
support that misses its loop. The curved tests also exercise exact rational
points in the interior of each chart.

## Released and candidate checks

Run `cargo test --locked --all-features` in debug and release. The released
historical 19-case count is distinct from the number of Rust tests. Recoverable
explicit mappings include P05 in `polyhedral_overlay`, P06 in
`polyhedral::regularized_contacts_distinguish_edges_vertices_and_faces`,
P11 in `polyhedral_oblique::constructed_corner_shares_one_vertex_across_every_incident_seam`,
P14 in `boolean_order`, and the P16 convex rejection in
`oblique_chain::sheared_nonconvex_result_retains_the_entire_notch_after_a_second_cut`
and `rectilinear_chain::nonconvex_union_chains_into_exact_cut_and_recombination`. The released case numbering is not fully recoverable from the
shipped harness. The full released suite remains part of the candidate checks.
Use `cargo test --locked --test general_boundary --test trimmed_cylinder` for
the new public API regression lanes.

Hosted CI remains externally unrun for the candidate. The configured lanes
are pinned debug/release and packaged consumers on Ubuntu x86-64, Ubuntu
ARM64, macOS and Windows, plus Ubuntu quality and Rust 1.100.0 minimum lanes.
The candidate is local pending explicit release approval.
