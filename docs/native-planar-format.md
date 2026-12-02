# Native planar format version 1

All multibyte fields are little-endian. The header is the four ASCII bytes
`RCCT`, one version byte (1), one geometry kind byte (0 for planar), then
three unsigned 32-bit counts for vertices, faces and shells. Other versions
and geometry kinds receive typed errors. Coordinates carry no implicit units
or conversions.

The vertex table follows the header. Each 96-byte record contains x, y and z,
each as a signed 128-bit numerator and signed 128-bit denominator. Denominators
must be positive and each ratio reduced. Zero is encoded as 0/1.

The face table follows the vertex table. Each record begins with a one-based
32-bit shell ID, four signed 128-bit primitive oriented support coefficients,
and a 32-bit loop length of at least three. The loop contains that many
zero-based 32-bit vertex indices. The last index connects to the first.
Coefficients must be representable by the planar support type. Shell IDs are
assigned in order of first face appearance. Shell records are represented by
the face-to-shell fields and checked against reconstructed edge connectivity.
Both tables are empty for the empty solid, with a zero shell count.

The codec preserves vertex order, face order and loop starts. It emits
deterministic bytes for the same indexed model. It rejects trailing data,
noncanonical fields and invalid incidence. A reader independently validates
the exact embedded boundary, shell assignments and orientation. Parsing and
validation charge the supplied work and storage budget. The byte-slice API
leaves file I/O to the caller.

`cargo test --test general_boundary` exercises a fresh-process exact sliver
round trip and two new intersections after reopening.
