# MITC3+ performance notes

## Reference metric preparation

The flat, homogeneous isotropic StVK implementation preintegrates the existing
seven-by-three quadrature and six shear ties into a reference-only metric matrix.
Preparation is shared by both bubble seeds and all their iterations within an
element call.

The prepared values are cached per MITC3+ element. The element ID selects the
element's cache slot; the exact reference coordinates, thickness, Young's
modulus, and Poisson's ratio are checked as a validity signature before reuse.
This is not a cross-element deduplication key. If those inputs differ on a later
call, the metric is recomputed and the element's entry is replaced. Future
preparation inputs, such as nodal thickness or anisotropic material data, must
also be represented in the validity check or explicitly invalidate the entry.

Cache storage is allocated lazily when an entry is first written. There is no
fixed entry-count cap. Each cached entry currently uses about 3.8 kB, plus an
element-index pointer table. It is not restart state. If allocation fails, the
cache is disabled and metric preparation continues locally.
