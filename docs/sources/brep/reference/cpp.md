# C++ reference

The API of the BREP kernel in C++, by theme, from the comments of the headers. Everything is in
the namespace `gbs::brep` (STEP in `gbs::step`, meshes files in `gbs::io`, IGES in `gbs`) and
templated on the floating-point type `T`; the helpers of the namespaces `detail` and `*_detail`
are left out. Most Python names are the same ([Python reference](python.md)); the differences are
listed in [Using the C++ API](../guide/12_cpp.md).

Functions that build or change shapes return a `BuildResult<X>`, a `std::expected<X, BuildError>`;
see [Invariants and errors](../concepts/invariants_and_errors.md) and
[Using the C++ API](../guide/12_cpp.md).

```{toctree}
:maxdepth: 1

cpp_model
cpp_operations
cpp_blends
cpp_mesh
cpp_exchange
```
