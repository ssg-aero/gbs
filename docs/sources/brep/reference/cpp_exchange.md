# C++ reference: Data exchange

The STEP reader (Part 21 syntax, units, geometry, topology), the STEP writer (Part 21, geometry, topology and assemblies), the IGES export of shapes, and the exact JSON files of a model. See [the chapter of the guide](../guide/11_data_exchange.md).

## `reader.h`

```{doxygenfile} reader.h
:project: GBS
```

## `units.h`

```{doxygenfile} units.h
:project: GBS
```

## `geometry.h`

```{doxygenfile} geometry.h
:project: GBS
```

## `p21.h`

```{doxygenfile} p21.h
:project: GBS
```

## `writer.h`

```{doxygenfile} writer.h
:project: GBS
```

## `geometry_writer.h`

```{doxygenfile} geometry_writer.h
:project: GBS
```

## `p21_writer.h`

```{doxygenfile} p21_writer.h
:project: GBS
```

## `iges.h`

```{doxygenfile} iges.h
:project: GBS
```

## `iges_brep.h`

```{doxygenfile} iges_brep.h
:project: GBS
```

## `brep_json.h`

Exact files of a BREP model: a `gbs::brep::Model<T>` written to JSON and read back exactly, the
same entities at the same ids (the dead ones too), the same sharing of geometry, every number
bit for bit; a versioned format, refused with a `BuildError` that says where when a file is of
a newer version, cut short or corrupt. Design and specification of the format:
`docs/sources/design/io_brep_json.md` (in French).

```{doxygenfile} brep_json.h
:project: GBS
```
