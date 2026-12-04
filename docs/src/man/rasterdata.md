# Raster data (Rasters.jl integration)

SpatialEcology can build an `Assemblage` directly from
[Rasters.jl](https://rafaqz.github.io/Rasters.jl/stable/) data and convert
results back to rasters for mapping. This integration ships as a *package
extension*: it activates automatically once Rasters is loaded alongside
SpatialEcology, and adds no load-time cost for users who don't need it.

```@example raster
using SpatialEcology, Rasters
```

## Building an assemblage from rasters

A presence–absence dataset is one `Bool` raster per species over a shared grid,
together with a `Bool` *mask* marking which cells are sites (the study domain).
The species layers can be a `RasterStack` (one layer per species) or a
`RasterSeries`; layer names become species names.

```@example raster
x, y = X(1.0:6.0), Y(1.0:5.0)          # X is longitude, Y is latitude

species = RasterStack((
    sparrow = Raster([i <= 3        for i in 1:6, j in 1:5], (x, y)),
    finch   = Raster([iseven(i + j) for i in 1:6, j in 1:5], (x, y)),
    owl     = Raster([j >= 3        for i in 1:6, j in 1:5], (x, y)),
))

asm = Assemblage(species)
```

With no `mask` given, the domain defaults to the cells that hold valid
(non-missing) data in every layer — here, the whole grid. Pass an explicit mask
to restrict the assemblage to a study region:

```@example raster
mask = Raster([i + j <= 9 for i in 1:6, j in 1:5], (x, y))
asm = Assemblage(species, mask)
```

Inputs in either `(X, Y)` or `(Y, X)` dimension order are accepted — rasters
read from disk (e.g. GeoTIFFs) are often `(Y, X)` — and are normalized
internally, so coordinates always come out correctly. Each species layer is
checked to share the mask's dimensions and extent.

The assemblage keeps the mask raster as its domain, so the grid's dimensions,
extent and coordinate reference system travel with it through views, `copy`,
`coarsen` and `to_raster`. `crs(asm)` returns the CRS (a GeoFormatTypes value
such as `EPSG(4326)`), or `nothing` if the rasters had none:

```@example raster
crs(Assemblage(Rasters.setcrs(species, EPSG(4326))))
```

!!! note
    For now the CRS is read from the mask alone. When you pass a mask, give it
    the CRS as well, e.g. `Rasters.setcrs(mask, crs(species))`: a CRS that only
    the species layers carry is ignored
    ([#110](https://github.com/EcoJulia/SpatialEcology.jl/issues/110)).

Assemblages built from a coordinate matrix (`GridData` or `PointData` sites)
carry no CRS, and `crs` returns `nothing` for them.

Per-site covariates and species traits go in `sitestats` and `traits`:

```@example raster
using DataFrames
asm = Assemblage(species, mask;
                 traits = DataFrame(name = ["sparrow", "finch", "owl"], mass = [25, 18, 900]))
```

## Covariates from rasters

A covariate raster (climate, elevation, land cover…) can be added to the site
statistics directly. Each site gets the mean of the covariate cells that fall in
it, so a covariate finer than the sites is averaged over each site; `fun`
summarises it differently. The column is named after the raster unless you pass
a name, and a `RasterStack` adds one column per layer:

```@example raster
elevation = Raster([100.0 * i + 10.0 * j for i in 1:12, j in 1:10],
                   (X(0.75:0.5:6.25), Y(0.75:0.5:5.25)); name = :elevation)
addsitestats!(asm, elevation)
addsitestats!(asm, elevation, :relief; fun = x -> maximum(x) - minimum(x))
first(sitestats(asm), 3)
```

A covariate coarser than the sites is read under each site's centre, and
missing cells are skipped. The raster must use the sites' coordinate reference
system; if both have a CRS and they differ, `addsitestats!` throws rather than
reproject it. The same works for assemblages on `GridData` or `PointData`
sites, and a table of points with coordinate columns can be added with
`addsitestats!(asm, df, (:x, :y))` (see [`locatesites`](@ref)).

## Working with the assemblage

The result is an ordinary SpatialEcology `Assemblage` — every operation
(richness, occupancy, views, grouping, randomization, …) works unchanged:

```@example raster
richness(asm)
```

```@example raster
v = view(asm, species = ["sparrow", "owl"])
nspecies(v), nsites(v)
```

## Converting back to rasters

`to_raster` scatters a per-site vector back onto the full grid (cells outside the
domain become `missing`); `richness_raster` is a shortcut for site richness, and
`to_rasterseries` round-trips the occurrences to one raster per species:

```@example raster
richness_raster(asm)
```

```@example raster
to_raster(Float64.(richness(asm)), asm)
```

!!! note
    Cells outside the domain currently take `NaN` for floating-point values,
    which Rasters treats as missing, but `0` for integer values, such as those
    of `richness_raster`. Rasters then treats sites with zero richness as missing
    too ([#111](https://github.com/EcoJulia/SpatialEcology.jl/issues/111)).
    Convert the values to `Float64` first, as above, to keep the two apart.

These work on views too — a site subset is drawn on the same map, with
unselected cells left missing.

## Coarsening the grid

`coarsen` lumps a raster-backed assemblage to a coarser grain by an integer
factor (or an `(x, y)` tuple), using `Rasters.aggregate` underneath. The default
`fun = maximum` gives presence-absence "*any* fine cell occupied" semantics.

```@example raster
coarse = coarsen(asm, 2)
nsites(asm), nsites(coarse)
```

`coarsen` is the same verb used for ordinary gridded assemblages, so it always
works whether or not Rasters is loaded. As a convenience, with Rasters loaded
the extension also teaches `Rasters.aggregate` to accept assemblages, so the
familiar Rasters verb works too — `aggregate(asm, 2)` is equivalent to the call
above. (SpatialEcology does not export `aggregate` itself, so there is no name
clash with Rasters.)

## API
```@docs
domain
cellindices
to_raster
to_rasterseries
richness_raster
```
