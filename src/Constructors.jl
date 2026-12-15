
# Big TODO we are still missing the functionality that does the aligning in the constructors

Assemblage(assm::SEAssemblage) = Assemblage(assm.site, assm.occ) # Not a copy constructor - Just a function that will reduce derived types to the base type

const _ASSEMBLAGE_KEYWORDS = "`format`, `valuetype`, `sitecolumns`, `xycols` or `cdtype`"
const _COMMATRIX_KEYWORDS = "`format`, `valuetype` or `sitecolumns`"

"""
    Assemblage(table; format = :auto, verbose = true, kwargs...)

Build an `Assemblage` from a single table that holds both the occurrences and
their coordinates, one record (a species at a place) per row. `table` can be a
`DataFrame` or any other Tables.jl source, such as a `CSV.File`.

# Format
The single-table format is `:worldmap`, the Worldmap export format: five columns
`[species, (ignored), (ignored), x, y]`, one record per row.

| species        | …   | …   | long | lat  |
|:---------------|:----|:----|:-----|:-----|
| "Bufo_bufo"    | …   | …   | 10.5 | 55.5 |
| "Rana_arvalis" | …   | …   | 11.5 | 55.5 |

Each distinct coordinate pair becomes a site, named `"x_y"`, and the occurrences
are presence-absence (`Bool`).

- `format = :auto` (the default) accepts the table only if it has five columns,
  the first holds strings, and columns 4 and 5 are numbers in longitude (±180)
  and latitude (±90) range.
- `format = :worldmap` only requires five columns with numbers in columns 4 and
  5, so projected coordinates and numeric species codes work too.

For occurrences and coordinates in separate tables, use `Assemblage(occ, coords)`.

# Keywords
- `verbose = true`: print one message saying how the input was read.
- `cdtype`, `dropemptyspecies`, `dropemptysites`, `traits`, `sitestat`: as for
  `Assemblage(occ, coords)`.
"""
function Assemblage(occ::DataFrames.DataFrame; format::Symbol = :auto, verbose::Bool = true, kwargs...)
    occdf, coords, notes = parsesingleDataFrame(occ; format)
    cm, _ = _readcommatrix(occdf; format = :phylocom)
    coordmat, _ = _readcoords(coords; xycols = (1, 2))
    push!(notes, "$(nspecies(cm)) species × $(nsites(cm)) sites")
    asm, anotes = _build(cm, coordmat; kwargs...)
    verbose && _report("Assemblage", vcat(notes, anotes), "`format` or `cdtype`")
    asm
end

function Assemblage(occ; kwargs...)
    Tables.istable(occ) || throw(ArgumentError("cannot build an Assemblage from a $(typeof(occ)) alone; pass a table in worldmap format, or occurrences together with their coordinates, as `Assemblage(occ, coords)`"))
    Assemblage(DataFrames.DataFrame(occ; copycols = false); kwargs...)
end

"""
    Assemblage(occ, coords; kwargs...)
    Assemblage(occ::AbstractMatrix, coords, sitenames, speciesnames; sitecolumns = true, kwargs...)

Build an `Assemblage` from occurrences and the coordinates of their sites.

`occ` is a `ComMatrix`, a table of occurrences, or (with the names of the sites
and species) a matrix. A table can be a `DataFrame` or any other Tables.jl
source, such as a `CSV.File`, and is read as by [`ComMatrix`](@ref): see there
for the occurrence formats and the `format`, `valuetype` and `sitecolumns`
keywords.

`coords` is a two-column matrix `[x y]` or a table. From a table, x and y are
- the two columns given by `xycols`, as names or positions, x first;
- otherwise, if the table has two numeric columns, the first and the second;
- otherwise, if it has three columns of which exactly one is not numeric (the
  site names), the two numeric columns in order.
Any other table is an `ArgumentError` that asks for `xycols`.

Sites are paired with coordinates **by position**: row `i` of the coordinates
belongs to site `i` of the occurrences. Site names are not matched, so the rows
must come in the same order as the sites.

# Keywords
- `format`, `valuetype`, `sitecolumns`: how to read an occurrence table; see
  [`ComMatrix`](@ref).
- `xycols = nothing`: the coordinate columns, x first, e.g. `xycols = (:lon, :lat)`.
- `cdtype = SpatialEcology.auto`: `SpatialEcology.griddata` reads the
  coordinates as the cell centres of a regular grid (an `ArgumentError` if they
  do not form one), `SpatialEcology.pointdata` as points. `auto` makes a grid of
  floating-point coordinates that form one and points of anything else; integer
  coordinates are read as points even when they lie on a lattice, so pass
  `cdtype = SpatialEcology.griddata` for those.
- `verbose = true`: print one message saying how the input was read: the
  occurrence format and orientation, where the names came from, the value type,
  the coordinate columns, and grid or points (with the reason). `verbose = false`
  silences it.
- `dropemptyspecies = false`, `dropemptysites = false`: drop the species that
  occur nowhere, and the sites that hold no species.
- `traits`, `sitestat`: `DataFrame`s of species traits and site statistics, one
  row per species and per site, in order.

# Examples
```julia
amph = Assemblage(amphdata[!, 4:end], amphdata[!, 1:3]; sitecolumns = false)

asm = Assemblage(CSV.File("records.csv"), CSV.File("plots.csv");
                 format = :phylocom, xycols = (:lon, :lat))
```
"""
function Assemblage(occ::DataFrames.DataFrame, coords; format::Symbol = :auto, sitecolumns::Bool = true,
                    valuetype::Union{Nothing, Type{<:Real}} = nothing, xycols = nothing,
                    verbose::Bool = true, kwargs...)
    cm, onotes = _readcommatrix(occ; format, sitecolumns, valuetype)
    coordmat, cnotes = _coordmatrix(coords; xycols)
    asm, anotes = _build(cm, coordmat; kwargs...)
    verbose && _report("Assemblage", vcat(onotes, cnotes, _PAIRING_NOTE, anotes), _ASSEMBLAGE_KEYWORDS)
    asm
end

# Any other table of occurrences. Coordinates are deliberately left untyped:
# a `(::Any, ::AbstractMatrix)` method would be ambiguous with the Rasters
# extension's `Assemblage(::RasterStack, mask)`, as a 2-D Raster is an AbstractMatrix.
function Assemblage(occ, coords; kwargs...)
    Tables.istable(occ) || throw(ArgumentError("cannot read occurrences from a $(typeof(occ)); pass a ComMatrix, a table, or a matrix together with the site and species names, as `Assemblage(occ, coords, sitenames, speciesnames)`"))
    Assemblage(DataFrames.DataFrame(occ; copycols = false), coords; kwargs...)
end

Assemblage(occ::AbstractMatrix, coords, sites::Vector{<:AbstractString}, species::Vector{<:AbstractString}; sitecolumns = true, kwargs...) =
    Assemblage(ComMatrix(occ, species, sites; sitecolumns = sitecolumns), coords; kwargs...)

function Assemblage(occ::ComMatrix, coords; xycols = nothing, verbose::Bool = true, kwargs...)
    coordmat, cnotes = _coordmatrix(coords; xycols)
    asm, anotes = _build(occ, coordmat; kwargs...)
    verbose && _report("Assemblage", vcat(cnotes, _PAIRING_NOTE, anotes), "`xycols` or `cdtype`")
    asm
end

# returns (Assemblage, notes)
function _build(occ::ComMatrix, coords::AbstractMatrix;
        dropemptyspecies::Bool = false, dropemptysites::Bool = false, match_to_coords = true,
        traits = DataFrames.DataFrame(name = speciesnames(occ)), sitestat = DataFrames.DataFrame(sites = sitenames(occ)),
        cdtype::coordstype = auto)

    size(coords, 1) == nsites(occ) || throw(DimensionMismatch("the occurrences have $(nsites(occ)) sites, but the coordinates have $(size(coords, 1)) rows; sites are paired with coordinate rows by position"))

    if match_to_coords
        occ, coords, sitestat = match_commat_coords(occ, coords, sitestat)
    end

    loc, locnote = _createlocations(coords, cdtype, sitestat)
    nsp, nsi = nspecies(occ), nsites(occ)
    asm = Assemblage(loc, SpeciesData(occ, traits); dropemptyspecies, dropemptysites)
    notes = [locnote]
    nspecies(asm) < nsp && push!(notes, "dropped $(nsp - nspecies(asm)) species that occur nowhere (dropemptyspecies)")
    nsites(asm) < nsi && push!(notes, "dropped $(nsi - nsites(asm)) sites that hold no species (dropemptysites)")
    asm, notes
end

function Assemblage(site::P, occ::SpeciesData{D};
    dropemptyspecies::Bool = false, dropemptysites::Bool = false) where {D <: Real, P <: SELocations}

    if dropemptyspecies
        dropspecies!(occ)
    end
    if dropemptysites
        dropsites!(occ, site)
    end
    Assemblage{D, P}(site, occ)
end

createLocations(coords::AbstractMatrix, cdtype::coordstype = auto,
        sitestat = DataFrames.DataFrame(sites = 1:size(coords, 1))) = first(_createlocations(coords, cdtype, sitestat))

# returns (Locations, note); by design, this is not type stable, but maybe that is OK for type constructors
function _createlocations(coords::AbstractMatrix, cdtype::coordstype, sitestat)
    points() = Locations{PointData}(PointData(coords), sitestat)
    cdtype == pointdata && return points(), "locations: points (cdtype = pointdata)"

    grid = _gridtopology(coords)
    if cdtype == griddata
        grid isa GridTopology || throw(ArgumentError("`cdtype = griddata`, but the coordinates do not form a regular grid: $grid"))
        return _gridlocations(coords, grid, sitestat), "locations: regular grid (cdtype = griddata), $(_griddescription(grid))"
    end

    grid isa GridTopology || return points(), "locations: points (auto-detected: not a regular grid, as $grid)"
    if !(nonmissingtype(eltype(coords)) <: AbstractFloat)
        return points(), "locations: points (auto-detected: integer coordinates are read as points, although these form a regular grid with $(_griddescription(grid)); pass `cdtype = SpatialEcology.griddata` to use the grid)"
    end
    _gridlocations(coords, grid, sitestat), "locations: regular grid (auto-detected), $(_griddescription(grid))"
end

_gridlocations(coords, grid, sitestat) =
    Locations{GridData}(GridData(getindices(_floatcoords(coords), grid), grid), sitestat)

_griddescription(g::GridTopology) =
    "cell size $(round(step(g.xs), sigdigits = 6)) × $(round(step(g.ys), sigdigits = 6)), $(length(g.xs)) × $(length(g.ys)) cells"

"""
    ComMatrix(table; format = :auto, sitecolumns = true, valuetype = nothing, verbose = true)

Build a `ComMatrix` from a table of occurrences: a `DataFrame` or any other
Tables.jl source, such as a `CSV.File` or a `NamedTuple` of vectors.

# Formats
- `:wide`: the occurrence matrix laid out as a table, one row per species and
  one column per site (or, with `sitecolumns = false`, one row per site and one
  column per species). If the first column does not hold numbers, it holds the
  row names; otherwise the rows are named by their numbers. The other column
  headers name the columns.

  | species        | plot1 | plot2 |
  |:---------------|:------|:------|
  | "Bufo_bufo"    | 1     | 0     |
  | "Rana_arvalis" | 1     | 1     |

- `:phylocom`: the Phylocom sample format, one record per row, in exactly three
  columns `[site, abundance, species]`. Sites and species are named by their
  values (numbers become strings), in order of first appearance. Rows that
  repeat a site–species pair are summed; an abundance of 0 or `missing` records
  no occurrence.

  | site    | abundance | species        |
  |:--------|:----------|:---------------|
  | "plot1" | 3         | "Bufo_bufo"    |
  | "plot1" | 1         | "Rana_arvalis" |

- `:auto` (the default): `:phylocom` if the table has three columns and the
  third holds strings, `:wide` otherwise. A Phylocom table with numeric species
  codes is therefore read as wide; pass `format = :phylocom` for it.

# Values
`valuetype` is the element type of the matrix: `Bool` for presence-absence,
`Int` for abundances, `Float64` for other numbers, or any other `Real` type.
Zeros and `missing` are absences. A value that does not fit the type (`2` as
`Bool`, `0.5` as `Int`) is an `ArgumentError`. With `valuetype = nothing` (the
default) the type is chosen from the data:
- wide: `Bool` if every value is 0 or 1, else `Int` if every value is a whole
  number, else `Float64`;
- Phylocom: `Bool` if every abundance is 0 or 1, else the abundance column's type.

# How the input was read
With `verbose = true` (the default), one `@info` message reports the format and
orientation, where the names came from (with the first few names, so a misread
table is easy to spot), the numbers of species and sites, and the value type.
`verbose = false` silences it.

See also `ComMatrix(occurrences::AbstractMatrix, speciesnames, sitenames)` for a
matrix and `ComMatrix(; species, sites, abundances)` for vectors of records.
"""
function ComMatrix(occ::DataFrames.DataFrame; format::Symbol = :auto, sitecolumns::Bool = true,
                   valuetype::Union{Nothing, Type{<:Real}} = nothing, verbose::Bool = true)
    cm, notes = _readcommatrix(occ; format, sitecolumns, valuetype)
    verbose && _report("ComMatrix", notes, _COMMATRIX_KEYWORDS)
    cm
end

function ComMatrix(table; kwargs...)
    Tables.istable(table) || throw(ArgumentError("cannot build a ComMatrix from a $(typeof(table)); pass a matrix, or a table (a DataFrame, CSV.File or any other Tables.jl source)"))
    ComMatrix(DataFrames.DataFrame(table; copycols = false); kwargs...)
end

function ComMatrix(; species::AbstractVector = error("keyword `species` must be specified"), sites::AbstractVector = error("keyword `sites` must be specified"), abundances = 0)
    usites = unique(sites)
    uspecies = unique(species)
    js = indexin(sites, usites)
    is = indexin(species, uspecies)
    occ = abundances isa AbstractVector && length(unique(abundances)) > 1 ? sparse(is, js, abundances) : sparse(is, js, true)
    return ComMatrix(occ, string.(collect(uspecies)), string.(collect(usites)))
end

ComMatrix(occurrences::AbstractMatrix, speciesnames, sitenames; sitecolumns = true) =
    ComMatrix(occurrences; speciesnames = speciesnames, sitenames = sitenames, sitecolumns = sitecolumns)


function ComMatrix(occs::AbstractMatrix; speciesnames = :auto, sitenames = :auto, sitecolumns = true)
    occurrences = sitecolumns ? occs : occs'

    if sitenames == :auto
        sitenames = ["site$i" for i in 1:size(occurrences, 2)]
    end
    if speciesnames == :auto
        speciesnames = ["species$i" for i in 1:size(occurrences, 1)]
    end

    length(speciesnames) == size(occurrences, 1) || throw(ArgumentError("length of speciesnames ($(length(speciesnames))) different from number of species in occurrences ($(size(occurrences, 1)))"))
    length(sitenames) == size(occurrences, 2) || throw(ArgumentError("length of sitenames ($(length(sitenames))) different from number of sites in occurrences ($(size(occurrences, 2)))"))
    ComMatrix{eltype(occurrences)}(sparse(occurrences), string.(speciesnames), string.(sitenames))
end

function GridData(coords::AbstractMatrix{<:Union{Real, Missing}})
    grid = creategrid(coords)
    GridData(getindices(_floatcoords(coords), grid), grid)
end

GridTopology(min_x, max_x, cellsize_x, min_y, max_y, cellsize_y) =
    GridTopology(range(min_x, stop = max_x, step = cellsize_x), range(min_y, stop = max_y, step = cellsize_y))
