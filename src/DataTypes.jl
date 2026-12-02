
@enum coordstype auto griddata pointdata

# Insertion point for defining my own functions. They are mainly abstract
# over the full type and it's view, so another possibility would be to
# implement with unions
abstract type SELocations{T<:EcoBase.AbstractLocationData} <: EcoBase.AbstractPlaces{T} end
abstract type SEThings{D <: Real} <: EcoBase.AbstractThings end
abstract type SEGrid <: EcoBase.AbstractRegularGrid end
abstract type SEPoints <: EcoBase.AbstractPoints end

abstract type AbstractComMatrix{D<:Real} end


# I could implement sitestats as a Dict with several DataFrames to make space for big data sets, but I prefer to not do this now. Example below.

# I could do a lot more with immutable types if I had a clearer view/copy implementation
mutable struct GridTopology <: EcoBase.AbstractRegularGrid
    xs::StepRangeLen{Float64}
    ys::StepRangeLen{Float64}
end

mutable struct Bbox
    xmin::Number
    xmax::Number
    ymin::Number
    ymax::Number
end

mutable struct PointData <: SEPoints
    coords::Matrix{Float64}
end

mutable struct GridData <: SEGrid
    indices::Matrix{Int}
    grid::GridTopology
end

# RasterData: a SEGrid backed by a Rasters.jl Bool mask raster.
#
# `mask` is the rectangular domain (dims, CRS, extent) — the raster analogue of
# GridData's `grid::GridTopology`. `cellinds` is the per-site index vector — one
# CartesianIndex per site, the analogue of GridData's `indices` matrix. For a
# full RasterData, `cellinds == findall(mask)`; for a site-subset view
# (`SubRasterData`) it is a SubArray over a selection of those cells. This is
# what lets views select an arbitrary, possibly reordered subset of sites — a
# Bool mask alone cannot represent that.
#
# INVARIANT: `mask` is always stored in canonical `(X, Y)` dimension order, so a
# cell's `CartesianIndex` reads as `(x_index, y_index)`. The constructors in the
# Rasters extension enforce this by `permutedims`-ing inputs before building a
# RasterData; downstream code (`coordinates`, `xcells`, …) relies on it.
#
# The `mask` field is left untyped-over-`M` rather than hardcoding `Raster{Bool}`
# so the core package defines this type without Rasters loaded; the bridging
# constructors and methods live in `ext/RastersExt.jl` (loaded with Rasters).
mutable struct RasterData{M} <: SEGrid
    mask::M
    cellinds::Vector{CartesianIndex{2}}
end
RasterData(mask) = RasterData(mask, findall(mask))

mutable struct Locations{T<:Union{GridData, PointData, RasterData}} <: SELocations{T}
    coords::T
    sitestats::DataFrames.DataFrame
    # The `sites` column names the sites until the Locations joins an Assemblage,
    # whose community matrix names them from then on. It is stored as Strings and
    # added (numbering the sites) if the table has none.
    function Locations{T}(coords, sitestats = DataFrames.DataFrame(sites = string.(1:nsites(coords)))) where T
        DataFrames.nrow(sitestats) == nsites(coords) || throw(DimensionMismatch("Wrong number of rows in sitestat")) # a little check for the right number
        _ownnames!(sitestats, :sites, "site")
        new(coords, sitestats)
    end
end

Locations(coords, sitestats) = Locations{typeof(coords)}(coords, sitestats)

#it's a question how many of these structs need to be mutable, as opposed to when you want to allocate a new object
"""
    Commatrix

A type that holds a species-by-sites matrix of either presence data or
abundances, along with the names of species and sites
"""
mutable struct ComMatrix{D} <: AbstractComMatrix{D}
    # n_species × n_sites, plus its transpose for species-based queries; see OccMatrix
    occurrences::OccMatrix{D}
    speciesnames::Vector{String}
    sitenames::Vector{String}
    # Names are stored as String whatever AbstractString they arrive as (CSV.jl
    # reads DataStrings), as EcoBase's thingnames/placenames promise, and must be
    # unique. These are the only copy of the names: an Assemblage's traits and
    # sitestats show them through read-only views (see Names.jl).
    # A SparseMatrixCSC{D, Int} is taken over without a copy (its stored zeros are
    # dropped in place); other sparse matrices are converted.
    function ComMatrix{D}(occ::SparseArrays.AbstractSparseMatrixCSC{D}, spn::AbstractVector{<:AbstractString}, sin::AbstractVector{<:AbstractString}) where {D}
        spn, sin = String.(spn), String.(sin)
        _checkunique(spn, "species")
        _checkunique(sin, "site")
        W = occ isa SparseMatrixCSC{D, Int} ? OccMatrix(occ) : OccMatrix(SparseMatrixCSC{D, Int}(occ))
        transposed(W)   # build the transpose up front, so the first species query is fast
        new(W, spn, sin)
    end
end

# The `name` column of the traits is a read-only view of the community matrix's
# species names. A `name` column the table already has must hold the same names in
# the same order; one is added if it has none. The table itself is taken over, not copied.
mutable struct SpeciesData{D} <: SEThings{D}
    commatrix::ComMatrix{D}
    traits::DataFrames.DataFrame
    function SpeciesData{D}(commatrix::ComMatrix{D}, traits::DataFrames.DataFrame) where D <: Real
        DataFrames.nrow(traits) ==  nspecies(commatrix) || throw(DimensionMismatch("Wrong number of species in traits"))
        _linknames!(traits, :name, commatrix.speciesnames, "species")
        new(commatrix, traits)
    end
end
SpeciesData(commatrix::ComMatrix{D}, traits) where D<:Real = SpeciesData{D}(commatrix, traits)

abstract type SEAssemblage{D<:Real, T<:SEThings, P<:SELocations} <: EcoBase.AbstractAssemblage{D, T, P} end

"""
    Assemblage{D<:Real, P<:Locations}
"""
mutable struct Assemblage{D<:Real, P<:Locations} <: SEAssemblage{D, SpeciesData{D}, P} # A type to keep subtypes together, ensuring that they are all aligned at all times
    site::P
    occ::SpeciesData{D}

    # inner constructor. From here on the community matrix names the sites: the
    # `sites` column of the sitestats, which must hold the same names in the same
    # order, becomes a read-only view of its site names.
    function Assemblage{D, P}(site::P, occ::SpeciesData{D}) where {P <: SELocations, D <: Real}
        size(occurrences(occ), 2) == size(coordinates(site), 1) || error("Length mismatch between occurrence matrix and coordinates")
        _linknames!(site.sitestats, :sites, occ.commatrix.sitenames, "site")
        new(site, occ)
    end
end
