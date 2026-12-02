## Functions for subsetting data objects

#SubDataTypes

# Definition is the same, but importantly this keeps a Subarray
mutable struct SubComMatrix{D <: Real} <: AbstractComMatrix{D}
    occurrences::SubArray{D,2}
    speciesnames::SubArray{<:AbstractString,1}
    sitenames::SubArray{<:AbstractString,1}
end

mutable struct SubSpeciesData{D <: Real} <: SEThings{D}
    commatrix::SubComMatrix{D}
    traits::DataFrames.SubDataFrame
end

mutable struct SubGridData <: SEGrid
    indices::SubArray{Int,2}
    grid::GridTopology
end

# Site-subset view of a RasterData. `mask` is the (shared) parent domain;
# `cellinds` is a SubArray over the selected sites — mirrors SubGridData, where
# `grid` is shared and `indices` is the SubArray. See RasterData for rationale.
# `mask` is parameterized over `M` for the same reason as RasterData.
mutable struct SubRasterData{M} <: SEGrid
    mask::M
    cellinds::SubArray{CartesianIndex{2},1}
end

mutable struct SubPointData <: SEPoints
    coords::SubArray{Float64,2}
end

mutable struct SubLocations{T<:Union{SubGridData, SubPointData, SubRasterData}} <: SELocations{T}
    coords::T
    sitestats::DataFrames.SubDataFrame
end

# Convenience alias: methods that read `mask`/`cellinds` are written once for
# both the full and the view type.
const AnyRasterData = Union{RasterData, SubRasterData}

mutable struct SubAssemblage{D <: Real, P <: SubLocations} <: SEAssemblage{D, SubSpeciesData{D}, P} # A type to keep subtypes together, ensuring that they are all aligned at all times
    site::P
    occ::SubSpeciesData{D}
end

# TODO not sure this is necessary anymore - perhaps remove, or update with a string (for names)

# creating views
view(occ::SEThings; species = 1:nspecies(occ), sites = 1:nsites(occ)) = SubSpeciesData(view(occ.commatrix, sites = sites, species = species), view(traits(occ), species, :))
# The SELocations things are missing as of yet - need to go by the dropbyindex functionality
# `species`/`sites` take what `asindices` takes (positions, Bool masks, names; names
# that are not found are skipped), plus `:`. A single species or site gives a
# one-row or one-column view.
function view(com::AbstractComMatrix; species = 1:nspecies(com), sites = 1:nsites(com))
    sit = _keepdim(_viewindices(sites, sitenames(com)))
    spec = _keepdim(_viewindices(species, speciesnames(com)))
    SubComMatrix(view(com.occurrences, spec, sit), view(com.speciesnames, spec), view(com.sitenames, sit)) #TODO change the order of these in the object to fit the array index order
end
_viewindices(::Colon, names) = Base.OneTo(length(names))
_viewindices(I, names) = asindices(I, names)

# `@view com[species, sites]`: indices as for `getindex` (an unknown name is an error).
# Writes through the view go to the parent's storage, which keeps its transpose in step.
view(com::AbstractComMatrix, I, J) =
    view(com; species = _toindices(I, speciesnames(com)), sites = _toindices(J, sitenames(com)))

view(pd::SEPoints, sites) = SubPointData(view(pd.coords, sites, :))
view(gd::SEGrid, sites) = SubGridData(view(gd.indices, sites, :), gd.grid)
# More specific than the SEGrid method above, so RasterData/SubRasterData take
# this path: the mask (domain) is shared, only the cellinds selection is viewed.
view(rd::AnyRasterData, sites) = SubRasterData(rd.mask, view(rd.cellinds, sites))
# Generic over the coords type — the location-subset interface. Each coords type
# implements `view(coords, sites)` above; this wraps the result, computing the
# Sub* element type dynamically so GridData, PointData and RasterData (and their
# Sub* variants, for nested views) all dispatch correctly.
function view(lo::SELocations, sites)
    subcoords = view(lo.coords, sites)
    SubLocations{typeof(subcoords)}(subcoords, view(lo.sitestats, sites, :))
end

 function view(asm::SEAssemblage{D}; species = 1:nspecies(asm), sites = 1:nsites(asm), dropsites = false, dropspecies = false, dropempty = false) where D
    sit = asindices(sites, sitenames(asm))
    spec = asindices(species, speciesnames(asm))
    occ = view(things(asm), species = spec, sites = sit)
    site = view(places(asm), sit)

    if dropsites || dropempty
        hasspecies = occupied(occ)
        occ = view(occ, sites = hasspecies)
        site = view(site, hasspecies)
    end

    if dropspecies || dropempty
        occ = view(occ, species = occurring(occ))
    end

    SubAssemblage{D, typeof(site)}(site, occ)
end

Assemblage(assm::SubAssemblage) = copy(assm)

# The copied tables hold plain name columns, which the constructors check against
# the copied community matrix and turn into views of its names.
copy(asm::SEAssemblage) = Assemblage(copy(places(asm)), copy(things(asm)))
copy(pd::SEPoints) = PointData(copy(pd.coords))
copy(com::AbstractComMatrix) = com[:, :]
copy(occ::SEThings) = SpeciesData(copy(occ.commatrix), my_dataframe_copy(traits(occ)))
copy(lo::SELocations) = Locations(copy(lo.coords), my_dataframe_copy(lo.sitestats))

function copy(gd::SEGrid)
    indices = copy(gd.indices)
    grid = subsetgrid(indices, gd.grid)
    shiftindices!(indices)
    GridData(indices, grid)
end

# Materialize a (sub)raster location into a standalone RasterData. The domain
# mask is retained in full — a site-subset is still drawn on the same map — and
# `cellinds` (the sites, in their selected order) is collected into a Vector.
copy(rd::AnyRasterData) = RasterData(copy(rd.mask), collect(rd.cellinds))

# because I cannot define a new copy method for DataFrames
function my_dataframe_copy(sdf::AbstractDataFrame)
    ret = DataFrame()
    for n in propertynames(sdf)
        ret[!,n] = sdf[:,n]
    end
    ret
end
# Helper functions

# `subsetgrid` starts the new grid at the lowest occupied cell along each axis, so
# the indices move down by exactly that many cells. Taking the shift from the
# indices, not from the float difference of the grids' origins, keeps it an exact
# integer for any cell size.
function shiftindices!(indices)
   indices[:,1] .-= minimum(indices[:,1]) - 1
   indices[:,2] .-= minimum(indices[:,2]) - 1
   indices
end

function subsetgrid(indices, grid)
   xmin = xrange(grid)[minimum(indices[:,1])]
   ymin = yrange(grid)[minimum(indices[:,2])]
   xcells = maxrange(indices[:,1]) + 1
   ycells = maxrange(indices[:,2]) + 1
   GridTopology(range(xmin, step = xcellsize(grid), length = xcells), range(ymin, step = ycellsize(grid), length = ycells))
end

function show(io::IO, com::SubComMatrix)
    sp = createsummaryline(speciesnames(com))
    si = createsummaryline(sitenames(com))
    println(io, "SubComMatrix with $(nspecies(com)) species in $(nsites(com)) sites\n\nSpecies names:\n$(sp)\n\nSite names:\n$(si)")
end

function show(io::IO, com::SubAssemblage)
    sp = createsummaryline(speciesnames(com))
    si = createsummaryline(sitenames(com))
    println(io, "SubAssemblage with $(nspecies(com)) species in $(nsites(com)) sites\n\nSpecies names:\n$(sp)\n\nSite names:\n$(si)")
end
