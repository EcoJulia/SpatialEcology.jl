__precompile__(true)
module SpatialEcology

using DataFrames
import DataFramesMeta: @with
using SparseArrays
using Statistics
using RandomBooleanMatrices
import RandomNumbers.Xorshifts: Xoroshiro128Plus
import RandomBooleanMatrices: matrixrandomizer

import EcoBase
import EcoBase: asindices, nthings, nplaces, occupancy, richness, nrecords, placenames, thingnames,
        placenames!, thingnames!,
        occurring, noccurring, occupied, noccupied, occurrences,
        placeoccurrences, thingoccurrences, cooccurring, places, things,
        indices, coordinates, xcells, ycells, cells, xmin, xmax, ymin, ymax,
        xrange, yrange, xcellsize, ycellsize, cellsize, getcoords

import RecipesBase
import Base: copy, getindex, setindex!, size, show, summary, view
import StatsBase: nquantile
import Distances: pairwise, PreMetric

export ComMatrix, Assemblage  #types and their constructors
export AbstractComMatrix
export RasterData, to_raster, to_rasterseries, richness_raster, domain, cellindices
export nspecies, nsites, occupancy, richness, nrecords, sitenames, speciesnames, coordinates
export occurring, noccurring, occupied, noccupied, occurrences, cooccurring
export traits, sitestats, sitestatnames, traitnames, commatrix
export addtraits!, addsitestats!
export sitenames!, speciesnames!
export asquantiles, asquantiles!
export coordstype
export xcells, ycells, cells, xmin, xmax, ymin, ymax, xrange, yrange, xcellsize, ycellsize, cellsize, boundingbox #it is possible that I will export none of these
export sitetotals, speciestotals, getspecies, getsite
export groupspecies, groupsites
export coarsen
export @with, @traits, @sitestats
export matrixrandomizer, matrixrandomizations
export dispersionfield
export pairwise

include("OccMatrix.jl")
include("DataTypes.jl")
include("Constructor_helperfunctions.jl")
include("Constructors.jl")
include("Sparse_matrixfunctions.jl")
include("Conveniencefunctions.jl")
include("ComMatrix.jl")
include("Subsetting.jl")
include("GetandSetdata.jl")
include("Gridfunctions.jl")
include("Grouping.jl")
include("Operations.jl")
include("Randomizations.jl")
include("PlotRecipes.jl")

# Raster integration lives in `ext/RastersExt.jl`, loaded when the user does
# `using Rasters`. These are the generic functions that extension populates;
# declared here so they are part of the public API and can be exported even
# when Rasters is not loaded. Calling one without Rasters loaded gives the
# standard "no method matching" error pointing at the missing argument types.
"""
    to_raster(values, asm; missingval)

Scatter `values`, one per site of the raster-backed assemblage `asm` (or of a
site view of it), onto its [`domain`](@ref) raster. Cells without a site take
`missingval`, which defaults to `NaN` for floating-point values and to `0`
otherwise; issue #111 is about making these cells `missing`. Needs Rasters to be
loaded.
"""
function to_raster end

"""
    to_rasterseries(asm)

One `Bool` raster per species of the raster-backed assemblage `asm`, on its
[`domain`](@ref) grid and `true` where the species occurs, as a `RasterSeries`
named by species. Needs Rasters to be loaded.
"""
function to_rasterseries end

"""
    richness_raster(asm)

The species richness of each site of the raster-backed assemblage `asm`, as a
raster made by [`to_raster`](@ref): cells without a site are `0`, the same as
sites without species (issue #111). Needs Rasters to be loaded.
"""
function richness_raster end

end # module
