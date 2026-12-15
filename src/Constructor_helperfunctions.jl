
# Reading occurrence and coordinate tables.
#
# Each reader returns its result together with a list of notes saying how the
# input was interpreted; the public constructors print the notes as one `@info`
# when `verbose = true`.

function isWorldmapData(dat::DataFrames.DataFrame, latlong = true)
  DataFrames.ncol(dat) == 5 || return false

  if eltypet(dat[:, 1]) <: AbstractString
    if eltypet(dat[:, 4]) <: Number
      if eltypet(dat[:, 5]) <: Number
        latlong || return true # risky
        if minimum(skipmissing(dat[:, 4])) > -181 && maximum(skipmissing(dat[:, 4])) < 181
          if minimum(skipmissing(dat[:, 5])) > -91 && maximum(skipmissing(dat[:, 5])) < 91
            return true
          end
        end
      end
    end
  end
  false
end

const _OCCURRENCE_FORMATS = (:auto, :wide, :phylocom)
const _SINGLETABLE_FORMATS = (:auto, :worldmap)

function _checkformat(format::Symbol, allowed, context::AbstractString)
  format in allowed && return nothing
  if format === :worldmap
    throw(ArgumentError("`format = :worldmap` describes a single table that holds both occurrences and coordinates; pass it alone, as `Assemblage(table)`"))
  elseif format in _OCCURRENCE_FORMATS
    throw(ArgumentError("a `format = $(repr(format))` table holds no coordinates; pass the coordinates as a second argument, as `Assemblage(table, coords)`"))
  end
  throw(ArgumentError("unknown `format = $(repr(format))` for $context; use one of $(join(repr.(allowed), ", "))"))
end

# show the first few names, to make a misread table easy to spot
function _namepreview(names, n = 3)
  shown = join(first(names, n), ", ")
  length(names) > n ? shown * ", …" : shown
end

_notreal(x, colname, row) = ArgumentError("occurrence values must be numbers, but row $row of column `$colname` holds the $(typeof(x)) $(repr(x))")

function _convertvalue(::Type{T}, x, colname, row) where T
  try
    return convert(T, x)
  catch e
    e isa InexactError || rethrow()
    hint = T === Bool ? "; presence-absence values must be 0 or 1" : ""
    throw(ArgumentError("the value $x in row $row of column `$colname` cannot be stored as $T$hint"))
  end
end

# The value type `:auto` picks for a wide table: Bool if every value is 0 or 1,
# Int if every value is a whole number, Float64 otherwise
function _autovaluetype(dat::DataFrames.DataFrame)
  T = Bool
  for (colname, col) in zip(names(dat), eachcol(dat)), (row, x) in enumerate(col)
    ismissing(x) && continue
    x isa Real || throw(_notreal(x, colname, row))
    if T === Bool
      (x == 0 || x == 1) && continue
      T = Int
    end
    isinteger(x) && typemin(Int) <= x <= typemax(Int) || return Float64
  end
  T
end

function _autovaluereason(T)
  T === Bool && return "auto-detected: every value is 0 or 1"
  T === Int && return "auto-detected: whole numbers"
  "auto-detected: not all whole numbers"
end

# Missing and zero values are absences
function _tosparse(dat::DataFrames.DataFrame, ::Type{T}) where T <: Real
  is, js, vals = Int[], Int[], T[]
  for (j, (colname, col)) in enumerate(zip(names(dat), eachcol(dat))), (i, x) in enumerate(col)
    ismissing(x) && continue
    x isa Real || throw(_notreal(x, colname, i))
    iszero(x) && continue
    push!(is, i); push!(js, j); push!(vals, _convertvalue(T, x, colname, i))
  end
  sparse(is, js, vals, DataFrames.nrow(dat), DataFrames.ncol(dat))
end

function _valuesnote(occ, ::Type{T}, reason) where T
  T === Bool && return "values: presence-absence, stored as Bool ($reason)"
  nz = nonzeros(occ)
  span = isempty(nz) ? "" : ", nonzero values $(minimum(nz)) to $(maximum(nz))"
  "values: $(T <: Integer ? "abundances" : "numbers"), stored as $T ($reason)$span"
end

_looksphylocom(dat::DataFrames.DataFrame) = DataFrames.ncol(dat) == 3 && eltypest(dat)[3] <: AbstractString

# returns (ComMatrix, notes, generated), where `generated` says whether the site
# names were made up from row numbers because the table had none
function _readcommatrix(dat::DataFrames.DataFrame; format::Symbol = :auto, sitecolumns::Bool = true,
                       valuetype::Union{Nothing, Type{<:Real}} = nothing)
  _checkformat(format, _OCCURRENCE_FORMATS, "an occurrence table")
  if format === :phylocom || (format === :auto && _looksphylocom(dat))
    return _readphylocom(dat, valuetype, format === :auto, sitecolumns)
  end
  _readwide(dat, sitecolumns, valuetype, format === :auto)
end

function _readphylocom(dat::DataFrames.DataFrame, valuetype, auto::Bool, sitecolumns::Bool)
  DataFrames.ncol(dat) == 3 || throw(ArgumentError("`format = :phylocom` needs exactly three columns, [site, abundance, species], but the table has $(DataFrames.ncol(dat)): $(join(names(dat), ", "))"))
  sitename, abuname, spname = names(dat)
  sitecol, abucol, spcol = dat[!, 1], dat[!, 2], dat[!, 3]
  eltypet(abucol) <: Real || throw(ArgumentError("a Phylocom table holds abundances in its second column, but column `$abuname` holds $(eltypet(abucol))"))

  sites, species = unique(sitecol), unique(spcol)
  js, is = indexin(sitecol, sites), indexin(spcol, species)
  allones = all(x -> ismissing(x) || x == 0 || x == 1, abucol)
  T = valuetype === nothing ? (allones ? Bool : eltypet(abucol)) : valuetype

  rows, cols, vals = Int[], Int[], T[]
  for (r, x) in enumerate(abucol)
    (ismissing(x) || iszero(x)) && continue
    push!(rows, is[r]); push!(cols, js[r]); push!(vals, _convertvalue(T, x, abuname, r))
  end
  occ = sparse(rows, cols, vals, length(species), length(sites))   # duplicate rows are summed (or-ed for Bool)
  cm = ComMatrix{T}(occ, string.(species), string.(sites))

  how = auto ? "auto-detected: three columns, the third holds strings" : "format = :phylocom"
  notes = ["occurrences: Phylocom format [site, abundance, species] ($how)",
           "sites from column `$sitename` ($(_namepreview(sitenames(cm)))), species from column `$spname` ($(_namepreview(speciesnames(cm)))), values from column `$abuname`",
           "$(nspecies(cm)) species × $(nsites(cm)) sites",
           _valuesnote(occ, T, valuetype === nothing ? (allones ? "auto-detected: every abundance is 0 or 1" : "auto-detected: the abundance column's type") : "valuetype")]
  ndup = length(vals) - nnz(occ)
  ndup > 0 && push!(notes, "$ndup rows repeat a site–species pair; their values were $(T === Bool ? "combined" : "summed")")
  sitecolumns || push!(notes, "`sitecolumns = false` has no effect on a Phylocom table")
  cm, notes, false
end

function _readwide(dat::DataFrames.DataFrame, sitecolumns::Bool, valuetype, auto::Bool)
  rowkind, colkind = sitecolumns ? ("species", "sites") : ("sites", "species")
  rownoun, colnoun = sitecolumns ? ("species", "site") : ("site", "species")
  # a first column that does not hold numbers holds the row names
  if DataFrames.ncol(dat) > 0 && !(eltypet(dat[!, 1]) <: Real)
    rownames = string.(dat[!, 1])
    rowsource = "column `$(names(dat)[1])`"
    vals = dat[!, 2:end]
    rowsgenerated = false
  else
    rownames = string.(1:DataFrames.nrow(dat))
    rowsource = "row numbers, as the first column holds numbers"
    vals = dat
    rowsgenerated = true
  end
  colnames = names(vals)

  T = valuetype === nothing ? _autovaluetype(vals) : valuetype
  occ = _tosparse(vals, T)
  sitecolumns || (occ = permutedims(occ))
  species, sites = sitecolumns ? (rownames, colnames) : (colnames, rownames)
  cm = ComMatrix{T}(occ, species, sites)

  how = auto ? "auto-detected, as it is not three columns with strings in the third" : "format = :wide"
  notes = ["occurrences: wide format, $rowkind as rows and $colkind as columns ($how; `sitecolumns = $sitecolumns`)",
           "$rownoun names from $rowsource ($(_namepreview(rownames))); $colnoun names from the column headers ($(_namepreview(colnames)))",
           "$(nspecies(cm)) species × $(nsites(cm)) sites",
           _valuesnote(occ, T, valuetype === nothing ? _autovaluereason(T) : "valuetype")]
  cm, notes, rowsgenerated && !sitecolumns
end

function parsesingleDataFrame(occ::DataFrames.DataFrame; format::Symbol = :auto)
  _checkformat(format, _SINGLETABLE_FORMATS, "a single table")
  if format === :auto
    isWorldmapData(occ) || throw(ArgumentError("without coordinates, the table must be in worldmap format: five columns [species, (ignored), (ignored), longitude, latitude], with the species names as strings and longitudes and latitudes in range. Pass `format = :worldmap` for projected coordinates or numeric species codes, or pass the coordinates as a second argument."))
    how = "auto-detected: five columns, strings first, then longitude and latitude in range"
  else
    DataFrames.ncol(occ) == 5 || throw(ArgumentError("`format = :worldmap` needs five columns [species, (ignored), (ignored), x, y], but the table has $(DataFrames.ncol(occ)): $(join(names(occ), ", "))"))
    eltypet(occ[!, 4]) <: Real && eltypet(occ[!, 5]) <: Real ||
      throw(ArgumentError("`format = :worldmap` needs numeric coordinates in columns 4 and 5, but they hold $(eltypet(occ[!, 4])) and $(eltypet(occ[!, 5]))"))
    how = "format = :worldmap"
  end
  coords = occ[!, 4:5]
  xname, yname = names(coords)
  coords[!, :sites] = createsitenames(coords)
  occ = DataFrame(site = coords[!, :sites], abu = ones(Int, DataFrames.nrow(occ)), species = occ[!, 1])
  coords = unique(coords, :sites)
  notes = ["occurrences: worldmap format [species, –, –, x, y] ($how), one record per row",
           "coordinates: x = `$xname`, y = `$yname`; each distinct coordinate pair is a site"]
  occ, coords, notes
end

_colindex(dat::DataFrames.DataFrame, c::Integer, kw) =
  1 <= c <= DataFrames.ncol(dat) ? Int(c) : throw(ArgumentError("`$kw`: there is no column $c; the coordinate table has $(DataFrames.ncol(dat)) columns"))

function _colindex(dat::DataFrames.DataFrame, c::Union{Symbol, AbstractString}, kw)
  i = DataFrames.columnindex(dat, c)
  i > 0 || throw(ArgumentError("`$kw`: there is no column `$c`; the coordinate table's columns are $(join(names(dat), ", "))"))
  i
end

# `sitecol` is a column of the coordinate table, or a vector of site names, one per coordinate row
_namesgiven(sitecol) = sitecol isa AbstractVector

function _givennames(sitecol::AbstractVector, nrows::Integer)
  length(sitecol) == nrows || throw(DimensionMismatch("`sitecol` gives $(length(sitecol)) site names, but the coordinates have $nrows rows; pass one name per coordinate row, in the order of the rows"))
  ("the `sitecol` vector", [String(string(x)) for x in sitecol])
end

# returns ([x y] matrix, site names, notes); the site names are `nothing` or
# (where they came from, names as Strings)
function _readcoords(dat::DataFrames.DataFrame; xycols = nothing, sitecol = nothing)
  cols = names(dat)
  numeric = [eltypet(c) <: Real for c in eachcol(dat)]
  given = _namesgiven(sitecol)
  si = sitecol === nothing || given ? nothing : _colindex(dat, sitecol, "sitecol")
  if xycols !== nothing
    length(xycols) == 2 || throw(ArgumentError("`xycols` must give two columns, x then y"))
    xi, yi = _colindex(dat, xycols[1], "xycols"), _colindex(dat, xycols[2], "xycols")
    how = "xycols"
    if si === nothing && !given   # a single column besides x and y holds the site names
      rest = setdiff(eachindex(cols), (xi, yi))
      length(rest) == 1 && (si = only(rest))
    end
  elseif si === nothing && length(cols) == 2 && all(numeric)
    xi, yi = 1, 2
    how = "the table's two columns"
  elseif si === nothing && length(cols) == 3 && count(!, numeric) == 1
    xi, yi = findall(numeric)
    given || (si = findfirst(!, numeric))
    how = "guessed: the two numeric columns, in order"
  elseif si !== nothing && length(cols) == 3 && all(numeric[setdiff(1:3, si)])
    xi, yi = setdiff(1:3, si)
    how = "the two columns besides `sitecol`"
  else
    throw(ArgumentError("cannot tell which coordinate columns hold x and y: expected two numeric columns [x, y], or three columns of which one holds the site names and is not numeric (or is named by `sitecol`), but got $(join(cols, ", ")). Pass `xycols = (:x, :y)` to choose them."))
  end
  for i in (xi, yi)
    numeric[i] || throw(ArgumentError("coordinate column `$(cols[i])` must hold numbers, but holds $(eltypet(dat[!, i]))"))
  end
  si === nothing || !(si in (xi, yi)) || throw(ArgumentError("the site column `$(cols[si])` cannot also be the x or y column"))

  note = "coordinates: x = `$(cols[xi])`, y = `$(cols[yi])` ($how)"
  unused = cols[setdiff(eachindex(cols), something.((xi, yi, si), 0))]
  isempty(unused) || (note *= "; not used: " * join(("`$c`" for c in unused), ", "))
  sitenames = given ? _givennames(sitecol, DataFrames.nrow(dat)) :
              si === nothing ? nothing : ("column `$(cols[si])`", [String(string(x)) for x in dat[!, si]])
  given && (note *= "; site names from the `sitecol` vector")
  Matrix(dat[!, [xi, yi]]), sitenames, [note]
end

# returns (coordinate matrix, site names, notes), as `_readcoords`
function _coordmatrix(coords::AbstractMatrix; xycols = nothing, sitecol = nothing)
  sitecol === nothing || _namesgiven(sitecol) ||
    throw(ArgumentError("a coordinate matrix has no column of site names for `sitecol = $(repr(sitecol))`; pass the site names as a vector, `sitecol = names`, one per row"))
  sitenames = sitecol === nothing ? nothing : _givennames(sitecol, size(coords, 1))
  notes = sitecol === nothing ? String[] : ["coordinates: site names from the `sitecol` vector"]
  xycols === nothing && return coords, sitenames, notes
  length(xycols) == 2 && all(c -> c isa Integer, xycols) ||
    throw(ArgumentError("for a coordinate matrix, `xycols` must be two column numbers"))
  coords[:, collect(xycols)], sitenames, vcat(["coordinates: x = column $(xycols[1]), y = column $(xycols[2]) of the coordinate matrix (xycols)"], notes)
end

function _coordmatrix(coords; xycols = nothing, sitecol = nothing)
  Tables.istable(coords) || throw(ArgumentError("coordinates must be a two-column matrix [x y] or a table (a DataFrame, CSV.File or any other Tables.jl source), not a $(typeof(coords))"))
  _readcoords(DataFrames.DataFrame(coords; copycols = false); xycols, sitecol)
end

# Pairs the sites of `occ` with the rows of `coords`; returns (occ, coords, note).
# `coordnames` is `nothing` or (where the names came from, names), from `_readcoords`.
# `generated` says that the occurrence site names were made up from row numbers.
function _aligncoords(occ::ComMatrix, coords::AbstractMatrix, coordnames, match::Bool, generated::Bool)
  coordnames === nothing &&
    return occ, coords, "sites are paired with coordinates by position (row i of the coordinates is site i), as the coordinates have no site names"
  col, cnames = coordnames
  match || return occ, coords, "sites are paired with coordinates by position (`match_to_coords = false`), and the site names in $col are not used"

  seen, repeated = Set{String}(), String[]
  for n in cnames
    n in seen ? push!(repeated, n) : push!(seen, n)
  end
  isempty(repeated) || throw(ArgumentError("the coordinates' site names ($col) repeat $(_namepreview(unique(repeated))); each site needs a single row of coordinates"))

  # occurrences without site names of their own take the coordinates' names
  generated = generated || sitenames(occ) == ["site$i" for i in 1:nsites(occ)]
  if generated
    length(cnames) == nsites(occ) || throw(DimensionMismatch("the occurrences have no site names, so their $(nsites(occ)) sites can only be paired with coordinates by position, but the coordinates have $(length(cnames)) rows"))
    renamed = ComMatrix{eltype(occurrences(occ))}(occurrences(occ), speciesnames(occ), cnames)
    return renamed, coords, "sites are paired with coordinates by position, as the occurrences have no site names, and are named from $col ($(_namepreview(cnames)))"
  end

  idx = indexin(sitenames(occ), cnames)
  unmatched = sitenames(occ)[isnothing.(idx)]
  isempty(unmatched) || throw(ArgumentError("$(length(unmatched)) of the $(nsites(occ)) occurrence sites have no row in the coordinates' site names ($col): $(_namepreview(unmatched, 5)) (the coordinates name $(_namepreview(cnames))). Sites are matched to coordinates by name: make the names agree, choose the site column with `sitecol`, or pass `match_to_coords = false` to pair them by position."))
  idx = Int.(idx)
  note = "sites matched to coordinates by name, using $col"
  idx == eachindex(idx) || (note *= "; the coordinate rows were reordered to the order of the sites")
  extra = length(cnames) - nsites(occ)
  extra > 0 && (note *= "; $extra coordinate rows for sites that are not in the occurrences were dropped")
  occ, coords[idx, :], note
end

function _report(what::AbstractString, notes, keywords::AbstractString)
  @info string(what, " read the input as follows:\n", join(("  - " * n for n in notes), "\n"),
               "\nSet $keywords to change this, or `verbose = false` to silence this message.")
end

function dropspecies!(occ::SpeciesData)
  occur = occurring(occ)
  occ.commatrix = occ.commatrix[occur, :]
  occ.traits = occ.traits[occur,:]
end

function dropbyindex!(site::Locations{PointData}, indicestokeep)
  site.coords = PointData(site.coords.coords[indicestokeep,:])
  site.sitestats = site.sitestats[indicestokeep,:]
end

# these functions will be removed eventually
maxrange(x) = diff([extrema(x)...])[1]

function dropbyindex!(site::Locations{GridData}, indicestokeep)
  site.coords.indices = site.coords.indices[indicestokeep,:]
  site.sitestats = site.sitestats[indicestokeep,:]
  newgrid = subsetgrid(site.coords.indices, site.coords.grid)
  shiftindices!(site.coords.indices)
  site.coords.grid = newgrid
end

# Raster-backed sites keep the whole domain mask (a subset is still drawn on the
# same map, as for `copy`); only the per-site cells and sitestats are subset.
function dropbyindex!(site::Locations{<:RasterData}, indicestokeep)
  site.coords = RasterData(site.coords.mask, site.coords.cellinds[indicestokeep])
  site.sitestats = site.sitestats[indicestokeep,:]
end

function dropsites!(occ::ComMatrix, site::SELocations)
  hasspecies = occupied(occ)
  kept = occ[:, hasspecies]      # subsets occurrences and sitenames together
  occ.occurrences = kept.occurrences
  occ.sitenames = kept.sitenames
  dropbyindex!(site, hasspecies)
end

dropsites!(occ::SpeciesData, site::SELocations) = dropsites!(occ.commatrix, site)

function createsitenames(coords::AbstractMatrix)
  size(coords, 2) == 2 || error("Only defined for matrices with two columns")
  mapslices(x->"$(x[1])_$(x[2])", coords, dims = 2)
end

function createsitenames(coords::DataFrames.DataFrame)
  size(coords, 2) == 2 || error("Only defined for matrices with two columns")
  ["$(coords[i,1])_$(coords[i,2])" for i in 1:DataFrames.nrow(coords)]
end

_floatcoords(coords::AbstractMatrix) = nonmissingtype(eltype(coords)) <: AbstractFloat ? coords : float.(coords)

# The regular grid the coordinates lie on, or a string saying why they do not
# form one. Integer coordinates are read as floats.
function _gridtopology(coords::AbstractMatrix, tolerance = sqrt(eps()))
  any(ismissing, coords) && return "the coordinates contain missing values"
  fc = _floatcoords(coords)
  xs = _gridaxis(fc[:, 1], tolerance)
  xs isa AbstractRange || return "the x coordinates $xs"
  ys = _gridaxis(fc[:, 2], tolerance)
  ys isa AbstractRange || return "the y coordinates $ys"
  GridTopology(xs, ys)
end

function creategrid(coords::AbstractMatrix{<:Union{Real, Missing}}, tolerance = sqrt(eps()))
  grid = _gridtopology(coords, tolerance)
  grid isa GridTopology || throw(ArgumentError("the coordinates do not form a regular grid: $grid"))
  grid
end

# One axis of the grid: a range, or a string saying why the values are not on one.
# could allow for n-dimensional binning, using code from StatsBase.Histogram
function _gridaxis(x, tolerance = sqrt(eps()))
  sux = sort(unique(x))
  difx = diff(sux)
  length(difx) == 0 && return "have only one distinct value" #TODO allow grids one cell wide
  rudifxmin, rudifxmax = extrema(unique(difx))
  if rudifxmax/rudifxmin < tolerance
    filter!(x->x>rudifxmax * tolerance, difx)
    rudifxmin, rudifxmax = extrema(unique(difx))
  end

  err1 = rudifxmax - rudifxmin
  if err1 > tolerance
    xx = [1, rudifxmax / rudifxmin]
    err2 = maximum(abs.(floor.(xx) - xx))
    err2 > tolerance && return "are not evenly spaced (to a tolerance of $tolerance)"
    difx = difx[difx .< rudifxmin + tolerance]
  end

  cellsize = mean(difx)
  min = minimum(sux)
  cellnumber = round(Int, maxrange(sux) / cellsize) + 1

  range(min, step = cellsize, length = cellnumber)
end

function getindices(coords::AbstractMatrix{<:Union{AbstractFloat, Missing}}, grid::GridTopology, tolerance = 2*sqrt(eps()))
  index1 = 1 .+ floor.(Int,(coords[:,1] .- xmin(grid) .+ 0.5xcellsize(grid)) ./ xcellsize(grid) .+ tolerance)
  index2 = 1 .+ floor.(Int,(coords[:,2] .- ymin(grid) .+ 0.5ycellsize(grid)) ./ ycellsize(grid) .+ tolerance)
  hcat(index1, index2)
end
