# Spatial joins: putting data on sites by where it is rather than by site name
# (#35). The core finds the site each coordinate falls in; the Rasters extension
# uses the same machinery to put raster covariates on sites.

# The cell along one axis that `v` falls in, given that axis's n + 1 cell edges
# in either direction: 1 to n, or 0 when `v` is outside the grid or missing.
# Each cell holds its lower edge in value order and not its upper one, except
# that the outermost upper edge belongs to the last cell, so the whole extent of
# the grid is covered.
function _bin(edges, v)
    ismissing(v) && return 0
    n = length(edges) - 1
    if first(edges) <= last(edges)
        first(edges) <= v <= last(edges) || return 0
        return min(searchsortedlast(edges, v), n)
    else
        last(edges) <= v <= first(edges) || return 0
        # the first edge at or below v is the lower edge of the cell before it
        return max(searchsortedfirst(edges, v; rev = true) - 1, 1)
    end
end

# xcells × ycells, holding the site in each cell of the grid, or 0 where a cell
# is not a site. Where two sites share a cell the first one wins.
function _sitelut(g::SEGrid)
    ind = indices(g)
    lut = zeros(Int, xcells(g), ycells(g))
    for k in axes(ind, 1)
        i, j = ind[k, 1], ind[k, 2]
        lut[i, j] == 0 && (lut[i, j] = k)
    end
    lut
end

# The site that each coordinate pair falls in, by position, or 0 for none.
function _sitesat(g::SEGrid, x, y; maxdist = nothing)
    isnothing(maxdist) || throw(ArgumentError("`maxdist` only applies to point sites; a gridded site takes the coordinates that fall in its cell"))
    xe, ye = EcoBase.xedges(g), EcoBase.yedges(g)
    lut = _sitelut(g)
    map(x, y) do xi, yi
        i, j = _bin(xe, xi), _bin(ye, yi)
        (i == 0 || j == 0) ? 0 : lut[i, j]
    end
end

# Point sites have no cell, so a coordinate goes to the nearest site, if that is
# within `maxdist` (Euclidean, in coordinate units). Ties go to the first site.
function _sitesat(p::SEPoints, x, y; maxdist = nothing)
    isnothing(maxdist) && throw(ArgumentError("matching coordinates to point sites needs `maxdist`, the largest distance (in coordinate units) at which the nearest site still counts as a match"))
    c = coordinates(p)
    map(x, y) do xi, yi
        (ismissing(xi) || ismissing(yi)) && return 0
        best, bestd = 0, Inf
        for k in axes(c, 1)
            d = hypot(c[k, 1] - xi, c[k, 2] - yi)
            if d < bestd
                best, bestd = k, d
            end
        end
        bestd <= maxdist ? best : 0
    end
end

"""
    locatesites(asm, x, y; maxdist = nothing)

The name of the site that each coordinate pair `(x[i], y[i])` falls in, or
`missing` where it falls in no site. On a grid (`GridData` or raster-backed
sites) that is the site whose cell contains the point. Point sites have no cell,
so the point goes to the nearest site, if that is within `maxdist` (Euclidean
distance, in coordinate units), which they require.

The coordinates must be in the assemblage's coordinate system. Combined with a
join by name this places any table on the sites, aggregated however you like:

```julia
df.site = locatesites(asm, df.lon, df.lat)
agg = combine(groupby(dropmissing(df, :site), :site), :temp => mean => :temp)
addsitestats!(asm, agg, :site)
```

[`addsitestats!`](@ref) with a tuple of coordinate columns does this in one step.
"""
function locatesites(asm::SEAssemblage, x::AbstractVector, y::AbstractVector; maxdist = nothing)
    length(x) == length(y) || throw(DimensionMismatch("got $(length(x)) x and $(length(y)) y coordinates"))
    k = _sitesat(getcoords(places(asm)), x, y; maxdist = maxdist)
    names = sitenames(asm)
    Union{Missing, eltype(names)}[i == 0 ? missing : names[i] for i in k]
end

# The column that carries each row's site through the join. It joins by
# position rather than by name, since `sitestats(asm).sites` need not match
# `sitenames(asm)` when a user supplied the sitestats.
const _SITEKEY = :__spatialjoin_site

"""
    addsitestats!(asm::Assemblage, newsites::DataFrames.DataFrame, coords::Tuple{Symbol, Symbol}; fun = nothing, maxdist = nothing, validate = true, tolerance = 0.5, makeunique = false)

Add the columns of `newsites` to the site statistics of `asm` by location: each
row goes to the site its coordinates, in the columns `coords = (xcol, ycol)`,
fall in, as [`locatesites`](@ref) finds it. Point sites need `maxdist`. Rows that
fall in no site are dropped, and sites that get no row get `missing`. The
coordinate columns themselves are not added.

Without `fun`, each site may get at most one row. With `fun`, every site's rows
are combined column by column with `fun` (e.g. `mean`, `maximum`, or `length`
to count them), skipping missing values; a site whose values in a column are
all missing gets `missing`. The columns keep their names, so columns that `asm`
already has are replaced, and the call can be repeated; pass `makeunique = true`
to keep both, with the new columns suffixed.

With `validate`, the call reports how many rows and sites matched, and aborts if
neither the share of rows placed on a site nor the share of sites that got a row
reaches `tolerance`.
"""
function addsitestats!(asm::Assemblage, newsites::DataFrames.DataFrame, coords::Tuple{Symbol, Symbol}; fun = nothing, maxdist = nothing, validate = true, tolerance = 0.5, makeunique = false)
    xcol, ycol = coords
    "sites" in names(newsites) && throw(ArgumentError("the new data has a column called `sites`, which would replace the site names in the site statistics; rename or drop it first"))
    k = _sitesat(getcoords(places(asm)), newsites[!, xcol], newsites[!, ycol]; maxdist = maxdist)
    placed = k .!= 0
    nrows, nplaced, nsite = length(k), count(placed), nsites(asm)
    nhit = length(unique(k[placed]))

    if validate
        nplaced == 0 && error("None of the $nrows rows falls in a site, aborting join")
        println("$nplaced of $nrows rows fall in a site,\n",
                "\t$(round(100*nhit/nsite, sigdigits = 3))% of $nsite sites in the Assemblage get data\n",
                "\t$(round(100*nplaced/nrows, sigdigits = 3))% of $nrows rows in the new sitestats data are placed\n")
        max(nhit/nsite, nplaced/nrows) < tolerance && error("Aborting join, as fit was smaller than the tolerance of $tolerance . To perform the join decrease the tolerance value")
    end

    values = select(newsites[placed, :], Not([xcol, ycol]))
    values[!, _SITEKEY] = k[placed]
    if isnothing(fun)
        nhit < nplaced && error("Several rows fall in the same site ($nplaced rows on $nhit sites). Pass `fun` to combine them, e.g. `fun = mean`, or `fun = length` to count them")
    else
        cols = setdiff(names(values), [string(_SITEKEY)])
        values = combine(groupby(values, _SITEKEY), [c => (v -> _skipcombine(fun, v)) => c for c in cols])
    end

    old = DataFrames.DataFrame(asm.site.sitestats; copycols = false)
    old[!, _SITEKEY] = 1:nsite
    joined = replacingjoin(old, values, _SITEKEY, "site statistic", makeunique = makeunique)
    asm.site.sitestats = select!(joined, Not(_SITEKEY))
    nothing
end

function _skipcombine(fun, v)
    vals = collect(skipmissing(v))
    isempty(vals) ? missing : fun(vals)
end
