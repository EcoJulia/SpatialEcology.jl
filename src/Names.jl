#--------------------------------------------------------------------------
# Species and site names
#
# The community matrix is the one place an Assemblage stores its species and site
# names. The getters hand them out as read-only views, and the `name` column of the
# traits and the `sites` column of the sitestats are such views too, so the tables
# show the matrix's names without keeping a copy that could drift from them.
# `speciesnames!`/`sitenames!` rename by writing the matrix's vectors in place, so
# the views follow.

"""
    SpatialEcology.ReadOnlyNames

A read-only view of a vector of species or site names. `speciesnames` and
`sitenames` return one, and in an `Assemblage` the `name` column of the traits and
the `sites` column of the sitestats are one: a view of the names stored in the
community matrix. Writing into one throws; rename with `speciesnames!` or
`sitenames!`, and `copy` one to get a `Vector{String}` of your own.
"""
struct ReadOnlyNames{V<:AbstractVector{String}} <: AbstractVector{String}
    names::V
end

Base.size(n::ReadOnlyNames) = size(n.names)
Base.IndexStyle(::Type{<:ReadOnlyNames}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(n::ReadOnlyNames, i::Int) = n.names[i]
Base.dataids(n::ReadOnlyNames) = Base.dataids(n.names)

# Writing, and the resizing DataFrames does to add or delete rows, all throw. As the
# names come first in their table, a row operation on it fails before anything moves.
_readonlyerror(args...) = throw(ArgumentError("species and site names are read-only here. Rename them with speciesnames! or sitenames!; the rows of the traits and sitestats must stay in species and site order, so sort or filter a copy (sort(traits(asm), col))."))
Base.setindex!(n::ReadOnlyNames, v, i::Int) = _readonlyerror()
for f in (:resize!, :deleteat!, :keepat!, :empty!, :push!, :pushfirst!, :append!, :prepend!, :insert!, :splice!)
    @eval Base.$f(n::ReadOnlyNames, args...) = _readonlyerror()
end

_readonly(x::ReadOnlyNames) = x
_readonly(x::AbstractVector{String}) = ReadOnlyNames(x)
_readonly(x::AbstractVector) = ReadOnlyNames(String[string(s) for s in x])

# Whether `col` is the read-only view of exactly the vector `names`.
_islinked(col, names) = col isa ReadOnlyNames && col.names === names

# The new names as a fresh Vector{String}, after checking that there is one per
# species (or site), that none is missing and that no two are alike. Renames and
# constructors check here before writing anything, so a failure changes nothing.
function _newnames(newnames::AbstractVector, n::Integer, what::AbstractString)
    length(newnames) == n ||
        throw(ArgumentError("expected $n $what names, got $(length(newnames))"))
    any(ismissing, newnames) && throw(ArgumentError("$what names cannot be missing"))
    names = String[string(x) for x in newnames]
    _checkunique(names, what)
    names
end

function _checkunique(names::AbstractVector, what::AbstractString)
    allunique(names) && return nothing
    seen, dups = Set{String}(), String[]
    for nm in names
        nm in seen ? push!(dups, nm) : push!(seen, nm)
    end
    throw(ArgumentError("$what names must be unique, but $(join(repr.(unique(dups)), ", ")) appear$(length(unique(dups)) == 1 ? "s" : "") more than once"))
end

# Put `col` first, without copying any column, so that an in-place row operation on
# the table (sort!, deleteat!, ...) reaches the read-only column first and throws
# before it has changed anything.
function _namesfirst!(df::DataFrames.DataFrame, col::Symbol)
    DataFrames.columnindex(df, col) == 1 || DataFrames.select!(df, col, DataFrames.Not(col))
    df
end

# Make `col` of a standalone table (a Locations not yet in an Assemblage) hold its
# own names as Strings, numbering the rows if there is no such column.
function _ownnames!(df::DataFrames.DataFrame, col::Symbol, what::AbstractString)
    n = DataFrames.nrow(df)
    if col in propertynames(df)
        df[!, col] isa ReadOnlyNames &&
            throw(ArgumentError("this table's `$col` column belongs to an Assemblage; pass a copy of the table"))
        names = _newnames(df[!, col], n, what)
    else
        names = string.(1:n)
    end
    df[!, col] = names
    _namesfirst!(df, col)
end

# Make `col` of `df` the read-only view of `names`, the community matrix's own
# vector. A column the table already has must hold the same names in the same
# order. A table that is already linked to another community matrix is refused, so
# no two objects ever share one table.
function _linknames!(df::DataFrames.DataFrame, col::Symbol, names::Vector{String}, what::AbstractString)
    if col in propertynames(df)
        c = df[!, col]
        if c isa ReadOnlyNames
            c.names === names ||
                throw(ArgumentError("this table's `$col` column already shows the $what names of another Assemblage; pass a copy of the table (or of its `places`/`things`)"))
        else
            _matchnames(c, names, col, what)
        end
    end
    df[!, col] = ReadOnlyNames(names)
    _namesfirst!(df, col)
end

function _matchnames(col::AbstractVector, names::AbstractVector{String}, colname::Symbol, what::AbstractString)
    length(col) == length(names) ||
        throw(DimensionMismatch("the `$colname` column has $(length(col)) rows for $(length(names)) $what"))
    for (i, (x, nm)) in enumerate(zip(col, names))
        (!ismissing(x) && string(x) == nm) ||
            throw(ArgumentError("the `$colname` column does not match the $what names of the community matrix: row $i is $(repr(x)), but $what $i is $(repr(nm))"))
    end
    nothing
end

# Put the read-only column back if it has been replaced, removed or moved, as
# DataFrames lets anyone do (`df.name = v`, `df.name .= v`, `select!`). The getters
# call this, so a table read through SpatialEcology always shows the matrix's names.
function _repairnames!(df::DataFrames.DataFrame, col::Symbol, names::Vector{String}, what::AbstractString)
    if !(col in propertynames(df) && _islinked(df[!, col], names))
        setter, table, plural = what == "species" ? ("speciesnames!", "traits", "species") : ("sitenames!", "sitestats", "sites")
        @warn "The `$col` column of the $table shows the $what names of the community matrix and cannot be replaced; it has been restored. Rename $plural with $setter."
        df[!, col] = ReadOnlyNames(names)
    end
    _namesfirst!(df, col)
end
