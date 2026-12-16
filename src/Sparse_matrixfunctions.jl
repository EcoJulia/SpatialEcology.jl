
# colsum, rowsum, nzrows and nzcols are this package's own functions, not EcoBase's
# of the same names. EcoBase's `occurring`, `occupied`, `richness` and `occupancy`
# call EcoBase's, so for occurrence matrices and views of them those are pointed
# here. Only for our own storage: methods for every sparse matrix would also change
# what other packages get from EcoBase, as these count stored entries, which is
# only right because an OccMatrix never stores zeros.
const _Occurrences = Union{OccMatrix, SubArray{<:Any, 2, <:OccMatrix}}
EcoBase.colsum(x::_Occurrences) = colsum(x)
EcoBase.rowsum(x::_Occurrences) = rowsum(x)
EcoBase.nzrows(x::_Occurrences) = nzrows(x)
EcoBase.nzcols(x::_Occurrences) = nzcols(x)

# Generic column/row sums, which the Bool and SubArray methods below specialize.
# Shape (1×N / N×1) matches EcoBase's — call sites wrap these in `vec` (see
# sitetotals/speciestotals).
colsum(x::AbstractMatrix) = sum(x, dims = 1)
rowsum(x::AbstractMatrix) = sum(x, dims = 2)

# Functions for sparse array view sums - from https://discourse.julialang.org/t/slow-arithmetic-on-views-of-sparse-matrices/3644

function rowsum(x::SubArray{T,2,P}) where {T,P<:AbstractSparseCSC}
    pi = parentindices(x)
    (x.parent * sparse(pi[2], ones(Int, length(pi[2])), ones(Int, length(pi[2])), size(x.parent, 2), 1))[pi[1]]
end

function rowsum(x::AbstractSparseCSC{Bool})
    active = zeros(Int, size(x, 1))
    rv = rowvals(x)
    @inbounds for i in 1:nnz(x)
        active[rv[i]] += 1
    end
    active
end

colsum(x::AbstractSparseCSC{Bool}) = diff(SparseArrays.getcolptr(x))

# Reads only the columns in the view, so a small view of a large matrix is fast.
function colsum(x::SubArray{T,2,P}) where {T,P<:AbstractSparseCSC}
    rows, cols = parentindices(x)
    times = zeros(Int, size(x.parent, 1))   # how often the view holds each row
    for r in rows
        times[r] += 1
    end
    rv, nz = rowvals(x.parent), nonzeros(x.parent)
    ret = zeros(typeof(zero(T) * 1), length(cols))
    @inbounds for (k, c) in enumerate(cols), i in nzrange(x.parent, c)
        ret[k] += nz[i] * times[rv[i]]
    end
    ret
end

# Functions for finding nonzero rows and columns from Dan Getz, http://stackoverflow.com/questions/43968445/identify-which-rows-or-columns-have-values-in-sparse-matrix

# Index types without a method of their own, such as `Vector{Int32}`
nzrows(b::SubArray{T,2,P} where {T,P<:AbstractSparseCSC}) = nzrows(_intview(b))
nzcols(b::SubArray{T,2,P} where {T,P<:AbstractSparseCSC}) = nzcols(_intview(b))
_intview(b) = view(parent(b), map(i -> collect(Int, i), parentindices(b))...)

function nzrows(a::AbstractSparseCSC)
    active = falses(size(a, 1))
    rv = rowvals(a)
    @inbounds for i in 1:nnz(a)
        active[rv[i]] = true
    end
    findall(active)
end

function nzcols(a::AbstractSparseCSC)
    cp = SparseArrays.getcolptr(a)
    findall(i -> cp[i] < cp[i+1], 1:size(a, 2))
end

inrange(v,r) = searchsortedlast(v,last(r))>=searchsortedfirst(v,first(r))

function sortedintersecting(v1, v2)
    i,j = firstindex(v1), firstindex(v2)
    @inbounds while i <= lastindex(v1) && j <= lastindex(v2)
        if v1[i] == v2[j] return true
        elseif v1[i] > v2[j] j += 1
        else i += 1
        end
    end
    return false
end

function nzcols(b::SubArray{T,2,P,Tuple{Vector{Int64},Vector{Int64}}} where {T,P<:AbstractSparseCSC}
  )
    pi = parentindices(b)
    brows = sort(unique(pi[1]))
    @inbounds return [k
      for (k,i) in enumerate(pi[2])
      if !isempty(nzrange(b.parent, i)) &&
        sortedintersecting(rowvals(b.parent)[nzrange(b.parent,i)], brows)]
end

function nzcols(b::SubArray{T,2,P,M} where {T,P<:AbstractSparseCSC, M<:Tuple{AbstractUnitRange{Int64},AbstractUnitRange{Int64}}}
  )
    pi = parentindices(b)
    @inbounds return collect(i+1-first(pi[2])
      for i in pi[2]
      if !isempty(nzrange(b.parent, i)) &&
        inrange(rowvals(b.parent)[nzrange(b.parent,i)], pi[1]))
end

function nzcols(b::SubArray{T,2,P,M} where {T,P<:AbstractSparseCSC, M<:Tuple{AbstractUnitRange{Int64},Vector{Int64}}}
  )
    pi = parentindices(b)
    @inbounds return [k
      for (k,i) in enumerate(pi[2])
      if !isempty(nzrange(b.parent, i)) &&
        inrange(rowvals(b.parent)[nzrange(b.parent,i)], pi[1])]
end

function nzcols(b::SubArray{T,2,P,M} where {T,P<:AbstractSparseCSC,M<:Tuple{Vector{Int64},AbstractUnitRange{Int64}}}
  )
    pi = parentindices(b)
    brows = sort(unique(pi[1]))
    @inbounds return collect(i+1-first(pi[2])
      for i in pi[2]
      if !isempty(nzrange(b.parent, i)) &&
        sortedintersecting(rowvals(b.parent)[nzrange(b.parent,i)], brows))
end

function findin2(inds,v,w)
    i, j = firstindex(v), firstindex(w)
    res = Vector{Int}()
    @inbounds while i<=lastindex(v) && j<=lastindex(w)
        if v[i]==w[j]
            push!(res,inds[i])
            i += 1
        elseif (v[i]<w[j]) i += 1
        else j += 1
        end
    end
    return res
end

function nzrows(b::SubArray{T,2,P,M} where {T,P<:AbstractSparseCSC, M<:Tuple{Vector{Int64},Union{AbstractUnitRange{Int64},Vector{Int64}}}}
  )
    pi = parentindices(b)
    active = falses(length(pi[1]))
    inds = sortperm(pi[1])
    brows = (pi[1])[inds]
    @inbounds for c in pi[2]
      active[findin2(inds, brows, rowvals(b.parent)[nzrange(b.parent, c)])] .= true
    end
    return findall(active)
end

function nzrows(b::SubArray{T,2,P,M} where {T,P<:AbstractSparseCSC, M<:Tuple{AbstractUnitRange{Int64},Union{AbstractUnitRange{Int64},Vector{Int64}}}}
  )
    pi = parentindices(b)
    rv = rowvals(b.parent)
    active = falses(length(pi[1]))
    @inbounds for c in pi[2]
        for r in nzrange(b.parent, c)
            if rv[r] in pi[1]
                active[rv[r]+1-first(pi[1])] = true
            end
        end
    end
    return findall(active)
end

_nnz(x::AbstractMatrix) = nnz(x)
function _nnz(b::SubArray{T,2,P}) where {T,P<:AbstractSparseCSC}
    pi = parentindices(b)
    rv = rowvals(b.parent)
    # Mark the selected rows once (O(1) membership), instead of testing
    # `rowval[r] in pi[1]` (linear in the number of selected rows) per
    # stored entry — the latter is quadratic for scattered-index views.
    rowsel = falses(size(b.parent, 1))
    @inbounds rowsel[pi[1]] .= true
    ret = 0
    @inbounds for c in pi[2]
        for r in nzrange(b.parent, c)
            ret += rowsel[rv[r]]
        end
    end
    return ret
end
