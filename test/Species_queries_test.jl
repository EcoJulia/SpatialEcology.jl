# The species and site queries must give the same answer on a ComMatrix, an
# Assemblage and views of them, for every kind of selector, and they must reach
# the fast sparse methods rather than EcoBase's generic fallbacks.
using SpatialEcology
using SparseArrays
using StableRNGs
using Test
import EcoBase

@testset "Species and site queries" begin
    SE = SpatialEcology
    rng = StableRNG(7)
    m = Matrix(sprand(rng, Bool, 12, 20, 0.15))
    m[4, :] .= false        # a species without sites
    m[:, 6] .= false        # a site without species
    m[1, [2, 5]] .= true
    abundances = m .* rand(rng, 1:9, 12, 20)
    coords = hcat(repeat(1.0:5.0, inner = 4), repeat(1.0:4.0, outer = 5))
    names = ["sp$i" for i in 1:12]
    siteids = ["s$i" for i in 1:20]

    sitesof(x, rows) = findall(j -> any(!iszero, x[rows, j]), axes(x, 2))
    speciesin(x, cols) = findall(i -> any(!iszero, x[i, cols]), axes(x, 1))

    @testset "selectors, $(eltype(x))" for x in (m, abundances)
        com = ComMatrix(x, names, siteids)
        asm = Assemblage(com, coords, verbose = false)
        @testset "$(nameof(typeof(o)))" for o in (com, asm, asm.occ)
            for (sel, rows) in ((1, 1), ("sp1", 1), (:sp1, 1), (4, 4),
                                ([1, 3], [1, 3]), ([3, 1], [3, 1]), (1:3, 1:3),
                                (Int32[1, 2], 1:2), (["sp1", "sp3"], [1, 3]), ([:sp1], [1]),
                                ([4], [4]), (Int[], Int[]), (1:12 .> 9, 10:12))
                @test occupied(o, sel) == sitesof(x, rows)
                @test noccupied(o, sel) == length(sitesof(x, rows))
                @test getspecies(o, sel) == x[rows, :]
            end
            @test occupied(o) == sitesof(x, :)
            @test occurring(o) == speciesin(x, :)
        end
        # a read of the stored transpose is a copy, for several species as for one
        for sel in (1, [1, 3])
            g = getspecies(asm, sel)
            g .= 0
            @test occurrences(asm) == x
        end
    end

    @testset "views, $(eltype(x))" for x in (m, abundances)
        asm = Assemblage(ComMatrix(x, names, siteids), coords, verbose = false)
        rowsets = (1:12, 3:9, Base.OneTo(5), [5, 1, 9], [4], [5, 5, 1], Int[], Int32[2, 7])
        colsets = (1:20, 2:8, Base.OneTo(7), [11, 3, 6], [6], [3, 3, 1], Int32[1, 9])
        for rows in rowsets, cols in colsets
            v = view(asm, species = rows, sites = cols)
            sub = x[rows, cols]
            for o in (v, commatrix(v))
                @test occurring(o) == speciesin(sub, :)
                @test occupied(o) == sitesof(sub, :)
                @test noccurring(o) == length(speciesin(sub, :))
                @test noccupied(o) == length(sitesof(sub, :))
                @test richness(o) == vec(count(!iszero, sub, dims = 1))
                @test richness(o) isa Vector{Int}
                # EcoBase's `occupancy` throws for abundances of no species
                if !isempty(rows) || eltype(x) == Bool
                    @test occupancy(o) == vec(count(!iszero, sub, dims = 2))
                    @test occupancy(o) isa Vector{Int}
                end
                isempty(rows) && continue   # no species 1 to ask for
                @test occupied(o, 1) == sitesof(sub, 1)
                @test noccupied(o, [1]) == length(sitesof(sub, 1))
            end
            @test sitetotals(commatrix(v)) == vec(sum(sub, dims = 1))
            @test sitetotals(commatrix(v)) isa Vector{Int}
            @test vec(speciestotals(commatrix(v))) == vec(sum(sub, dims = 2))
        end
    end

    # EcoBase's generic functions are what `occurring`, `richness` etc. call, so the
    # sparse methods are only of use if EcoBase's functions find them.
    @testset "EcoBase reaches the sparse methods" begin
        asm = Assemblage(ComMatrix(m, names, siteids), coords, verbose = false)
        for o in (asm, view(asm, species = [5, 1], sites = 2:8)),
            f in (EcoBase.nzrows, EcoBase.nzcols, EcoBase.colsum, EcoBase.rowsum)
            @test which(f, (typeof(occurrences(o)),)).module === SE
        end
        # ... but only for our own storage, not for other packages' sparse matrices
        @test which(EcoBase.nzrows, (SparseMatrixCSC{Bool, Int},)).module === EcoBase
    end

    @testset "a stored negative value is a presence" begin
        com = ComMatrix([1 -1; 0 -2])
        @test occurring(com) == occurring(view(com)) == [1, 2]
        @test occupied(com) == occupied(view(com)) == [1, 2]
    end

    @testset "a view does not copy the site names" begin
        n = 5000
        big = Assemblage(ComMatrix(sprand(StableRNG(2), Bool, 3, n, 0.1)), rand(StableRNG(3), n, 2), cdtype = SE.pointdata, verbose = false)
        viewbytes(a, sites) = @allocated view(a, sites = sites)
        for a in (big, view(big, sites = 1:n-1))
            viewbytes(a, [3, 1])
            @test viewbytes(a, [3, 1]) < sizeof(sitenames(a)) / 4
            # names still select, in the order given
            picked = sitenames(a)[[7, 2]]
            @test sitenames(view(a, sites = picked)) == sitenames(view(a, sites = Symbol.(picked))) == picked
        end
    end
end
