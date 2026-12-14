using SpatialEcology
using SparseArrays
using Random
using StableRNGs
using RecipesBase
# only the names needed: `using Rasters` would make `cellsize` ambiguous for the
# test files that run after this one
import Rasters: Raster, RasterSeries, X, Y
using Test
using SpatialEcology: places, getcoords  # not exported

# The recipes are exercised directly through RecipesBase.apply_recipe so the
# tests do not need a plotting backend. `applied` follows a recipe that hands on
# to another (here, EcoBase's recipes for grids) until the arguments are plain
# data, and returns the attributes and arguments the backend would get.
function applied(args...; attributes...)
    d = Dict{Symbol, Any}(attributes)
    ours(a) = a isa Union{AbstractComMatrix, SpatialEcology.SELocations,
                          SpatialEcology.EcoBase.AbstractLocationData}
    while any(ours, args)
        res = RecipesBase.apply_recipe(d, args...)
        @test length(res) == 1
        res[1].args == args && error("no recipe for $(typeof.(args))")
        d, args = res[1].plotattributes, res[1].args
    end
    return d, args
end

@testset "PlotRecipes" begin
    rng = StableRNG(11)
    gc = reduce(vcat, [Float64[x y] for x in 0.0:5.0 for y in 0.0:5.0])
    nsite = size(gc, 1)
    asm = Assemblage(Matrix(sprand(rng, Bool, 6, nsite, 0.5)), gc, string.(1:nsite), string.(1:6))
    addsitestats!(asm, Float64.(richness(asm)), :rich)

    res = RecipesBase.apply_recipe(Dict{Symbol, Any}(), :rich, asm)
    @test res isa Vector{RecipesBase.RecipeData}
    @test length(res) == 1
    @test res[1].args[1] == Float64.(richness(asm))

    # missing values in the plotted sitestat are turned into NaN
    addsitestats!(asm, [i == 1 ? missing : Float64(i) for i in 1:nsite], :withmiss)
    res2 = RecipesBase.apply_recipe(Dict{Symbol, Any}(), :withmiss, asm)
    vals = res2[1].args[1]
    @test isnan(vals[1])
    @test vals[2] == 2.0

    @testset "ComMatrix" begin
        occ = sparse([1, 3, 2, 5, 1], [1, 2, 4, 4, 8], trues(5), 5, 8)
        com = ComMatrix(occ, string.("sp", 1:5), string.("s", 1:8))
        d, (xs, ys) = applied(com)
        rows, cols, _ = findnz(occ)
        # one dot per presence: sites along x, species along y from the top
        @test xs == cols
        @test ys == rows
        @test d[:seriestype] == :scatter
        @test d[:yflip] == true
        @test d[:xguide] == "sites"
        @test d[:yguide] == "species"
        # the axes span the whole matrix, so the empty species 4 and the empty
        # sites 3, 5, 6 and 7 are in view too
        @test d[:xlims] == (0.5, 8.5)
        @test d[:ylims] == (0.5, 5.5)
        # presences are drawn in one colour, without a colour scale
        @test d[:seriescolor] == :black
        @test !haskey(d, :marker_z)

        # abundances are coloured by value
        ab = ComMatrix(sparse([1, 2, 3], [1, 4, 8], [2, 5, 1], 3, 8), string.("sp", 1:3), string.("s", 1:8))
        d, (xs, ys) = applied(ab)
        @test d[:marker_z] == [2, 5, 1]
        @test !haskey(d, :seriescolor)
        # ... unless they are all the same
        d, _ = applied(ComMatrix(sparse([1, 2], [1, 3], [4, 4], 2, 3), ["a", "b"], ["x", "y", "z"]))
        @test d[:seriescolor] == :black

        # the caller's attributes win over the recipe's defaults
        d, _ = applied(com; aspect_ratio = :auto, seriescolor = :red, xlims = (0, 3))
        @test d[:aspect_ratio] == :auto
        @test d[:seriescolor] == :red
        @test d[:xlims] == (0, 3)

        # a view draws what it holds, in its own species and site order
        v = view(com, species = [5, 1, 2], sites = isodd.(1:8))
        d, (xs, ys) = applied(v)
        @test sort(collect(zip(ys, xs))) == sort(Tuple.(findall(Matrix(occurrences(v)))))
        @test d[:xlims] == (0.5, 4.5)
        @test d[:ylims] == (0.5, 3.5)
        # through view(::Assemblage) as well
        d, (xs, ys) = applied(commatrix(view(asm, species = 2:3, sites = 1:10)))
        @test length(xs) == nrecords(view(asm, species = 2:3, sites = 1:10))

        # an empty community gives an empty plot, not an error
        d, (xs, ys) = applied(ComMatrix(spzeros(Bool, 2, 3), ["a", "b"], ["x", "y", "z"]))
        @test isempty(xs) && isempty(ys)
    end

    @testset "Locations" begin
        # grid sites are filled cells of the grid, one colour, no colour scale
        locs = places(asm)
        d, (xr, yr, img) = applied(locs)
        @test d[:seriestype] == :heatmap
        @test d[:seriescolor] == :grey
        @test d[:colorbar] == false
        @test size(img) == (6, 6)
        @test count(!isnan, img) == nsite
        @test all(==(1.0), filter(!isnan, img))

        # a view of grid sites keeps the parent grid's extent
        d, (xr, yr, img) = applied(places(view(asm, sites = 1:10)))
        @test size(img) == (6, 6)
        @test count(!isnan, img) == 10

        # point sites are a scatter of the coordinates, one colour
        pc = gc .+ 0.1 .* rand(rng, nsite, 2)
        pasm = Assemblage(Matrix(sprand(rng, Bool, 6, nsite, 0.5)), pc, string.(1:nsite), string.(1:6))
        d, (xs, ys) = applied(places(pasm))
        @test d[:seriestype] == :scatter
        @test d[:seriescolor] == :grey
        @test !haskey(d, :marker_z)
        @test xs == coordinates(pasm)[:, 1]
        @test ys == coordinates(pasm)[:, 2]
        d, (xs, ys) = applied(places(view(pasm, sites = 5:9)))
        @test xs == coordinates(pasm)[5:9, 1]

        # raster sites, from a domain with some cells masked off
        x, y = X(1.0:4.0), Y(1.0:5.0)
        mask = Raster([(i + j) % 7 != 0 for i in 1:4, j in 1:5], (x, y))
        sp = Raster([(i + j) % 3 == 0 for i in 1:4, j in 1:5], (x, y); name = :sp)
        rasm = Assemblage(RasterSeries([sp], (; name = ["sp"])), mask)
        d, (xr, yr, img) = applied(places(rasm))
        @test d[:seriestype] == :heatmap
        @test size(img) == (5, 4)
        @test count(!isnan, img) == count(mask)
        d, (xr, yr, img) = applied(places(view(rasm, sites = 1:3)))
        @test size(img) == (5, 4)
        @test count(!isnan, img) == 3
    end

    @testset "values on Locations" begin
        locs = places(asm)
        d, (xr, yr, img) = applied(:rich, locs)
        @test sort(filter(!isnan, vec(img))) == sort(Float64.(richness(asm)))
        # the sitestats column and the vector forms agree, before EcoBase's recipe
        r1 = RecipesBase.apply_recipe(Dict{Symbol, Any}(), :rich, locs)[1]
        r2 = RecipesBase.apply_recipe(Dict{Symbol, Any}(), richness(asm), locs)[1]
        @test r1.args[1] == r2.args[1] == richness(asm)
        @test r1.args[2] === getcoords(locs)

        # missing values become NaN
        r = RecipesBase.apply_recipe(Dict{Symbol, Any}(), :withmiss, locs)[1]
        @test isnan(r.args[1][1])
        @test r.args[1][2] == 2.0
        r = RecipesBase.apply_recipe(Dict{Symbol, Any}(), [missing; ones(nsite - 1)], locs)[1]
        @test isnan(r.args[1][1])

        # a view takes the view's rows of sitestats
        sub = places(view(asm, sites = 3:8))
        r = RecipesBase.apply_recipe(Dict{Symbol, Any}(), :rich, sub)[1]
        @test r.args[1] == Float64.(richness(asm))[3:8]

        # a vector of the wrong length is an error, not a partial map
        @test_throws DimensionMismatch RecipesBase.apply_recipe(Dict{Symbol, Any}(), ones(nsite - 1), locs)
    end
end
