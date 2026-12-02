using Test
using SpatialEcology
using DataFrames
using SparseArrays
using Statistics

const SJ = SpatialEcology

@testset "Spatial joins" begin
    cm() = ComMatrix(sparse(Bool[1 0 1 0; 0 1 1 1]), ["a", "b"], ["s1", "s2", "s3", "s4"])
    # unit cells on a 3×3 grid, with sites in four of them; cell (2, 2) is no site
    gridasm(; kwargs...) = Assemblage(cm(), [0.5 0.5; 1.5 0.5; 0.5 1.5; 2.5 2.5]; kwargs...)
    pointasm() = Assemblage(cm(), [0.5 0.5; 1.5 0.5; 0.7 1.9; 2.5 2.3]; cdtype = SJ.pointdata)

    @testset "locatesites on a grid" begin
        g = gridasm()
        @test SJ.getcoords(SJ.places(g)) isa SJ.GridData
        @test isequal(locatesites(g, [0.9, 1.1, 2.9], [0.1, 0.9, 2.1]), ["s1", "s2", "s4"])
        @test ismissing(only(locatesites(g, [1.9], [1.9])))                       # not a site
        @test all(ismissing, locatesites(g, [-0.1, 3.1, 1.0], [0.5, 0.5, -0.1]))  # off the grid
        # an edge belongs to the cell above it, and the outer edge to the last cell
        @test isequal(locatesites(g, [0.0, 1.0, 3.0], [0.0, 0.0, 3.0]), ["s1", "s2", "s4"])
        @test all(ismissing, locatesites(g, [missing, 0.5], [0.5, NaN]))
        @test_throws ArgumentError locatesites(g, [0.5], [0.5]; maxdist = 1)
        @test_throws DimensionMismatch locatesites(g, [0.5, 1.5], [0.5])
    end

    @testset "locatesites on points" begin
        p = pointasm()
        @test SJ.getcoords(SJ.places(p)) isa SJ.PointData
        @test isequal(locatesites(p, [0.6, 2.0, 9.0], [0.5, 2.0, 9.0]; maxdist = 1.0), ["s1", "s4", missing])
        @test_throws ArgumentError locatesites(p, [0.6], [0.5])   # maxdist is required
        @test locatesites(p, [1.0], [0.5]; maxdist = 1.0) == ["s1"]   # a tie goes to the first site
    end

    @testset "locatesites on a view" begin
        v = view(gridasm(), sites = ["s4", "s2"])
        @test isequal(locatesites(v, [2.5, 1.5, 0.5], [2.5, 0.5, 0.5]), ["s4", "s2", missing])
    end

    # rows 1 and 3 fall in s1, row 2 in s2, row 4 off the grid
    df = DataFrame(x = [0.9, 1.1, 0.2, 9.0], y = [0.1, 0.9, 0.3, 9.0],
                   v = [1.0, 2.0, 3.0, 4.0], w = [missing, 5.0, missing, 6.0])

    @testset "addsitestats! by coordinates" begin
        g = gridasm()
        @test_throws ErrorException addsitestats!(g, df, (:x, :y))   # two rows on s1 and no `fun`
        @test sitestatnames(g) == ["sites"]                          # so nothing changed

        addsitestats!(g, df[1:2, :], (:x, :y))                       # one row per site needs no `fun`
        @test sitestatnames(g) == ["sites", "v", "w"]                # the coordinates are not added
        @test isequal(sitestats(g).v, [1.0, 2.0, missing, missing])

        addsitestats!(g, df, (:x, :y); fun = mean)                   # re-running replaces
        @test sitestatnames(g) == ["sites", "v", "w"]
        @test isequal(sitestats(g).v, [2.0, 2.0, missing, missing])
        @test isequal(sitestats(g).w, [missing, 5.0, missing, missing])   # only missing values -> missing

        addsitestats!(g, select(df, Not(:w)), (:x, :y); fun = length)
        @test isequal(sitestats(g).v, [2, 1, missing, missing])

        addsitestats!(g, select(df, Not(:w)), (:x, :y); fun = maximum, makeunique = true)
        @test issetequal(sitestatnames(g), ["sites", "v", "w", "v_1"])
        @test isequal(sitestats(g).v_1, [3.0, 2.0, missing, missing])
    end

    @testset "addsitestats! by coordinates joins by position, not site name" begin
        g = gridasm(sitestat = DataFrame(sites = ["w", "x", "y", "z"]))
        addsitestats!(g, df, (:x, :y); fun = mean)
        @test isequal(sitestats(g).v, [2.0, 2.0, missing, missing])
    end

    @testset "addsitestats! by coordinates on point sites" begin
        p = pointasm()
        @test_throws ArgumentError addsitestats!(p, df, (:x, :y); fun = mean)   # needs maxdist
        addsitestats!(p, df, (:x, :y); fun = mean, maxdist = 1.0)
        @test isequal(sitestats(p).v, [2.0, 2.0, missing, missing])
    end

    @testset "addsitestats! by coordinates validates" begin
        g = gridasm()
        @test_throws ErrorException addsitestats!(g, df[4:4, :], (:x, :y))   # nothing falls in a site
        far = DataFrame(x = [0.5; fill(9.0, 9)], y = [0.5; fill(9.0, 9)], v = 1.0:10.0)
        @test_throws ErrorException addsitestats!(g, far, (:x, :y))          # 1 of 4 sites, 1 of 10 rows
        addsitestats!(g, far, (:x, :y); validate = false)
        @test isequal(sitestats(g).v, [1.0, missing, missing, missing])
        @test_throws ArgumentError addsitestats!(g, DataFrame(x = [0.5], y = [0.5], sites = ["q"]), (:x, :y))
        @test sitestats(g).sites == ["s1", "s2", "s3", "s4"]
    end
end
