using Test
using SpatialEcology
using Rasters
using DataFrames
using Random
using Statistics
using RecipesBase
using EcoBase
# lookup traits used to build corner- and end-anchored rasters below;
# Rasters does not export these
using Rasters.DimensionalData.Lookups: Sampled, Intervals, Regular,
                                       ForwardOrdered, Start, Center, End
using SpatialEcology: RasterData, SubRasterData, indices, getcoords, places  # not exported

@testset "RasterData" begin
    rng = MersenneTwister(1)

    # --- a small 4x5 domain with some cells masked off ---
    x = X(1.0:4.0); y = Y(1.0:5.0)
    mask = Raster([(i + j) % 7 != 0 for i in 1:4, j in 1:5], (x, y))
    nsite = count(mask)

    # --- 3 species as Bool rasters over the same domain ---
    sp_names = ["sp_a", "sp_b", "sp_c"]
    ranges = map(1:3) do s
        Raster([(i * s + j) % 3 == 0 for i in 1:4, j in 1:5], (x, y); name = Symbol(sp_names[s]))
    end
    series = RasterSeries(ranges, (; name = sp_names))

    ss = DataFrame(pca1 = randn(rng, nsite), pca2 = randn(rng, nsite))
    asm = Assemblage(series, mask; sitestats = ss)

    @testset "construction" begin
        @test nspecies(asm) == 3
        @test nsites(asm) == nsite
        @test speciesnames(asm) == sp_names
        @test asm.site.coords isa RasterData
        @test size(coordinates(asm)) == (nsite, 2)
    end

    @testset "back-conversion" begin
        rr = richness_raster(asm)
        @test size(rr) == size(mask)
        # round-trip occurrences through a RasterSeries
        rs = to_rasterseries(asm)
        @test length(rs) == 3
        @test sum(sum(r[mask]) for r in rs) == sum(occurrences(asm))
    end

    @testset "domain / cellindices accessors" begin
        @test domain(asm) == Bool.(mask)
        @test domain(asm) === domain(asm.site) === domain(asm.site.coords)
        @test cellindices(asm) == findall(Bool.(mask))
        @test length(cellindices(asm)) == nsites(asm)
        # a value placed at site k lands in the k-th cell index
        vals = randn(rng, nsites(asm))
        r = to_raster(vals, asm)
        @test all(r[cellindices(asm)[k]] == vals[k] for k in 1:nsites(asm))
        # a view exposes its (reordered) sites but keeps the full parent domain
        v = view(asm, sites = [5, 3, 1])
        @test domain(v) == domain(asm)
        @test cellindices(v) == cellindices(asm)[[5, 3, 1]]
    end

    # indices() reads `cellinds`, not the `indices` field a GridData has, so a
    # RasterData needs its own method - without one every call here throws a
    # FieldError, including everything EcoBase derives from it.
    @testset "indices" begin
        @test size(indices(asm)) == (nsites(asm), 2)
        @test indices(asm, 1) == indices(asm)[:, 1]
        @test indices(asm, 2) == indices(asm)[:, 2]
        @test all(1 .<= indices(asm)[:, 1] .<= xcells(asm))
        @test all(1 .<= indices(asm)[:, 2] .<= ycells(asm))
        # the contract that ties them to coordinates(): index the ranges by
        # them and the coordinates come back, in the same site order
        @test xrange(asm)[indices(asm)[:, 1]] == coordinates(asm)[:, 1]
        @test yrange(asm)[indices(asm)[:, 2]] == coordinates(asm)[:, 2]
        # a reordered view carries its own site order through
        v = view(asm, sites = [5, 3, 1])
        @test indices(v) == indices(asm)[[5, 3, 1], :]
        @test xrange(v)[indices(v)[:, 1]] == coordinates(v)[:, 1]
    end

    # A north-up raster - Y ReverseOrdered, as anything read off disk with
    # Rasters normally is - must not be drawn upside down. The grid recipe
    # takes its y axis from yrange(grd, CellCentre()) but places cells by row
    # index, so the two have to run in the same direction; they only do
    # because xedges/yedges are read off the lookup in the lookup's own order
    # (see ext/RastersExt.jl). Derived edges ascend whatever the lookup does,
    # and pairing those with descending row indices flipped the map.
    @testset "north-up (descending Y) rasters are not drawn flipped" begin
        xd, yd = X(1.0:3.0), Y(3.0:-1.0:1.0)
        dom = Raster(trues(3, 3), (xd, yd))
        # one species, present only along y = 3.0 - the lookup's *first* row,
        # and the top of the map, so a flip is unmissable
        top = Raster([j == 1 for i in 1:3, j in 1:3], (xd, yd); name = :top)
        a = Assemblage(RasterSeries([top], (; name = ["top"])), dom)

        r = Float64.(richness(a))
        @test unique(coordinates(a)[:, 2][findall(==(1.0), r)]) == [3.0]

        # driven through apply_recipe so no plotting backend is needed, as in
        # PlotRecipes_test.jl
        _, ys, img = RecipesBase.apply_recipe(Dict{Symbol, Any}(), r,
                                              getcoords(places(a)))[1].args
        drawnrows = findall(row -> any(==(1.0), row),
                            collect(eachrow(replace(img, NaN => 0.0))))
        @test unique(collect(ys)[drawnrows]) == [3.0]
    end

    # The edges each grid reports, and the cell centres EcoBase derives from
    # them, follow the lookup rather than being rebuilt from a start and a
    # step - so they work for a descending axis and for a varying one.
    @testset "xedges/yedges follow the lookup" begin
        centres(e) = (e[1:(end - 1)] .+ e[2:end]) ./ 2
        for (label, xd, yd) in
            (("ascending", X(1.0:3.0), Y(1.0:3.0)),
             ("descending", X(1.0:3.0), Y(3.0:-1.0:1.0)),
             ("irregular", X([0.0, 1.0, 3.0]), Y([0.0, 2.0, 5.0])))
            rd = getcoords(places(Assemblage(
                RasterSeries([Raster([j == 1 for i in 1:3, j in 1:3], (xd, yd);
                                     name = :t)], (; name = ["t"])),
                Raster(trues(3, 3), (xd, yd)))))
            @test length(EcoBase.yedges(rd)) == ycells(rd) + 1
            @test length(EcoBase.xedges(rd)) == xcells(rd) + 1
            # the edges run the same way the grid's own range does
            @test issorted(EcoBase.yedges(rd)) == issorted(yrange(rd))
            # on a regular point lookup the centres are the coordinates back
            label == "irregular" ||
                @test centres(EcoBase.yedges(rd)) ≈ collect(yrange(rd))
        end
    end

    # Where a cell's coordinate sits is read off the lookup, not assumed.
    # Rasters read off disk are commonly Intervals(Start()), whose coordinates
    # are the cell's lower corner; reporting those as centres put every one of
    # them half a cell out.
    @testset "cellanchor follows the lookup's locus" begin
        function gridof(xd, yd)
            lay = Raster([true for i in 1:3, j in 1:3], (xd, yd); name = :t)
            return getcoords(places(Assemblage(
                RasterSeries([lay], (; name = ["t"])),
                Raster(trues(3, 3), (xd, yd)))))
        end
        interval(D, loc) = D(Sampled(1.0:3.0; sampling = Intervals(loc),
                                     span = Regular(1.0),
                                     order = ForwardOrdered()))

        # the common case: a plain range is Points sampling, and its values sit
        # at the centre of the cells xedges/yedges build around them
        plain = gridof(X(1.0:3.0), Y(1.0:3.0))
        @test EcoBase.cellanchor(plain) === EcoBase.CellCentre()
        @test EcoBase.coordinates(plain, EcoBase.XThenY(),
                                  EcoBase.CellCentre())[1, :] == [1.0, 1.0]

        # Intervals(Start()): the coordinate is the lower corner, so asking for
        # centres must move it half a cell, and asking for corners must not
        corner = gridof(interval(X, Start()), interval(Y, Start()))
        @test EcoBase.cellanchor(corner) === EcoBase.CellCorner()
        @test coordinates(corner)[1, :] == [1.0, 1.0]
        @test EcoBase.coordinates(corner, EcoBase.XThenY(),
                                  EcoBase.CellCorner())[1, :] == [1.0, 1.0]
        @test EcoBase.coordinates(corner, EcoBase.XThenY(),
                                  EcoBase.CellCentre())[1, :] == [1.5, 1.5]

        # An End locus is the cell's upper edge, which EcoBase cannot name, so
        # it refuses rather than being half a cell wrong.
        ending = gridof(X(1.0:3.0), interval(Y, End()))
        @test_throws ErrorException EcoBase.cellanchor(ending)
    end

    @testset "to_raster missingval keyword" begin
        offdomain = .!Bool.(mask)
        counts = collect(0:nsites(asm) - 1)              # integers, one site a zero
        default = to_raster(counts, asm)
        @test eltype(default) == Union{Missing, Int}
        @test ismissing(missingval(default))
        @test all(ismissing, default[offdomain])
        @test default[cellindices(asm)] == counts
        @test length(collect(skipmissing(default))) == nsites(asm)   # the zero site too
        # asking for missing explicitly works (it threw)
        @test isequal(to_raster(counts, asm; missingval = missing), default)
        # floats keep NaN, which Rasters also treats as missing
        fl = to_raster(Float64.(counts), asm)
        @test eltype(fl) == Float64
        @test isnan(missingval(fl))
        @test all(isnan, fl[offdomain])
        # Bool keeps false, as the species layers of to_rasterseries do
        b = to_raster(isodd.(counts), asm)
        @test eltype(b) == Bool
        @test missingval(b) === false
        @test !any(b[offdomain])
        @test b[cellindices(asm)] == isodd.(counts)
        # NaN background promotes the output to float (off-domain renders missing)
        floated = to_raster(counts, asm; missingval = NaN)
        @test eltype(floated) <: AbstractFloat
        @test all(isnan, floated[offdomain])
        @test floated[cellindices(asm)] == Float64.(counts)
        # an explicit zero gives the old integer raster
        zeroed = to_raster(counts, asm; missingval = 0)
        @test eltype(zeroed) == Int
        @test all(==(0), zeroed[offdomain])
        # a site view leaves the other sites missing
        v = view(asm, sites = 1:5)
        vr = to_raster(collect(0:4), v)
        @test count(!ismissing, vr) == 5
        @test vr[cellindices(v)] == 0:4
    end

    @testset "richness_raster keeps zero-richness sites" begin
        rich = richness(asm)
        @test any(iszero, rich)                          # the case that was lost
        rr = richness_raster(asm)
        @test ismissing(missingval(rr))
        @test rr[cellindices(asm)] == rich
        @test all(ismissing, rr[.!Bool.(mask)])
        @test length(collect(skipmissing(rr))) == nsites(asm)
    end

    @testset "site view" begin
        v = view(asm, sites = 1:5)
        @test v.site.coords isa SubRasterData
        @test nsites(v) == 5
        @test size(coordinates(v)) == (5, 2)
        @test size(occurrences(v)) == (3, 5)            # column-subview of parent
    end

    @testset "species + site view" begin
        v2 = view(asm, species = ["sp_a", "sp_c"], sites = 2:6)
        @test nspecies(v2) == 2
        @test nsites(v2) == 5
        @test speciesnames(v2) == ["sp_a", "sp_c"]
    end

    @testset "reordered view (a mask alone cannot represent this)" begin
        v3 = view(asm, sites = [5, 3, 1])
        @test coordinates(v3) == coordinates(asm)[[5, 3, 1], :]
    end

    @testset "subset to_raster keeps the full domain" begin
        v = view(asm, sites = 1:5)
        sub = to_raster(vec(sum(occurrences(v), dims = 1)), v)
        @test size(sub) == size(mask)
    end

    @testset "groupsites" begin
        addsitestats!(asm, repeat([:lo, :hi], outer = cld(nsite, 2))[1:nsite], :band)
        groups = groupsites(asm, :band)
        @test length(groups) == 2
        @test sum(nsites, groups) == nsite
    end

    @testset "copy(view) -> standalone RasterData" begin
        v3 = view(asm, sites = [5, 3, 1])
        c = copy(v3)
        @test c.site.coords isa RasterData
        @test coordinates(c) == coordinates(v3)
    end

    @testset "dropemptysites keeps the domain and the site names" begin
        # only sites 2 and 5 are occupied
        occ = falses(2, nsite); occ[1, 2] = true; occ[2, 5] = true
        sp = SpatialEcology.SpeciesData(ComMatrix(occ, ["a", "b"], sitenames(asm)),
                                        DataFrame(name = ["a", "b"]))
        d = Assemblage(copy(asm.site), sp; dropemptysites = true)
        @test nsites(d) == 2
        @test sitenames(commatrix(d)) == sitenames(d) == sitenames(asm)[[2, 5]]
        @test cellindices(d) == cellindices(asm)[[2, 5]]
        @test domain(d) == domain(asm)
        @test occupied(commatrix(d), "b") == [2]
    end

    @testset "dimension order (Y, X) is normalized" begin
        # Distinct X and Y ranges so a positional X/Y mix-up is detectable (and
        # would go out of bounds, since the grid is not square).
        xx = X(1.0:4.0); yy = Y(101.0:105.0)
        layers_xy = map(1:3) do s
            Raster([(i * s + j) % 3 == 0 for i in 1:4, j in 1:5], (xx, yy); name = Symbol(sp_names[s]))
        end
        mask_xy = Raster([(i + j) % 7 != 0 for i in 1:4, j in 1:5], (xx, yy))

        # the same data, transposed to (Y, X) order
        asm_yx = Assemblage(RasterSeries(permutedims.(layers_xy, Ref((Y, X))), (; name = sp_names)),
                            permutedims(mask_xy, (Y, X)))

        co = coordinates(asm_yx)
        @test all(in(1.0:4.0),     co[:, 1])    # X column holds X values, not Y
        @test all(in(101.0:105.0), co[:, 2])    # Y column holds Y values
        @test nsites(asm_yx) == nsite

        # identical set of sites to the (X, Y) build, regardless of input order
        asm_xy = Assemblage(RasterSeries(layers_xy, (; name = sp_names)), mask_xy)
        @test sortslices(co, dims = 1) == sortslices(coordinates(asm_xy), dims = 1)
    end

    @testset "RasterStack constructor" begin
        st = RasterStack((sp_a = ranges[1], sp_b = ranges[2], sp_c = ranges[3]))
        asm_st = Assemblage(st, mask)
        @test nspecies(asm_st) == 3
        @test speciesnames(asm_st) == sp_names
        @test occurrences(asm_st) == occurrences(asm)
    end

    @testset "no ambiguity with the generic table constructors" begin
        # a 2-D Raster is an AbstractMatrix, so an `Assemblage(::Any, ::AbstractMatrix)`
        # method would make `Assemblage(series, mask)` ambiguous
        ext = Base.get_extension(SpatialEcology, :RastersExt)
        constructors = filter(Test.detect_ambiguities(SpatialEcology, ext)) do (m1, m2)
            m1.name in (:Assemblage, :ComMatrix) || m2.name in (:Assemblage, :ComMatrix)
        end
        @test isempty(constructors)
    end

    @testset "default mask = full domain when no cells are missing" begin
        fullmask = Raster(trues(4, 5), (x, y))
        @test nsites(Assemblage(series)) == nsites(Assemblage(series, fullmask))
    end

    @testset "dims/extent mismatch is rejected" begin
        wrong = Raster([true for i in 1:3, j in 1:5], (X(1.0:3.0), Y(1.0:5.0)))
        @test_throws DimensionMismatch Assemblage(series, wrong)
    end

    @testset "coarsen" begin
        agg = coarsen(asm, 2)
        @test agg isa Assemblage
        @test agg.site.coords isa RasterData
        @test nspecies(agg) == nspecies(asm)
        @test speciesnames(agg) == speciesnames(asm)
        @test nsites(agg) < nsites(asm)
        @test all(<=(nspecies(agg)), richness(agg))          # 'any' semantics
        # every occupied coarse cell must cover an occupied fine cell
        @test sum(richness(agg)) <= sum(richness(asm))

        # Rasters' own `aggregate` verb is extended onto assemblages, so it works
        # unqualified here (SpatialEcology no longer exports `aggregate`) and
        # agrees with `coarsen`.
        @test occurrences(aggregate(asm, 2)) == occurrences(agg)
        @test occurrences(aggregate(maximum, asm, 2)) == occurrences(agg)

        # a non-integer cellsize is only meaningful for point data
        @test_throws ArgumentError coarsen(asm, 1.5)
        @test_throws ArgumentError coarsen(asm, 0)
    end

    # a one-species assemblage whose range is the whole domain `r`
    everywhere(r) = Assemblage(RasterSeries([r], (; name = ["a"])), r)

    @testset "coarsen: present in any cell of a block" begin
        d = (X(1.0:2.0), Y(1.0:2.0))
        block = Raster(trues(2, 2), d; missingval = false)
        one_cell = Raster(Bool[1 0; 0 0], d; missingval = false, name = :a)
        fine = Assemblage(RasterSeries([one_cell], (; name = ["a"])), block)
        @test occupancy(coarsen(fine, 2)) == [1]
        @test occupancy(coarsen(fine, 2, any)) == [1]
        every_cell = coarsen(fine, 2, minimum)
        @test nsites(every_cell) == 1 && occupancy(every_cell) == [0]
        # a block only partly in the domain is a site
        partial = Raster(Bool[1 1; 1 0], d; missingval = false, name = :a)
        @test nsites(coarsen(everywhere(partial), 2)) == 1

        # against a direct computation on the 4x5 domain
        blocks(m) = [any(m[i, j] for i in (2I - 1):min(2I, 4), j in (2J - 1):min(2J, 5))
                     for I in 1:2, J in 1:3]
        agg = coarsen(asm, 2)
        @test parent(domain(agg)) == blocks(Bool.(mask))
        @test [parent(r) for r in to_rasterseries(agg)] == [blocks(r .& mask) for r in ranges]
    end

    @testset "coarsen keeps the block past the far edge" begin
        xdims = (X(1.0:5.0), X([1.0, 2.0, 3.0, 4.0, 5.0]), X(),
                 X(range(10.0; step = -0.5, length = 5); sampling = Intervals(Start())))
        for xdim in xdims
            agg = coarsen(everywhere(Raster(trues(5, 5), (xdim, Y(1.0:5.0)); missingval = false, name = :a)), 2)
            @test nsites(agg) == 9
            @test occupancy(agg) == [9]
        end
        # padding leaves the other cells where they were
        full = Raster(trues(5, 5), (X(1.0:5.0), Y(1.0:5.0)); missingval = false, name = :a)
        padded = domain(coarsen(everywhere(full), 2))
        trimmed = domain(coarsen(everywhere(full[1:4, 1:4]), 2))
        @test collect(lookup(padded, X))[1:2] == collect(lookup(trimmed, X))
        # an unevenly spaced dimension cannot be extended
        uneven = Raster(trues(5, 4), (X([1.0, 2.0, 4.0, 8.0, 9.0]), Y(1.0:4.0)); missingval = false, name = :a)
        agg = @test_logs (:warn, r"unevenly spaced") match_mode = :any coarsen(everywhere(uneven), 2)
        @test nsites(agg) == 4
    end

    @testset "coarsen views" begin
        v = view(asm, sites = [5, 3, 1])
        expected = falses(2, 3)
        for c in cellindices(v)
            expected[fld1(c[1], 2), fld1(c[2], 2)] = true
        end
        @test parent(domain(coarsen(v, 2))) == expected
        two = coarsen(view(asm, species = 2:3), 2)
        @test speciesnames(two) == sp_names[2:3]
        @test occurrences(two) == occurrences(coarsen(asm, 2))[2:3, :]
    end

    @testset "aggregate on gridded and point data" begin
        occ = [1 2 3 4; 0 1 0 1]
        xy = [1.5 10.5; 2.5 10.5; 1.5 11.5; 2.5 11.5]
        grid = Assemblage(occ, xy, string.(1:4), ["a", "b"])
        @test occurrences(aggregate(grid, 2)) == occurrences(coarsen(grid, 2))
        @test occurrences(aggregate(maximum, grid, 2)) == occurrences(coarsen(grid, 2, maximum))
        @test occurrences(aggregate(grid, 2; fun = maximum)) == occurrences(coarsen(grid, 2, maximum))
        pts = Assemblage(occ, xy, string.(1:4), ["a", "b"]; cdtype = SpatialEcology.pointdata)
        @test nsites(aggregate(pts, 0.5)) == 4
    end

    @testset "crs follows the domain raster" begin
        @test crs(asm) === nothing                    # built without a CRS
        c = EPSG(32633)
        pasm = Assemblage(RasterSeries([Rasters.setcrs(r, c) for r in ranges], (; name = sp_names)),
                          Rasters.setcrs(mask, c))
        @test crs(domain(pasm)) == c
        @test crs(pasm) == crs(pasm.site) == crs(pasm.site.coords) == c
        v = view(pasm, sites = [5, 3, 1])
        @test crs(v) == crs(v.site) == crs(v.site.coords) == c
        @test crs(copy(v)) == c
        @test crs(coarsen(pasm, 2)) == c
        # a grid built from a coordinate matrix carries no CRS
        gasm = Assemblage(ComMatrix(Bool[1 0 1; 0 1 1], ["a", "b"], ["s1", "s2", "s3"]),
                          [1.5 10.5; 2.5 10.5; 1.5 11.5])
        @test getcoords(places(gasm)) isa SpatialEcology.GridData
        @test crs(gasm) === nothing
    end

    @testset "raster covariates as sitestats" begin
        fresh() = Assemblage(series, mask)
        c = coordinates(fresh())
        elev = Raster([10.0i + j for i in 1:4, j in 1:5], (x, y); name = :elev)
        # half-size cells, four to a domain cell, each holding x + 10y at its own
        # centre; Y runs north-up, the opposite way to the domain's
        fine = Raster([xx + 10yy for xx in 0.75:0.5:4.25, yy in 5.25:-0.5:0.75],
                      (X(0.75:0.5:4.25), Y(5.25:-0.5:0.75)); name = :fine)

        @testset "the domain's own grid" begin
            a = fresh()
            addsitestats!(a, elev)
            @test sitestats(a).elev == elev[cellindices(a)]
            addsitestats!(a, permutedims(elev, (Y, X)), :elev_yx)
            @test sitestats(a).elev_yx == sitestats(a).elev
            ncols = length(sitestatnames(a))
            addsitestats!(a, 2 .* elev, :elev)          # re-running replaces
            @test length(sitestatnames(a)) == ncols
            @test sitestats(a).elev == 2 .* elev[cellindices(a)]
        end

        @testset "a finer covariate is summarised over each site's cell" begin
            a = fresh()
            addsitestats!(a, fine)
            @test sitestats(a).fine ≈ c[:, 1] .+ 10 .* c[:, 2]
            addsitestats!(a, fine, :range; fun = v -> maximum(v) - minimum(v))
            @test all(≈(5.5), sitestats(a).range)
            addsitestats!(a, fine, :n; fun = length)
            @test all(==(4), sitestats(a).n)
        end

        @testset "missing covariate cells are skipped" begin
            a = fresh()
            A = copy(parent(fine))
            A[1:2, :] .= -9999.0          # all of the domain's x = 1 column
            A[3, end] = -9999.0           # one of the four cells over the site at (2, 1)
            addsitestats!(a, Raster(A, dims(fine); missingval = -9999.0), :gaps)
            gaps = sitestats(a).gaps
            @test all(ismissing, gaps[c[:, 1] .== 1])
            k = findfirst(i -> c[i, 1] == 2 && c[i, 2] == 1, 1:nsite)
            @test gaps[k] ≈ mean([2.25 + 7.5, 1.75 + 12.5, 2.25 + 12.5])
            rest = setdiff(findall(c[:, 1] .> 1), k)
            @test gaps[rest] ≈ c[rest, 1] .+ 10 .* c[rest, 2]
        end

        @testset "sites off the covariate get missing" begin
            a = fresh()
            addsitestats!(a, elev[X(1:2)], :part)
            west = c[:, 1] .<= 2
            @test all(ismissing, sitestats(a).part[.!west])
            @test sitestats(a).part[west] == elev[cellindices(a)][west]
        end

        @testset "a coarser covariate is read under each site's centre" begin
            a = fresh()
            coarse = Raster([xx + 10yy for xx in 1.5:2.0:3.5, yy in 1.5:2.0:5.5],
                            (X(1.5:2.0:3.5), Y(1.5:2.0:5.5)); name = :coarse)
            addsitestats!(a, coarse)
            block(v) = v <= 2 ? 1.5 : v <= 4 ? 3.5 : 5.5
            @test sitestats(a).coarse ≈ block.(c[:, 1]) .+ 10 .* block.(c[:, 2])
        end

        @testset "raster covariates on GridData and PointData sites" begin
            com = ComMatrix(Bool[1 0 1 0; 0 1 1 1], ["a", "b"], ["s1", "s2", "s3", "s4"])
            g = Assemblage(com, [1.0 1.0; 2.0 1.0; 1.0 2.0; 3.0 3.0])
            @test getcoords(places(g)) isa SpatialEcology.GridData
            addsitestats!(g, fine)
            @test sitestats(g).fine ≈ coordinates(g)[:, 1] .+ 10 .* coordinates(g)[:, 2]

            p = Assemblage(com, [1.1 1.2; 2.1 0.9; 9.0 9.0; 3.3 2.9]; cdtype = SpatialEcology.pointdata)
            @test getcoords(places(p)) isa SpatialEcology.PointData
            addsitestats!(p, fine)          # each point takes the cell it lies in
            v = sitestats(p).fine
            @test ismissing(v[3])           # off the raster
            @test v[[1, 2, 4]] ≈ [1.25 + 12.5, 2.25 + 7.5, 3.25 + 27.5]
        end

        @testset "a RasterStack adds a column per layer" begin
            a = fresh()
            addsitestats!(a, RasterStack((e = elev, e2 = 2 .* elev)))
            @test sitestats(a).e == elev[cellindices(a)]
            @test sitestats(a).e2 == 2 .* sitestats(a).e
        end

        @testset "a CRS mismatch is an error" begin
            c4326(r) = Rasters.setcrs(r, EPSG(4326))
            pasm = Assemblage(RasterSeries(c4326.(ranges), (; name = sp_names)), c4326(mask))
            other = Rasters.setcrs(elev, EPSG(3857))
            @test_throws ArgumentError addsitestats!(pasm, other)
            @test !("elev" in sitestatnames(pasm))
            addsitestats!(pasm, other; checkcrs = false)
            addsitestats!(pasm, c4326(elev), :same)
            addsitestats!(pasm, elev, :nocrs)       # an unknown CRS is not checked
            @test sitestats(pasm).elev == sitestats(pasm).same == sitestats(pasm).nocrs
        end

        @testset "rasters that cannot become sitestats" begin
            a = fresh()
            @test_throws ArgumentError addsitestats!(a, Raster(rand(4, 5), (x, y)))                      # no name
            @test_throws ArgumentError addsitestats!(a, Raster(rand(4, 5, 2), (x, y, Band(1:2))), :b)   # 3-D
        end

        @testset "a 1-D raster is still one value per site" begin
            a = fresh()
            vals = Raster(collect(1.0:nsite), (Dim{:site}(1:nsite),))
            addsitestats!(a, vals, :v)
            @test sitestats(a).v == 1.0:nsite
            @test_throws ErrorException addsitestats!(a, Raster(rand(4), (x,)), :w)   # wrong length
        end
    end

    @testset "crs from the species layers when the mask has none" begin
        c, other = EPSG(32633), EPSG(4326)
        players = [Rasters.setcrs(r, c) for r in ranges]
        pseries = RasterSeries(players, (; name = sp_names))
        fasm = Assemblage(pseries, mask)
        @test crs(fasm) == crs(domain(fasm)) == c
        @test occurrences(fasm) == occurrences(Assemblage(series, mask))
        @test crs(to_raster(richness(fasm), fasm)) == c
        @test crs(coarsen(fasm, 2)) == c
        # the same from a RasterStack, and with the mask in (Y, X) order
        pstack = RasterStack(NamedTuple{Tuple(Symbol.(sp_names))}(Tuple(players)))
        @test crs(Assemblage(pstack, mask)) == c
        @test crs(Assemblage(pstack, permutedims(mask, (Y, X)))) == c
        # a layer without a CRS does not conflict with one that has it
        mixed = RasterSeries([ranges[1], players[2], ranges[3]], (; name = sp_names))
        @test crs(Assemblage(mixed, mask)) == c
        # a mask with a CRS keeps it, whether or not the layers have one
        @test crs(Assemblage(series, Rasters.setcrs(mask, c))) == c
        @test crs(Assemblage(pseries, Rasters.setcrs(mask, c))) == c
        # a CRS that differs between the mask and a layer, or between layers, throws
        @test_throws ArgumentError Assemblage(pseries, Rasters.setcrs(mask, other))
        clash = RasterSeries([players[1], Rasters.setcrs(ranges[2], other), ranges[3]],
                             (; name = sp_names))
        @test_throws "sp_b" Assemblage(clash, mask)
        @test_throws ArgumentError Assemblage(clash, mask)
    end

    @testset "show" begin
        @test occursin("RasterData", sprint(show, asm.site.coords))
        @test occursin("SubRasterData view", sprint(show, view(asm, sites = 1:5).site.coords))
    end
end
