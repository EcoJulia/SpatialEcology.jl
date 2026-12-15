using CSV
using DataFrames
using SparseArrays
using SpatialEcology
using Test

const SE = SpatialEcology

@testset "Constructors" begin

    @testset "ComMatrix from DataFrame" begin
        # Phylocom long format: [site, abundance, species] with a String species column
        phylo = DataFrame(site = ["s1", "s1", "s2", "s2"],
                          abu  = [1, 1, 1, 1],
                          species = ["a", "b", "a", "c"])
        cmp = ComMatrix(phylo)
        @test nspecies(cmp) == 3
        @test nsites(cmp) == 2
        @test sort(speciesnames(cmp)) == ["a", "b", "c"]
        @test sort(sitenames(cmp)) == ["s1", "s2"]

        # Wide format with species names in the first column
        wide = DataFrame(species = ["sp1", "sp2"], siteA = [1, 0], siteB = [1, 1])
        cm_s = ComMatrix(wide)
        @test speciesnames(cm_s) == ["sp1", "sp2"]
        @test sitenames(cm_s) == ["siteA", "siteB"]
        @test eltype(occurrences(cm_s)) == Bool

        # Wide format, no species column -> species get auto names, integer abundances
        cm_a = ComMatrix(DataFrame(siteA = [2, 0, 3], siteB = [0, 5, 1]))
        @test eltype(occurrences(cm_a)) <: Integer
        @test Matrix(occurrences(cm_a)) == [2 0; 0 5; 3 1]
        @test sitetotals(cm_a) == [5, 6]

        # Float abundances stay Float
        cm_r = ComMatrix(DataFrame(siteA = [0.2, 0.0, 0.3], siteB = [0.0, 0.5, 0.1]))
        @test eltype(occurrences(cm_r)) == Float64

        # Float values outside [0,1] still construct (with an informational note)
        cm_big = ComMatrix(DataFrame(siteA = [0.2, 1.5], siteB = [0.0, 2.0]))
        @test eltype(occurrences(cm_big)) == Float64
    end

    @testset "ComMatrix keyword constructor" begin
        cm = ComMatrix(species = ["a", "b", "a", "c"], sites = ["s1", "s1", "s2", "s2"])
        @test nspecies(cm) == 3
        @test nsites(cm) == 2

        cm2 = ComMatrix(species = ["a", "b", "a"], sites = ["s1", "s1", "s2"],
                        abundances = [3, 4, 5])
        @test eltype(occurrences(cm2)) <: Integer
        @test sum(occurrences(cm2)) == 12
    end

    @testset "ComMatrix from matrix with name validation" begin
        m = rand(Bool, 3, 4)
        cm = ComMatrix(m, ["a", "b", "c"], ["s1", "s2", "s3", "s4"])
        @test nspecies(cm) == 3 && nsites(cm) == 4
        @test_throws ArgumentError ComMatrix(m, ["a", "b"], ["s1", "s2", "s3", "s4"])
        @test_throws ArgumentError ComMatrix(m, ["a", "b", "c"], ["s1", "s2"])
    end

    @testset "Assemblage from a single worldmap DataFrame" begin
        wm = DataFrame(species = ["a", "a", "b", "c"],
                       ignored1 = [1, 2, 3, 4],
                       ignored2 = [5, 6, 7, 8],
                       long = [10.0, 11.0, 10.0, 12.0],
                       lat  = [55.0, 56.0, 55.0, 57.0])
        asm = Assemblage(wm)
        @test asm isa Assemblage
        @test nspecies(asm) == 3
        @test nsites(asm) == 3

        # a single DataFrame that is not in worldmap format is rejected
        @test_throws ArgumentError Assemblage(DataFrame(a = 1:3, b = 4:6))
    end

    @testset "gridded coords with a gap" begin
        # x at 0,1,2,4 (the cell at x=3 is missing) exercises the grid-inference
        # branch that allows regularly spaced grids with empty cells
        coords = reduce(vcat, [Float64[x y] for x in [0.0, 1.0, 2.0, 4.0] for y in 0.0:1.0])
        cm = ComMatrix(rand(Bool, 3, size(coords, 1)), string.(1:3), string.(1:size(coords, 1)))
        a = Assemblage(cm, coords)
        @test a isa Assemblage{Bool, SE.Locations{SE.GridData}}
        @test xrange(a) == 0.0:1.0:4.0
    end

    @testset "dropemptyspecies via the (Locations, SpeciesData) constructor" begin
        gc = reduce(vcat, [Float64[x y] for x in 0.0:5.0 for y in 0.0:5.0])
        nsite = size(gc, 1)
        mat = zeros(Bool, 5, nsite); mat[1, 1] = true; mat[2, 2] = true   # species 3,4,5 empty
        cm = ComMatrix(mat, string.(1:5), string.(1:nsite))
        loc = SE.createLocations(gc, SE.griddata, DataFrame(sites = string.(1:nsite)))
        sp  = SE.SpeciesData(cm, DataFrame(name = string.(1:5)))
        a = Assemblage(loc, sp; dropemptyspecies = true)
        @test nspecies(a) == 2
    end

    @testset "Assemblage with coords as a DataFrame" begin
        cm = ComMatrix(rand(Bool, 4, 3), ["a", "b", "c", "d"], ["s1", "s2", "s3"])

        # two numeric columns -> taken directly as an [x y] matrix
        coords2 = DataFrame(x = [0.0, 1.0, 2.0], y = [0.0, 0.0, 0.0])
        a2 = Assemblage(cm, coords2)
        @test nsites(a2) == 3

        # three columns (a site-name column plus x and y) -> columns are guessed
        coords3 = DataFrame(site = ["s1", "s2", "s3"], x = [0.0, 1.0, 2.0], y = [0.0, 0.0, 0.0])
        a3 = Assemblage(cm, coords3)
        @test nsites(a3) == 3

        # an unusable shape is rejected
        bad = DataFrame(a = [1, 2, 3], b = [1, 2, 3], c = [1, 2, 3], d = [1, 2, 3])
        @test_throws ArgumentError Assemblage(cm, bad)
    end

    @testset "Tables.jl sources" begin
        nt = (species = ["sp1", "sp2"], siteA = [1, 0], siteB = [1, 1])
        cm = ComMatrix(nt; verbose = false)
        @test speciesnames(cm) == ["sp1", "sp2"]
        @test sitenames(cm) == ["siteA", "siteB"]
        @test occurrences(cm) == occurrences(ComMatrix(DataFrame(nt); verbose = false))

        rows = [(site = "s1", abu = 2, species = "a"), (site = "s2", abu = 1, species = "b")]
        cmr = ComMatrix(rows; verbose = false)
        @test sitenames(cmr) == ["s1", "s2"]
        @test eltype(occurrences(cmr)) == Int

        # CSV.File, for the occurrences and for the coordinates
        dir = mktempdir()
        occfile, crdfile = joinpath(dir, "occ.csv"), joinpath(dir, "crd.csv")
        CSV.write(occfile, DataFrame(site = ["s1", "s1", "s2", "s3"], abu = [1, 1, 1, 1], species = ["a", "b", "a", "c"]))
        CSV.write(crdfile, DataFrame(site = ["s1", "s2", "s3"], lon = [10.0, 11.0, 12.0], lat = [55.0, 55.0, 55.0]))
        asm = Assemblage(CSV.File(occfile), CSV.File(crdfile); verbose = false)
        @test nsites(asm) == 3
        @test nspecies(asm) == 3
        @test coordinates(asm)[:, 1] == [10.0, 11.0, 12.0]
        asm2 = Assemblage(ComMatrix(CSV.File(occfile); verbose = false), CSV.File(crdfile); verbose = false)
        @test occurrences(asm2) == occurrences(asm)

        # a single worldmap table given as rows
        wmrows = [(species = "a", i1 = 1, i2 = 1, long = 10.0, lat = 55.0),
                  (species = "b", i1 = 1, i2 = 1, long = 11.0, lat = 55.0)]
        @test nsites(Assemblage(wmrows; verbose = false)) == 2

        # anything else is refused with an ArgumentError rather than a MethodError
        @test_throws ArgumentError ComMatrix("not a table")
        @test_throws ArgumentError Assemblage([1, 2, 3])
        @test_throws ArgumentError Assemblage(rand(Bool, 2, 3), rand(3, 2))
        @test_throws ArgumentError Assemblage(cm, "not coordinates")
    end

    @testset "explicit format" begin
        codes = DataFrame(site = ["s1", "s2", "s2"], abu = [1, 1, 1], species = [101, 102, 101])
        # :auto reads a Phylocom table with numeric species codes as a wide table
        @test sitenames(ComMatrix(codes; verbose = false)) == ["abu", "species"]
        cm = ComMatrix(codes; format = :phylocom, verbose = false)
        @test speciesnames(cm) == ["101", "102"]
        @test sitenames(cm) == ["s1", "s2"]
        @test eltype(occurrences(cm)) == Bool
        @test nrecords(cm) == 3

        # an explicit :wide never tries Phylocom
        @test_throws ArgumentError ComMatrix(DataFrame(site = ["s1"], abu = [1], species = ["a"]); format = :wide, verbose = false)

        # layouts that do not fit the format, and unknown formats
        @test_throws ArgumentError ComMatrix(DataFrame(a = ["x"], b = [1]); format = :phylocom)
        @test_throws ArgumentError ComMatrix(codes; format = :long)
        @test_throws ArgumentError ComMatrix(codes; format = :worldmap)
        @test_throws ArgumentError Assemblage(codes, [0.0 0.0; 1.0 0.0]; format = :worldmap)

        # worldmap with projected coordinates and numeric species codes
        wmp = DataFrame(species = [1, 1, 2], i1 = 0, i2 = 0,
                        x = [500_000.0, 510_000.0, 500_000.0], y = [6.10e6, 6.10e6, 6.11e6])
        @test_throws ArgumentError Assemblage(wmp)
        @test_throws ArgumentError Assemblage(wmp; format = :phylocom)
        asm = Assemblage(wmp; format = :worldmap, verbose = false)
        @test nspecies(asm) == 2
        @test nsites(asm) == 3
        @test speciesnames(asm) == ["1", "2"]
    end

    @testset "valuetype" begin
        abund = DataFrame(siteA = [2, 0, 3], siteB = [0, 5, 1])
        @test_throws ArgumentError ComMatrix(abund; valuetype = Bool, verbose = false)
        @test eltype(occurrences(ComMatrix(abund; valuetype = Float64, verbose = false))) == Float64
        @test_throws ArgumentError ComMatrix(DataFrame(s = [0.5, 1.0]); valuetype = Int, verbose = false)

        pa = DataFrame(siteA = [1, 0], siteB = [0, 1])
        @test eltype(occurrences(ComMatrix(pa; verbose = false))) == Bool
        @test eltype(occurrences(ComMatrix(pa; valuetype = Int, verbose = false))) == Int

        phylo1 = DataFrame(site = ["s1", "s2"], abu = [1, 1], species = ["a", "b"])
        @test eltype(occurrences(ComMatrix(phylo1; valuetype = Int, verbose = false))) == Int
        @test_throws ArgumentError ComMatrix(DataFrame(site = ["s1"], abu = [3], species = ["a"]); valuetype = Bool, verbose = false)

        # non-numeric values are an ArgumentError, not a MethodError
        @test_throws ArgumentError ComMatrix(DataFrame(sp = ["a", "b"], s1 = [1, 0], s2 = [0, 1], s3 = ["x", "y"]); verbose = false)

        # Phylocom: repeated site-species rows are summed, zero abundances are absences
        dup = DataFrame(site = ["s1", "s1", "s2", "s2"], abu = [2, 3, 0, 1], species = ["a", "a", "a", "b"])
        @test Matrix(occurrences(ComMatrix(dup; verbose = false))) == [5 0; 0 1]
    end

    @testset "verbose" begin
        wide = DataFrame(species = ["sp1", "sp2"], siteA = [1, 0], siteB = [1, 1])
        @test_logs (:info, r"wide format, species as rows") ComMatrix(wide)
        @test_logs ComMatrix(wide; verbose = false)

        # exactly one message, naming the guessed coordinate columns and how sites were paired
        coords = DataFrame(site = ["siteA", "siteB"], lat = [55.0, 56.0], lon = [10.0, 10.0])
        @test_logs (:info, r"x = `lat`, y = `lon` \(guessed: the two numeric columns, in order\)\n.*matched to coordinates by name, using column `site`"s) Assemblage(wide, coords)
        @test_logs (:info, r"by position \(row i of the coordinates is site i\)") Assemblage(wide, [10.0 55.0; 10.0 56.0])
        @test_logs Assemblage(wide, coords; verbose = false)

        a = Assemblage(wide, coords; xycols = (:lon, :lat), verbose = false)
        @test coordinates(a)[:, 1] == [10.0, 10.0]
        @test coordinates(Assemblage(wide, coords; xycols = (3, 2), verbose = false)) == coordinates(a)
        @test_throws ArgumentError Assemblage(wide, coords; xycols = (:lon, :nope), verbose = false)
        @test_throws ArgumentError Assemblage(wide, coords; xycols = (:site, :lat), verbose = false)
    end

    @testset "sites matched to coordinates by name" begin
        cm = ComMatrix(Bool[1 0 0; 0 1 1], ["sp1", "sp2"], ["a", "b", "c"])
        shuffled = DataFrame(site = ["c", "b", "a"], x = [3.0, 2.0, 1.0], y = [0.0, 0.0, 0.0])
        a = Assemblage(cm, shuffled; verbose = false)
        @test coordinates(a)[:, 1] == [1.0, 2.0, 3.0]
        @test sitenames(a) == ["a", "b", "c"]
        @test_logs (:info, r"matched to coordinates by name, using column `site`; the coordinate rows were reordered") Assemblage(cm, shuffled)
        @test coordinates(Assemblage(cm, shuffled; match_to_coords = false, verbose = false))[:, 1] == [3.0, 2.0, 1.0]

        # extra coordinate rows are dropped; missing or repeated names are errors
        extra = DataFrame(site = ["z", "c", "b", "a"], x = [9.0, 3.0, 2.0, 1.0], y = 0.0)
        @test coordinates(Assemblage(cm, extra; verbose = false))[:, 1] == [1.0, 2.0, 3.0]
        @test_throws ArgumentError Assemblage(cm, DataFrame(site = ["a", "b", "z"], x = [1.0, 2.0, 3.0], y = 0.0); verbose = false)
        @test_throws ArgumentError Assemblage(cm, DataFrame(site = ["a", "b", "b", "c"], x = 1.0:4.0, y = 0.0); verbose = false)

        # numeric site IDs, named by `sitecol` or as the one column besides `xycols`
        ids = ComMatrix(Bool[1 0 1], ["sp1"], ["10", "20", "30"])
        idcoords = DataFrame(lon = [3.0, 1.0, 2.0], lat = 0.0, id = [30, 10, 20])
        @test_throws ArgumentError Assemblage(ids, idcoords; verbose = false)   # three numeric columns
        @test coordinates(Assemblage(ids, idcoords; sitecol = :id, verbose = false))[:, 1] == [1.0, 2.0, 3.0]
        @test coordinates(Assemblage(ids, idcoords; xycols = (:lon, :lat), verbose = false))[:, 1] == [1.0, 2.0, 3.0]
        @test_throws ArgumentError Assemblage(ids, [1.0 0.0; 2.0 0.0; 3.0 0.0]; sitecol = 1, verbose = false)

        # site names given as a vector, one per coordinate row
        mat = [3.0 0.0; 1.0 0.0; 2.0 0.0]
        @test coordinates(Assemblage(ids, mat; sitecol = ["30", "10", "20"], verbose = false))[:, 1] == [1.0, 2.0, 3.0]
        @test coordinates(Assemblage(ids, mat; sitecol = [30, 10, 20], verbose = false))[:, 1] == [1.0, 2.0, 3.0]
        @test coordinates(Assemblage(ids, mat; sitecol = [30, 10, 20], xycols = (1, 2), verbose = false))[:, 1] == [1.0, 2.0, 3.0]
        @test_logs (:info, r"site names from the `sitecol` vector[\s\S]*matched to coordinates by name, using the `sitecol` vector; the coordinate rows were reordered") Assemblage(ids, mat; sitecol = [30, 10, 20])
        @test coordinates(Assemblage(ids, idcoords; sitecol = idcoords.id, xycols = (:lon, :lat), verbose = false))[:, 1] == [1.0, 2.0, 3.0]
        # the vector wins over a site column in the table
        @test coordinates(Assemblage(cm, shuffled; sitecol = ["a", "b", "c"], verbose = false))[:, 1] == [3.0, 2.0, 1.0]
        @test_throws DimensionMismatch Assemblage(ids, mat; sitecol = ["30", "10"], verbose = false)
        @test_throws DimensionMismatch Assemblage(cm, shuffled; sitecol = ["a", "b", "c", "d"], verbose = false)
        @test_throws ArgumentError Assemblage(ids, mat; sitecol = ["30", "10", "99"], verbose = false)
        @test sitenames(Assemblage(ComMatrix(Bool[1 0 1]), mat; sitecol = ["x", "y", "z"], verbose = false)) == ["x", "y", "z"]

        # occurrence tables are matched too
        phylo = DataFrame(site = ["a", "b", "c"], abu = 1, species = ["sp1", "sp2", "sp2"])
        @test coordinates(Assemblage(phylo, shuffled; verbose = false))[:, 1] == [1.0, 2.0, 3.0]

        # occurrences without site names are paired by position and take the coordinates' names
        rows = DataFrame(sp1 = [1, 0, 0], sp2 = [0, 1, 1])   # sites as rows, no name column
        g = Assemblage(rows, shuffled; sitecolumns = false, verbose = false)
        @test sitenames(g) == ["c", "b", "a"]
        @test coordinates(g)[:, 1] == [3.0, 2.0, 1.0]
        @test sitenames(Assemblage(ComMatrix(Bool[1 0 0; 0 1 1]), shuffled; verbose = false)) == ["c", "b", "a"]
        @test_throws DimensionMismatch Assemblage(rows, extra; sitecolumns = false, verbose = false)
    end

    @testset "grid or points" begin
        lattice = [0 0; 0 1; 1 0; 1 1]
        @test SE.createLocations(lattice).coords isa SE.PointData        # :auto keeps integer coordinates as points
        @test SE.createLocations(float.(lattice)).coords isa SE.GridData
        @test SE.createLocations(lattice, SE.griddata).coords isa SE.GridData
        @test SE.GridData(lattice) isa SE.GridData

        uneven = [0.0 0.0; 0.3 1.0; 1.7 0.0]
        @test SE.createLocations(uneven).coords isa SE.PointData
        @test_throws ArgumentError SE.createLocations(uneven, SE.griddata)
        @test_throws ArgumentError SE.GridData(uneven)

        cm4 = ComMatrix(rand(Bool, 2, 4), ["a", "b"], string.(1:4))
        @test_logs (:info, r"integer coordinates are read as points.*cdtype = SpatialEcology.griddata"s) Assemblage(cm4, lattice)
        cm3 = ComMatrix(rand(Bool, 2, 3), ["a", "b"], string.(1:3))
        @test_logs (:info, r"points \(auto-detected: not a regular grid, as the x coordinates are not evenly spaced") Assemblage(cm3, uneven)

        # more or fewer coordinate rows than sites
        @test_throws DimensionMismatch Assemblage(cm4, float.(lattice[1:3, :]); verbose = false)
    end

    @testset "no ambiguous constructors" begin
        constructors = filter(Test.detect_ambiguities(SpatialEcology)) do (m1, m2)
            m1.name in (:Assemblage, :ComMatrix) || m2.name in (:Assemblage, :ComMatrix)
        end
        @test isempty(constructors)
    end

    @testset "inner-constructor dimension checks" begin
        cm = ComMatrix(rand(Bool, 3, 5), string.(1:3), string.(1:5))
        @test_throws DimensionMismatch SE.SpeciesData(cm, DataFrame(name = 1:2))
        coords = SE.GridData(reduce(vcat, [Float64[x y] for x in 0.0:1.0 for y in 0.0:1.0]))
        @test_throws DimensionMismatch SE.Locations{SE.GridData}(coords, DataFrame(sites = 1:99))
    end
end
