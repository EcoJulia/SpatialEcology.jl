using SpatialEcology
using SparseArrays
using DataFrames
using Random
using StableRNGs
using Test

const SE = SpatialEcology
import SpatialEcology: places, things   # imported from EcoBase, not re-exported

# Builds a fresh grid assemblage (mutating accessors run per-testset on a clean copy).
function makeasm(rng, nsp = 5)
    gc = reduce(vcat, [Float64[x y] for x in 0.0:5.0 for y in 0.0:5.0])
    nsite = size(gc, 1)
    mat = Matrix(sprand(rng, Bool, nsp, nsite, 0.5))
    Assemblage(mat, gc, string.(1:nsite), ["sp$i" for i in 1:nsp])
end

@testset "Get/Set data" begin
    rng = StableRNG(2024)

    @testset "accessors" begin
        asm = makeasm(rng)
        @test commatrix(asm) === commatrix(things(asm))
        @test occurrences(asm) === occurrences(commatrix(asm))
        @test traits(asm) === traits(things(asm))
        @test sitestats(asm) === places(asm).sitestats
        @test "name" in traitnames(asm)
        @test "sites" in sitestatnames(asm)
        @test size(coordinates(asm)) == (nsites(asm), 2)
    end

    @testset "dispersionfield" begin
        asm = makeasm(rng)
        df_idx = dispersionfield(asm, 1)
        @test length(df_idx) == nsites(asm)
        @test dispersionfield(asm, sitenames(asm)[1]) == df_idx   # index or name agree
    end

    @testset "addtraits! / addsitestats! with a vector" begin
        asm = makeasm(rng)
        addtraits!(asm, collect(1:nspecies(asm)), :score)
        @test traits(asm).score == collect(1:nspecies(asm))
        addsitestats!(asm, collect(1:nsites(asm)), :elev)
        @test sitestats(asm).elev == collect(1:nsites(asm))
        @test_throws ErrorException addtraits!(asm, [1, 2], :toofew)
        @test_throws ErrorException addsitestats!(asm, [1, 2], :toofew)
    end

    @testset "addtraits! / addsitestats! with a DataFrame join" begin
        asm = makeasm(rng)
        newtraits = DataFrame(name = speciesnames(asm), mass = collect(1.0:nspecies(asm)))
        addtraits!(asm, newtraits, :name)
        @test "mass" in traitnames(asm)
        @test collect(skipmissing(traits(asm).mass)) == collect(1.0:nspecies(asm))

        newsites = DataFrame(sites = sitenames(asm), elev = collect(1.0:nsites(asm)))
        addsitestats!(asm, newsites, :sites)
        @test "elev" in sitestatnames(asm)

        # no overlap in the join key -> abort
        @test_throws ErrorException addtraits!(asm, DataFrame(name = ["none"], mass = [0.0]), :name)
    end

    @testset "re-running addtraits! / addsitestats! with a DataFrame" begin
        asm = makeasm(rng)
        newtraits = DataFrame(species = reverse(speciesnames(asm)), pc1 = 1.0:nspecies(asm), pc2 = 2.0:nspecies(asm)+1)
        addtraits!(asm, newtraits, :species)
        once = copy(traits(asm))
        @test_logs (:info, r"pc1, pc2") addtraits!(asm, newtraits, :species)
        @test isequal(traits(asm), once)

        # new values replace the old ones, in place and without suffixed copies
        newer = transform(newtraits, :pc1 => (x -> 10 .* x) => :pc1)
        addtraits!(asm, newer, :species)
        @test traitnames(asm) == names(once)
        @test traits(asm).pc1 == 10 .* once.pc1
        @test traits(asm).pc2 == once.pc2
        @test traits(asm).name == speciesnames(asm)

        # makeunique = true still keeps both
        addtraits!(asm, newtraits, :species, makeunique = true)
        @test "pc1_1" in traitnames(asm)
        @test traits(asm).pc1_1 == once.pc1

        newsites = DataFrame(plot = sitenames(asm), elev = 1.0:nsites(asm))
        addsitestats!(asm, newsites, :plot)
        onceS = copy(sitestats(asm))
        @test_logs (:info, r"elev") addsitestats!(asm, newsites, :plot)
        @test isequal(sitestats(asm), onceS)
        addsitestats!(asm, transform(newsites, :elev => (x -> -x) => :elev), :plot)
        @test sitestatnames(asm) == names(onceS)
        @test sitestats(asm).elev == -onceS.elev
    end

    @testset "a failing addtraits! / addsitestats! join leaves the tables unchanged" begin
        asm = makeasm(rng)
        addtraits!(asm, DataFrame(name = speciesnames(asm), mass = 1.0:nspecies(asm)), :name)
        addsitestats!(asm, DataFrame(sites = sitenames(asm), elev = 1.0:nsites(asm)), :sites)
        beforeT, beforeS = copy(traits(asm)), copy(sitestats(asm))

        # a missing join key passes validation but makes `leftjoin` throw
        badtraits = DataFrame(name = [speciesnames(asm); missing], mass = 1.0:nspecies(asm)+1)
        @test_throws ArgumentError addtraits!(asm, badtraits, :name)
        @test isequal(traits(asm), beforeT)

        badsites = DataFrame(sites = [sitenames(asm); missing], elev = 1.0:nsites(asm)+1)
        @test_throws ArgumentError addsitestats!(asm, badsites, :sites)
        @test isequal(sitestats(asm), beforeS)
    end

    @testset "@traits and @sitestats" begin
        asm = makeasm(rng)
        addtraits!(asm, collect(1:nspecies(asm)), :score)
        addsitestats!(asm, collect(1:nsites(asm)), :elev)
        @test (@traits asm sum(:score)) == sum(1:nspecies(asm))
        @test (@sitestats asm sum(:elev)) == sum(1:nsites(asm))
        thr = 2                                            # a caller-local variable
        @test (@traits asm :score .> thr) == (collect(1:nspecies(asm)) .> thr)
    end

    @testset "getindex by symbol" begin
        asm = makeasm(rng)
        addsitestats!(asm, collect(1:nsites(asm)), :elev)
        addtraits!(asm, collect(1:nspecies(asm)), :score)
        @test asm[:elev] == collect(1:nsites(asm))         # a sitestat
        @test asm[:score] == collect(1:nspecies(asm))      # a trait
        @test asm[:, :elev] == asm[:elev]
        @test asm[!, :score] == asm[:score]      # `!` variant, trait branch
        @test asm[!, :elev] == asm[:elev]        # `!` variant, sitestat branch
        @test_throws ErrorException asm[:does_not_exist]
        @test_throws ErrorException asm[!, :does_not_exist]
    end

    @testset "speciesnames! / sitenames! keep every copy in step" begin
        asm = makeasm(rng)
        newsp = ["Abies alba", "Betula pendula", "Corylus avellana", "Dryas octopetala", "Erica tetralix"]
        @test speciesnames!(asm, newsp) === asm
        @test speciesnames(asm) == newsp
        @test traits(asm).name == newsp
        @test speciesnames(things(asm)) == newsp
        @test SE._islinked(traits(asm).name, commatrix(asm).speciesnames)   # one copy, shown by the table

        newsi = ["plot$i" for i in 1:nsites(asm)]
        @test sitenames!(asm, newsi) === asm
        @test sitenames(asm) == newsi
        @test sitestats(asm).sites == newsi
        @test sitenames(things(asm)) == newsi
        @test SE._islinked(sitestats(asm).sites, commatrix(asm).sitenames)

        # the new names work wherever names do
        @test speciesnames(view(asm, species = ["Corylus avellana"])) == ["Corylus avellana"]
        @test occupied(asm, "Abies alba") == occupied(asm, 1)
        @test getsite(asm, "plot3") == getsite(asm, 3)
        addtraits!(asm, DataFrame(sp = newsp, mass = 1.0:nspecies(asm)), :sp)
        @test traits(asm).mass == 1.0:nspecies(asm)
    end

    @testset "speciesnames! / sitenames! with pairs, a Dict or a function" begin
        asm = makeasm(rng)
        speciesnames!(asm, "sp1" => "Abies alba", :sp2 => "Betula pendula")
        @test speciesnames(asm) == ["Abies alba", "Betula pendula", "sp3", "sp4", "sp5"]
        @test traits(asm).name == speciesnames(asm)
        speciesnames!(asm, "sp3" => "sp4", "sp4" => "sp3")                     # a swap
        @test speciesnames(asm)[3:4] == ["sp4", "sp3"]
        speciesnames!(asm, Dict("sp5" => "Erica tetralix"))
        @test speciesnames(asm)[5] == "Erica tetralix"
        speciesnames!(uppercase, asm)
        @test speciesnames(asm) == ["ABIES ALBA", "BETULA PENDULA", "SP4", "SP3", "ERICA TETRALIX"]
        @test traits(asm).name == speciesnames(asm)

        sitenames!(s -> "plot" * s, asm)
        @test sitenames(asm) == ["plot$i" for i in 1:nsites(asm)]
        sitenames!(asm, "plot1" => "first")
        @test sitenames(asm)[1] == "first" == sitenames(things(asm))[1]

        # whatever comes in is stored as String
        speciesnames!(asm, split("a b c d e"))
        @test speciesnames(asm) isa AbstractVector{String}
        @test traits(asm).name isa AbstractVector{String}
        speciesnames!(asm, [:v, :w, :x, :y, :z])
        @test speciesnames(asm) == ["v", "w", "x", "y", "z"]
    end

    @testset "speciesnames! / sitenames! on a ComMatrix" begin
        cm = commatrix(makeasm(rng))
        @test speciesnames!(cm, ["a", "b", "c", "d", "e"]) === cm
        @test speciesnames(cm) == ["a", "b", "c", "d", "e"]
        sitenames!(cm, "1" => "one")
        @test sitenames(cm)[1] == "one"
        @test cm["a", "one"] == cm[1, 1]
    end

    @testset "a failing rename changes nothing" begin
        asm = makeasm(rng)
        sp, tr, si, ss = copy(speciesnames(asm)), copy(traits(asm)), copy(sitenames(asm)), copy(sitestats(asm))
        unchanged() = speciesnames(asm) == sp && traits(asm) == tr &&
                      sitenames(asm) == si && sitenames(things(asm)) == si && sitestats(asm) == ss
        @test_throws ArgumentError speciesnames!(asm, ["a", "b"])                  # wrong length
        @test_throws ArgumentError speciesnames!(asm, ["a", "a", "b", "c", "d"])   # duplicates
        @test_throws ArgumentError speciesnames!(asm, ["a", missing, "b", "c", "d"])
        @test_throws ArgumentError speciesnames!(asm, "nosuch" => "a")
        @test_throws ArgumentError speciesnames!(asm, "sp1" => "sp2")              # makes a duplicate
        @test_throws ArgumentError speciesnames!(asm, 1 => "a")                    # names, not positions
        @test_throws ArgumentError speciesnames!(asm, "sp1" => missing)
        @test_throws ArgumentError speciesnames!(n -> "same", asm)
        @test_throws ArgumentError sitenames!(asm, fill("x", nsites(asm)))
        @test_throws ArgumentError sitenames!(asm, si[1:end-1])
        @test_throws ArgumentError sitenames!(asm, "nosuch" => "x")
        @test unchanged()
    end

    @testset "views follow a renamed parent, but cannot be renamed" begin
        asm = makeasm(rng)
        v = view(asm, species = [1, 3], sites = 2:5)
        vv = view(v, sites = 2:3)
        speciesnames!(asm, ["a", "b", "c", "d", "e"])
        sitenames!(asm, ["s$i" for i in 1:nsites(asm)])
        @test speciesnames(v) == ["a", "c"] == traits(v).name
        @test sitenames(v) == ["s2", "s3", "s4", "s5"] == sitenames(things(v))
        @test sitenames(vv) == ["s3", "s4"] == sitenames(things(vv))

        @test_throws ArgumentError speciesnames!(v, ["x", "y"])
        @test_throws ArgumentError speciesnames!(v, "a" => "x")
        @test_throws ArgumentError speciesnames!(uppercase, v)
        @test_throws ArgumentError sitenames!(v, ["w", "x", "y", "z"])
        @test_throws ArgumentError sitenames!(uppercase, vv)
        @test_throws ArgumentError speciesnames!(commatrix(v), ["x", "y"])
        @test_throws ArgumentError sitenames!(places(v), ["w", "x", "y", "z"])
        @test speciesnames(asm) == ["a", "b", "c", "d", "e"]
        @test sitenames(asm) == ["s$i" for i in 1:nsites(asm)]
    end

    @testset "a coarsened assemblage renames on its own" begin
        asm = makeasm(rng)
        agg = coarsen(asm, 2)
        speciesnames!(agg, ["a", "b", "c", "d", "e"])
        @test traits(asm).name == speciesnames(asm) == ["sp$i" for i in 1:nspecies(asm)]
    end

    @testset "a non-String sites column is stored as Strings" begin
        gc = reduce(vcat, [Float64[x y] for x in 0.0:2.0 for y in 0.0:2.0])
        asm = Assemblage(trues(2, 9), gc, string.(1:9), ["a", "b"]; sitestat = DataFrame(sites = 1:9))
        @test sitestats(asm).sites == string.(1:9)
        @test eltype(sitestats(asm).sites) == String
        sitenames!(asm, string.('a':'i'))
        @test sitestats(asm).sites == string.('a':'i')
        @test eltype(sitestats(asm).sites) == String
    end

    @testset "one copy of the names (#107)" begin
        # Every getter shows the community matrix's names, and the name columns of the
        # tables are read-only views of the matrix's own vectors, placed first.
        function onecopy(asm)
            cm = commatrix(asm)
            sp, si = speciesnames(cm), sitenames(cm)
            speciesnames(asm) == speciesnames(things(asm)) == sp == traits(asm).name &&
                sitenames(asm) == sitenames(things(asm)) == sitenames(places(asm)) == si == sitestats(asm).sites &&
                SE._islinked(traits(asm).name, cm.speciesnames) &&
                SE._islinked(sitestats(asm).sites, cm.sitenames) &&
                names(traits(asm))[1] == "name" && names(sitestats(asm))[1] == "sites"
        end

        @testset "every write path keeps one copy" begin
            asm = makeasm(rng)
            @test onecopy(asm)
            addtraits!(asm, DataFrame(sp = reverse(speciesnames(asm)), mass = 1.0:nspecies(asm)), :sp)
            addtraits!(asm, collect(1:nspecies(asm)), :score)
            addsitestats!(asm, DataFrame(plot = sitenames(asm), elev = 1.0:nsites(asm)), :plot)
            addsitestats!(asm, collect(1:nsites(asm)), :cover)
            @test onecopy(asm)
            speciesnames!(uppercase, asm)
            sitenames!(s -> "plot" * s, asm)
            speciesnames!(asm, "SP1" => "first")
            sitenames!(asm, Dict("plot1" => "p1"))
            @test onecopy(asm)
            @test traits(asm).name[1] == "first" && sitestats(asm).sites[1] == "p1"
            @test onecopy(copy(asm))
            @test onecopy(copy(view(asm, species = 2:4, sites = 3:20)))
            @test onecopy(Assemblage(asm))
            @test onecopy(coarsen(asm, 2))
            r = matrixrandomizer(asm)
            @test onecopy(rand(r))
            @test onecopy(rand!(r))

            gc = reduce(vcat, [Float64[x y] for x in 0.0:5.0 for y in 0.0:5.0])
            mat = zeros(Bool, 4, size(gc, 1)); mat[1, 1] = mat[2, 5] = mat[2, 7] = true
            a = Assemblage(mat, gc, string.(1:size(gc, 1)), ["a", "b", "c", "d"];
                           traits = DataFrame(name = ["a", "b", "c", "d"], mass = 1:4),
                           dropemptyspecies = true, dropemptysites = true)
            @test onecopy(a)
            @test traits(a).mass == [1, 2] && sitenames(a) == ["1", "5", "7"]
        end

        @testset "nothing can split the copies" begin
            asm = makeasm(rng)
            addtraits!(asm, collect(nspecies(asm):-1:1), :mass)
            addsitestats!(asm, collect(nsites(asm):-1:1), :elev)
            sp, si = copy(speciesnames(asm)), copy(sitenames(asm))
            tr, ss = copy(traits(asm)), copy(sitestats(asm))
            unchanged() = speciesnames(asm) == sp && sitenames(asm) == si &&
                          traits(asm) == tr && sitestats(asm) == ss && onecopy(asm)

            @test_throws ArgumentError speciesnames(asm)[1] = "x"
            @test_throws ArgumentError sitenames(asm)[1] = "x"
            @test_throws ArgumentError speciesnames(asm) .= "x"
            @test_throws ArgumentError sort!(speciesnames(asm), rev = true)
            @test_throws ArgumentError traits(asm).name[1] = "x"
            @test_throws ArgumentError traits(asm)[1, :name] = "x"
            @test_throws ArgumentError sitestats(asm)[1, :sites] = "x"
            @test_throws ArgumentError sort!(traits(asm), :mass)
            @test_throws ArgumentError sort!(sitestats(asm), :elev)
            @test_throws ArgumentError deleteat!(traits(asm), 1)
            @test_throws ArgumentError filter!(:elev => >(3), sitestats(asm))
            @test_throws ArgumentError empty!(traits(asm))
            @test_logs (:error, r"column :name") (@test_throws ArgumentError push!(traits(asm), ("new", 0)))
            @test_throws ArgumentError addtraits!(asm, reverse(sp), :name)
            @test_throws ArgumentError addsitestats!(asm, reverse(si), :sites)
            # a key given twice would give its species or site two rows
            @test_throws ArgumentError addtraits!(asm, DataFrame(sp = [sp; sp[1]], m = 1:length(sp)+1), :sp)
            @test_throws ArgumentError addsitestats!(asm, DataFrame(s = [si; si[2]], m = 1:length(si)+1), :s)
            @test unchanged()
        end

        @testset "a replaced name column is put back" begin
            asm = makeasm(rng)
            traits(asm).name = reverse(speciesnames(asm))
            @test_logs (:warn, r"cannot be replaced") traits(asm)
            @test onecopy(asm)
            sitestats(asm).sites .= "x"
            @test_logs (:warn, r"cannot be replaced") sitestats(asm)
            @test onecopy(asm)
            select!(sitestats(asm), Not(:sites))
            @test_logs (:warn, r"cannot be replaced") places(asm)
            @test onecopy(asm)
            select!(traits(asm), Not(:name))
            @test_logs (:warn, r"cannot be replaced") @test asm[:name] == speciesnames(asm)
            # a column moved away from the front is moved back without a fuss
            addtraits!(asm, collect(1:nspecies(asm)), :score)
            select!(traits(asm), :score, :name)
            @test_logs traits(asm)
            @test onecopy(asm)
            # a view repairs its parent
            v = view(asm, species = 1:2)
            traits(asm).name = reverse(speciesnames(asm))
            @test_logs (:warn, r"cannot be replaced") traits(v)
            @test traits(v).name == speciesnames(v)
            @test onecopy(asm)
        end

        @testset "views show their parent's names and cannot write them" begin
            asm = makeasm(rng)
            v = view(asm, species = [1, 3, 4], sites = 2:10)
            vv = view(v, species = [3, 1], sites = 2:4)
            speciesnames!(asm, ["a", "b", "c", "d", "e"])
            sitenames!(asm, ["s$i" for i in 1:nsites(asm)])
            for w in (v, vv)
                @test speciesnames(w) == traits(w).name == speciesnames(commatrix(w)) == speciesnames(things(w))
                @test sitenames(w) == sitestats(w).sites == sitenames(things(w)) == sitenames(places(w))
            end
            @test speciesnames(vv) == ["d", "a"]
            @test sitenames(vv) == ["s3", "s4", "s5"]
            @test_throws ArgumentError traits(v).name[1] = "x"
            @test_throws ArgumentError speciesnames(vv)[1] = "x"
            @test_throws ArgumentError sitestats(vv)[1, :sites] = "x"
            @test_throws ArgumentError sitenames(places(vv))[1] = "x"
            @test speciesnames(asm) == ["a", "b", "c", "d", "e"]
        end

        @testset "the constructors check the names" begin
            gc = reduce(vcat, [Float64[x y] for x in 0.0:2.0 for y in 0.0:2.0])
            mat = trues(2, 9)
            @test_throws ArgumentError ComMatrix(mat, ["a", "a"], string.(1:9))
            @test_throws ArgumentError ComMatrix(mat, ["a", "b"], fill("s", 9))
            @test_throws ArgumentError commatrix(makeasm(rng))[[1, 1], :]
            @test_throws ArgumentError Assemblage(mat, gc, string.(1:9), ["a", "a"])
            @test_throws ArgumentError Assemblage(mat, gc, string.(1:9), ["a", "b"]; traits = DataFrame(name = ["b", "a"]))
            @test_throws ArgumentError Assemblage(mat, gc, string.(1:9), ["a", "b"]; sitestat = DataFrame(sites = string.(9:-1:1)))
            @test_throws ArgumentError Assemblage(mat, gc, string.(1:9), ["a", "b"]; sitestat = DataFrame(sites = [1:8; missing]))
            @test_throws ArgumentError SE.Locations(SE.GridData(gc), DataFrame(sites = fill("s", 9)))

            # an Int sites column that matches is stored as Strings
            a = Assemblage(mat, gc, string.(1:9), ["a", "b"]; sitestat = DataFrame(elev = 1:9, sites = 1:9))
            @test sitestats(a).sites == string.(1:9)
            @test sitestatnames(a) == ["sites", "elev"]
            @test onecopy(a)

            # a traits table without names gets them, and the caller's tables are left alone
            df = DataFrame(mass = [1.0, 2.0])
            a = Assemblage(mat, gc, string.(1:9), ["a", "b"]; traits = df)
            @test traitnames(a) == ["name", "mass"] && onecopy(a)
            @test names(df) == ["mass"] && traits(a) !== df
            df = DataFrame(name = ["a", "b"], mass = [1.0, 2.0])
            a = Assemblage(mat, gc, string.(1:9), ["a", "b"]; traits = df)
            traits(a).mass .= 0
            @test df.name isa Vector{String} && df.mass == [1.0, 2.0]

            # a table already showing another assemblage's names is refused
            b = Assemblage(mat, gc, string.(1:9), ["c", "d"])
            @test_throws ArgumentError Assemblage(places(a), things(b))
            @test_throws ArgumentError SE.SpeciesData(commatrix(b), traits(a))
            @test_throws ArgumentError SE.Locations(SE.GridData(gc), sitestats(a))
            @test onecopy(Assemblage(copy(places(a)), things(b)))
            @test onecopy(Assemblage(mat, gc, string.(1:9), ["c", "d"]; traits = traits(b)))
        end

        @testset "a Locations names its own sites until it joins an Assemblage" begin
            gc = reduce(vcat, [Float64[x y] for x in 0.0:2.0 for y in 0.0:2.0])
            lo = SE.Locations(SE.GridData(gc), DataFrame(elev = 1:9))
            @test sitenames(lo) == string.(1:9)
            sitenames!(lo, string.('a':'i'))
            @test sitenames(lo) == string.('a':'i')
            @test_throws ArgumentError sitenames(lo)[1] = "x"
            asm = Assemblage(lo, SE.SpeciesData(ComMatrix(trues(2, 9), ["x", "y"], string.('a':'i')), DataFrame(mass = [1, 2])))
            @test onecopy(asm)
            @test_throws ArgumentError sitenames!(places(asm), string.(1:9))
            sitenames!(asm, string.(1:9))
            @test sitenames(lo) == string.(1:9)
        end
    end
end
