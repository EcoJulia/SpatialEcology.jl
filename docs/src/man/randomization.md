# Randomizations

```@contents
Pages = ["randomization.md"]
```

The methods for matrix randomizations defined in 
[RandomBooleanMatrices](https://github.com/EcoJulia/RandomBooleanMatrices.jl)
are defined for the SpatialEcology types `ComMatrix` and `Assemblage`. These 
methods randomize the cells of a presence-absence matrix while keeping row and 
column sums constant - a very widely used method for randomizing ecological
communities for null model analysis (see e.g. 
[Miklós, I. and Podani, J. (2004), RANDOMIZATION OF PRESENCE–ABSENCE MATRICES: COMMENTS AND NEW ALGORITHMS. Ecology, 85: 86-92](https://doi.org/10.1890/03-0101)).
They are only defined for presence-absence (`Bool`) data.

To simulate random communities, you create a `matrixrandomizer` for your 
object, and then draw from it with `rand` or `rand!`. For example, using the
amphibian data from the tutorial:
```@example randomization
using SpatialEcology, CSV, DataFrames, Random
amphdata = CSV.read(joinpath(dirname(pathof(SpatialEcology)), "..", "data", "amph_Europe.csv"), DataFrame)
amph = Assemblage(amphdata[!, 4:end], amphdata[!, 1:3], sitecolumns = false)
rmg = matrixrandomizer(amph)
newcomm = rand(rmg)
```

`newcomm` is a new `Assemblage` with the same species, sites, occupancy and
richness as `amph`, but with all co-occurrences randomized:
```@example randomization
occupancy(newcomm) == occupancy(amph), richness(newcomm) == richness(amph)
```

`rand!` is faster when you need many draws, for example in a null model loop.
It randomizes the generator's own copy of the assemblage and returns that same
object, so each call overwrites the result of the previous one; `copy` a draw
to keep it:
```@example randomization
rand!(rmg) === rand!(rmg)
```

`matrixrandomizer` also takes a random number generator as its second argument,
and the `method` and `trades` keywords of RandomBooleanMatrices' `matrixrandomizer`
(the default method is `curveball`).

## API
```@docs
matrixrandomizer(::ComMatrix{Bool})
```
