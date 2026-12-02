# Working with SpatialEcology objects

```@contents
Pages = ["getters.md"]
```

Put texts here

## Species and site names

An `Assemblage` stores its species and site names once, in its community matrix.
`speciesnames` and `sitenames` return read-only views of them, and so are the
`name` column of the [`traits`](@ref) and the `sites` column of the
[`sitestats`](@ref), so every copy you see always agrees. Rename with
`speciesnames!` and `sitenames!`. Names are unique `String`s: the constructors
reject duplicate names, and a `name` or `sites` column that does not match the
community matrix.

```julia
speciesnames(asm)                       # read-only; copy(...) for a Vector{String}
speciesnames!(asm, "sp1" => "Abies alba")
traits(asm).name                        # shows the new name too
```

## Index

```@index
Pages = ["getters.md"]
```

## API

```@docs
nspecies
nsites
occupancy
richness
nrecords
sitenames
speciesnames
sitenames!
speciesnames!
coordinates
occurring
occupied
occurrences
```
