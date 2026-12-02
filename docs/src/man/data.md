# Getting and setting data

```@contents
Pages = ["data.md"]
```

Put texts here

The species traits and the site statistics are DataFrames with one row per species
and per site, in the order of `speciesnames` and `sitenames`. Their first columns,
`name` and `sites`, show those names and are read-only (see
[Species and site names](@ref)). Because the rows must stay in that order,
sorting, filtering, adding or deleting rows of the tables in place throws;
`sort(traits(asm), col)` returns a sorted copy. Add columns with `addtraits!` and
`addsitestats!`, which join a table by name or add a vector.

## Index

```@index
Pages = ["data.md"]
```

## API
```@docs
traits
sitestats
sitestatnames
traitnames
commatrix
@with
@traits
@sitestats
addtraits!
addsitestats!
sitetotals
speciestotals
getspecies
getsite
```