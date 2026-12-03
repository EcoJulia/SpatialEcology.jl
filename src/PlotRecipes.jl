using RecipesBase

RecipesBase.@recipe function f(var::Symbol, asm::SEAssemblage)
    replace(asm.site.sitestats[!,var], missing => NaN), getcoords(places(asm))
end

RecipesBase.@recipe function f(var::AbstractVector{<:Union{Number, Missing}}, asm::SEAssemblage)
    replace(var, missing => NaN), getcoords(places(asm))
end

# A ComMatrix (or a view of one) is drawn the way Plots' `spy` draws a sparse
# matrix: one dot per nonzero entry, species as rows from the top and sites as
# columns. Plots' own :spy series is out of reach from a RecipesBase recipe:
# RecipesPipeline wraps a returned matrix in a `Surface` only for series types
# registered with `is_surface`, and Plots does not register :spy, so the series
# becomes a contour. This builds the same scatter instead. Unlike `spy`, the axes span
# the whole matrix, so empty species and sites at the edges stay in view, and
# the attributes are defaults that the caller can override.
RecipesBase.@recipe function f(com::AbstractComMatrix)
    rows, cols, vals = findnz(sparse(occurrences(com)))
    nsp, nsi = size(com)
    seriestype := :scatter
    yflip --> true
    aspect_ratio --> 1
    xlims --> (0.5, nsi + 0.5)
    ylims --> (0.5, nsp + 0.5)
    xguide --> "sites"
    yguide --> "species"
    markershape --> :circle
    markersize --> 1
    markerstrokewidth --> 0
    grid --> false
    label --> ""
    # presence data, or abundances that are all equal, are drawn in one colour;
    # other abundances are coloured by value
    if allequal(vals)
        seriescolor --> :black
    else
        marker_z --> vals
    end
    cols, rows
end

# The sites themselves: the cells of grid and raster sites filled in one colour,
# or point sites as a scatter. A view of grid sites keeps the parent grid's
# extent, as a view of an assemblage does.
RecipesBase.@recipe function f(l::SELocations{<:SEGrid})
    seriescolor --> :grey
    colorbar --> false
    legend --> false
    fill(1.0, nsites(l)), getcoords(l)
end

# EcoBase's recipe for points colours them by value, which would override the
# single colour, so point sites are drawn here
RecipesBase.@recipe function f(l::SELocations{<:SEPoints})
    seriestype := :scatter
    seriescolor --> :grey
    aspect_ratio --> :equal
    grid --> false
    legend --> false
    cd = coordinates(getcoords(l), EcoBase.XThenY())
    cd[:, 1], cd[:, 2]
end

# Values on the sites: a sitestats column, or a vector with one value per site
RecipesBase.@recipe function f(var::Symbol, l::SELocations)
    replace(l.sitestats[!, var], missing => NaN), getcoords(l)
end

RecipesBase.@recipe function f(var::AbstractVector{<:Union{Number, Missing}}, l::SELocations)
    length(var) == nsites(l) || throw(DimensionMismatch("$(length(var)) values for $(nsites(l)) sites"))
    replace(var, missing => NaN), getcoords(l)
end
