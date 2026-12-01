# ApiAbst.jl — `abst` module: MATLAB-compatible abstraction operators.
#
# The operator names match MATLAB MiningSuite (the `+abst` package,
# R2026a). MATLAB's `+abst` provides the `concept` class: a named
# bundle of properties with inheritance and score tracking.
#
# MATLAB counterparts implemented here:
#   abst.concept

"""
The `abst` namespace: abstract-structure operators (MATLAB `+abst`
package, R2026a).

Provides the `Concept` class: a named bundle of properties with parent /
child links and per-property score tracking (the building block of the
`mus` mode/scale concepts).

Operator: `concept` (build a concept from a name, a property dictionary and
an optional parent).
"""
module abst

using ..Miningsuite: Concept, setprop!, getprop, propnames, nchildren

# ===========================================================================
# abst.concept
# ===========================================================================

"""
    concept(name; properties=Dict(), parent=nothing)

Concept. MATLAB counterpart: `abst.concept`. `name` is the concept
name, `properties` its property dictionary and `parent` the parent
concept (for inheritance). Returns a `Concept` object with the
methods `setprop!` (set a property), `getprop` (get a property,
walking up the parent chain), `propnames` (the property names) and
`nchildren` (the number of child concepts).
"""
concept(name; properties = Dict{String, Any}(),
        parent::Union{Nothing, Concept} = nothing) =
    Concept(name; properties = properties, parent = parent)

end # module abst
