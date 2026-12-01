# Abst.jl — abstraction namespace (transcription of abst.*)
#
# The MATLAB abst.* operators define abstract "concept" objects that bundle a
# name with a set of properties and support inheritance / instantiation. This
# is a structural transcription of the core concept idea.

"""
    Concept

An abstract concept (abst.concept): a named bundle of properties, optionally
with a parent concept for inheritance.
"""
mutable struct Concept
    name::String
    properties::Dict{String, Any}
    parent::Union{Nothing, Concept}
    children::Vector{Concept}
    function Concept(name; properties = Dict{String, Any}(),
                     parent::Union{Nothing, Concept} = nothing)
        c = new(name, properties, parent, Concept[])
        parent !== nothing && push!(parent.children, c)
        return c
    end
end

"""Set a property on a concept (returns the concept for chaining)."""
function setprop!(c::Concept, key, value)
    c.properties[key] = value
    return c
end

"""Get a property from a concept, walking up the parent chain if absent."""
function getprop(c::Concept, key)
    if haskey(c.properties, key)
        return c.properties[key]
    end
    if c.parent !== nothing
        return getprop(c.parent, key)
    end
    throw(KeyError(key))
end

"""All property names visible from a concept (own + inherited)."""
function propnames(c::Concept)
    names = collect(keys(c.properties))
    c.parent !== nothing && append!(names, setdiff(propnames(c.parent), names))
    return names
end

"""Number of (direct) children of a concept."""
nchildren(c::Concept) = length(c.children)
