# SeqParam.jl — the seq.paramdesc class (a parameter description)

"""
    ParamDesc

A parameter description (the `seq.paramdesc` class): a [`ParamType`](@ref)
plus a (numeric) `value` and a list of general (derived) parameter values
`general`. Created from a parameter type (and optional general values)
with the `seq_paramdesc` / `ParamDesc` constructors.
"""
mutable struct ParamDesc <: SeqParam
    name::String
    type::Any
    value::Any
    general::Vector{Any}
    function ParamDesc(type, genval = Any[])
        nm = type isa SeqParam ? type.name : String(type)
        return new(nm, type, NaN, Any[genval...])
    end
end

"""
    seq_paramdesc(type, genval=Any[]) -> ParamDesc

`seq.paramdesc` — create a parameter description from a parameter type (and
optional general values).
"""
seq_paramdesc(type, genval = Any[]) = ParamDesc(type, genval)

"""`display` of a paramdesc (shows the general values)."""
function display_param(p::ParamDesc; newline = false)
    return join(string.(p.general), " ")
end
