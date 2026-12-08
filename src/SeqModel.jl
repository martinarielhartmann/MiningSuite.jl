# SeqModel.jl — faithful transcription of the `seq` object model
# (seq.param / paramtype / paramgeneral / paraminter / paramval /
#  paramstruct / paramdesc / event / syntagm / Sequence).
#
# The MATLAB version is a handle-class hierarchy; here each class is a
# mutable struct with a common abstract supertype and the matching methods
# (implies / common / isequal / paraminter / getfield / setfield / general)
# are defined by multiple dispatch.

abstract type SeqParam end

"""Base parameter (seq.param): just a name."""
mutable struct Param <: SeqParam
    name::String
    function Param(name = "")
        return new(String(name))
    end
end

"""Parameter type (seq.paramtype): a named set of general/inter functions.
`ParamGeneral` and `ParamInter` are thin constructors that return a
`ParamType` carrying a `func` (Julia cannot subtype concrete structs)."""
mutable struct ParamType <: SeqParam
    name::String
    fields::Vector{Any}
    general::Vector{Any}   # derived-parameter functions
    inter::Vector{Any}     # inter-onset-interval functions
    func
    function ParamType(name = "", fields = Any[])
        return new(String(name), copy(Any[fields]), Any[], Any[], missing)
    end
end

"""A general (derived) parameter function (seq.paramgeneral)."""
function ParamGeneral(name, f)
    p = ParamType(name)
    p.func = f
    return p
end

"""An inter-onset-interval parameter function (seq.paraminter)."""
function ParamInter(name, f; fields = Any[])
    p = ParamType(name, fields)
    p.func = f
    return p
end

"""A concrete parameter value (seq.paramval)."""
mutable struct ParamVal <: SeqParam
    name::String
    type::Any      # ParamType
    value::Any
    inter::Any
    setgeneral::Any
    function ParamVal(pt, val)
        return new(String(pt.name), pt, val, missing, missing)
    end
end

"""A parameter structure (seq.paramstruct): an ordered set of param fields."""
mutable struct ParamStruct <: SeqParam
    name::String
    fields::Vector{Any}
    names::Vector{String}
    iscell::Bool
    validfield
    function ParamStruct(title = "", names = String[], iscell = false,
                         validfield = (i, options) -> true)
        return new(String(title), Any[], String.(names), Bool(iscell),
                   validfield)
    end
end

# ---------------------------------------------------------------------------
# emptiness helpers
# ---------------------------------------------------------------------------
isemptyval(v) = v === missing || (v isa AbstractVecOrMat && length(v) == 0) ||
                (v isa Dict && isempty(v)) || v === nothing ||
                (v isa AbstractArray && length(v) == 0)

"""`obj.value` treated as empty (MATLAB `isempty` on a value)."""
val_empty(v) = isemptyval(v)

# ---------------------------------------------------------------------------
# ParamType
# ---------------------------------------------------------------------------
"""`type2val`: an empty value of this type (seq.paramtype.type2val)."""
function type2val(t::ParamType)
    return missing
end

"""`common` on two paramtypes (seq.paramtype.common)."""
function common(t1::ParamType, t2::ParamType, options = nothing)
    return t1
end

"""`implies` on two paramtypes (seq.paramtype.implies)."""
function implies(t1::ParamType, t2::ParamType; nargout = 1)
    if isemptyval(t2) || t2 isa ParamType ||
       (val_empty(getfield_val(t2, :value)) && val_empty(getfield_val(t2, :inter)) &&
        isempty(getfield_val(t2, :general)))
        return (true, t2)
    end
    return (false, missing)
end
implies_fast(t1::ParamType, t2::ParamType) =
    isemptyval(t2) || t2 isa ParamType ||
    (val_empty(getfield_val(t2, :value)) && val_empty(getfield_val(t2, :inter)) &&
     isempty(getfield_val(t2, :general)))
isdefined(t::ParamType) = false
isvaldefined(t::ParamType) = false
isinterdefined(t::ParamType) = false
display_param(t::ParamType; newline = false) = ""

# helper to read .value/.inter/.general off any param-ish object
function getfield_val(o, f)
    if o isa Dict
        return get(o, f, missing)
    end
    return Base.isdefined(o, f) ? Base.getfield(o, f) : missing
end

# ---------------------------------------------------------------------------
# ParamGeneral / ParamInter
# ---------------------------------------------------------------------------
# (behaviour is the same as ParamType for the score path)

# ---------------------------------------------------------------------------
# ParamVal
# ---------------------------------------------------------------------------
"""`general` (dependent): the derived general values (seq.paramval.get.general)."""
function general(pv::ParamVal)
    if !isemptyval(pv.setgeneral)
        return pv.setgeneral
    end
    g = pv.type.general
    if isempty(g) || val_empty(pv.value)
        return []
    end
    out = [ParamVal(g[1], g[1].func(pv.value))]
    for i = 2:length(g)
        push!(out, ParamVal(g[i], g[i].func(pv.value)))
    end
    return out
end

"""`nogeneral` (seq.paramval.nogeneral)."""
nogeneral(pv::ParamVal) =
    isemptyval(pv.setgeneral) && (isempty(pv.type.general) || val_empty(pv.value))

"""`paraminter`: combine two paramvals, computing the inter (seq.paramval.paraminter)."""
function paraminter(p1::ParamVal, p2::ParamVal)
    # MATLAB value-class semantics: `obj = obj2` copies, so the events' own
    # parameters are never mutated.
    obj = param_copy(p2)
    if !isempty(p1.type.inter)
        # MATLAB stores a single `seq.paraminter` in `type.inter`; the port
        # keeps (possibly several) inter functions in a vector, so use the
        # first one (its `func` and its `general` derived parameters).
        it = p1.type.inter
        it = it isa AbstractVector ? it[1] : it
        func = Base.isdefined(it, :func) ? it.func : missing
        general_ = Base.isdefined(it, :general) ? it.general : missing
        if isemptyval(func)
            error("paraminter: no inter function for type '", p1.type.name, "'")
        end
        obj.inter = ParamVal(ParamType("inter"), func(p2.value, p1.value))
        obj.inter.type.general = general_
    end
    return obj
end

"""`common`: the common part of two paramvals (seq.paramval.common)."""
function common(p1::ParamVal, p2::ParamVal, options = nothing)
    if isemptyval(p2)
        return param_copy(p2)
    end
    if val_empty(p1.value) || val_empty(p2.value)
        val = missing
    elseif p1.value isa Dict
        val = Dict()
        for (k, v) in p1.value
            if k == "bar"
                val[k] = missing
                continue
            end
            v2 = get(p2.value, k, missing)
            if isequal(v, v2)
                val[k] = v
            elseif k == "letter"
                val = missing
                break
            elseif k == "number"
                val = missing
                break
            else
                val[k] = missing
            end
        end
    else
        if p1.value isa Number
            test = abs(p1.value - p2.value) < 0.02
        else
            test = isequal(p1.value, p2.value)
        end
        val = test ? p1.value : missing
    end
    obj = ParamVal(p1.type, val)

    # inter (MATLAB reuses the `val` variable for the inter common)
    if p1.inter isa Dict
        val = Dict()
        for (k, v) in p1.inter
            val[k] = isequal(v, v) ? v : missing
        end
    elseif p1.inter isa ParamVal
        val = common(p1.inter, p2.inter)
    elseif isequal(p1.inter, p2.inter)
        val = p1.inter
    else
        val = missing
    end
    obj.inter = val

    # setgeneral (MATLAB: `if 1` — always computed)
    if nogeneral(p2)
        obj.setgeneral = missing
    else
        g1 = general(p1)
        g2 = general(p2)
        obj.setgeneral = copy(g1)
        for i = 1:length(g1)
            if g1[i] isa ParamVal
                obj.setgeneral[i] = common(g1[i], g2[i])
            end
        end
    end
    return obj
end

# MATLAB paramval.common: `if isempty(obj2) obj = obj2; return` — an empty
# second argument is returned as-is (missing in the port).
common(p1::ParamVal, p2::Missing) = p2

"""`implies`: does paramval obj1 imply obj2? (seq.paramval.implies)."""
function implies(p1::ParamVal, p2::ParamVal; nargout = 1)
    # MATLAB value-class semantics: `param = obj2` copies, so the caller's
    # parameter is never mutated (the `nargout=2` result is a fresh object).
    param = param_copy(p2)
    if p2 isa ParamType || isemptyval(p2)
        return nargout < 2 ? true : (true, param)
    end
    if val_empty(p2.value)
        test = true
    elseif isemptyval(p1) || val_empty(p1.value)
        test = false
        param.value = missing
    elseif p1.value isa Dict
        # MATLAB: `param = obj2` is a deep copy and cleared fields are
        # written into the copy (`param.value.(f) = []`). The port's
        # `param_copy` is shallow (it shares p2's dict), and a dict with a
        # concrete value type (e.g. Dict{String,Float64}) cannot hold
        # `missing` — so work on a fresh copy that can.
        val = Dict{Any,Any}(param.value)
        test = true
        for (k, v) in p1.value
            v2 = get(p2.value, k, missing)
            if !val_empty(v2) && (val_empty(v) ||
               (!(_isinf(v2) && sign(v) == sign(v2)) && v != v2))
                test = false
                val[k] = missing
            end
        end
        if p1.name == "dia" && val_empty(get(val, "letter", missing))
            val["accident"] = missing
            val["octave"] = missing
        end
        param.value = val
    else
        if p1.value isa Number
            test = abs(p1.value - p2.value) < 0.02
        else
            test = isequal(p1.value, p2.value)
        end
        if !test
            param.value = missing
        end
    end
    if isemptyval(p1) || isempty(general(p1))
        param.setgeneral = missing
        if !isempty(general(p2))
            test = false
        end
    else
        g1 = general(p1)
        g2 = general(p2)
        param.setgeneral = similar(g2, length(g2))
        for i = 1:length(g2)
            ti, param.setgeneral[i] = implies(g1[i], g2[i]; nargout = 2)
            test = test && ti
        end
    end
    if isemptyval(p1) || isempty(_inter(p1))
        param.inter = missing
        if !isempty(_inter(p2))
            test = false
        end
    else
        i1 = _inter(p1)
        i2 = _inter(p2)
        param.inter = similar(i2, length(i2))
        for i = 1:length(i2)
            ti, param.inter[i] = implies(i1[i], i2[i]; nargout = 2)
            test = test && ti
        end
    end
    return nargout < 2 ? test : (test, param)
end

_isinf(x) = x isa Number && isinf(x)
_inter(pv::ParamVal) = pv.inter isa AbstractVecOrMat ? pv.inter :
                       (isemptyval(pv.inter) ? [] : [pv.inter])

# MATLAB paramval.implies_fast: `if isa(obj2,'seq.paramtype') || isempty(obj2)
# test = true; return` — a type-only or empty second argument is implied.
implies_fast(p1::ParamVal, p2::ParamType) = true
implies_fast(p1::ParamVal, p2::Missing) = true

"""`implies_fast` (seq.paramval.implies_fast)."""
function implies_fast(p1::ParamVal, p2::ParamVal)
    if isemptyval(p2)
        return true
    end
    if (isemptyval(p1) || isempty(_inter(p1))) && !isempty(_inter(p2))
        return false
    end
    if val_empty(p2.value)
        return true
    end
    if isemptyval(p1) || val_empty(p1.value)
        return false
    end
    if p1.value isa Dict
        for (k, v) in p1.value
            v2 = get(p2.value, k, missing)
            if !val_empty(v2) && (val_empty(v) ||
               (!(_isinf(v2) && sign(v) == sign(v2)) && v != v2))
                return false
            end
        end
    else
        if p1.value isa Number
            test = abs(p1.value - p2.value) < 0.02
        else
            test = isequal(p1.value, p2.value)
        end
        if !test
            return false
        end
    end
    g1 = general(p1)
    g2 = general(p2)
    for i = 1:length(g2)
        if isempty(g1)
            return false
        end
        implies_fast(g1[i], g2[i]) || return false
    end
    i1 = _inter(p1)
    i2 = _inter(p2)
    for i = 1:length(i2)
        implies_fast(i1[i], i2[i]) || return false
    end
    return true
end

"""`isequal` on two paramvals (seq.paramval.isequal)."""
function isequal_pv(p1::ParamVal, p2::ParamVal)
    if p1 isa ParamType || p2 isa ParamType
        return (p1 isa ParamType) && (p2 isa ParamType)
    end
    if isemptyval(p1)
        return isemptyval(p2) || val_empty(getfield_val(p2, :value))
    end
    if isemptyval(p2)
        return isemptyval(p1) || val_empty(getfield_val(p1, :value))
    end
    if val_empty(p1.value) || val_empty(p2.value)
        test = _all_empty(p1.value) && _all_empty(p2.value)
        if !test
            return false
        end
        if nogeneral(p1)
            for g in general(p2)
                if !val_empty(g.value)
                    return false
                end
            end
        elseif nogeneral(p2)
            for g in general(p1)
                if !val_empty(g.value)
                    return false
                end
            end
        else
            g1 = general(p1); g2 = general(p2)
            for i = 1:length(g1)
                isequal_pv(g1[i], g2[i]) || return false
            end
        end
        test = true
    elseif p1.value isa Dict
        test = true
        for (k, v) in p1.value
            v2 = get(p2.value, k, missing)
            if val_empty(v2)
                test = val_empty(v)
            elseif _isinf(v2)
                test = _isinf(v)
            else
                test = isequal(v, v2)
            end
            if !test
                return false
            end
        end
    elseif p1.value isa Number
        test = abs(p1.value - p2.value) < 0.02
    else
        test = isequal(p1.value, p2.value)
    end
    if !test
        return false
    end
    i1 = _inter(p1); i2 = _inter(p2)
    if isempty(i1) || isempty(i2)
        return isempty(i1) && isempty(i2)
    end
    for i = 1:length(i2)
        isequal_pv(i1[i], i2[i]) || return false
    end
    return true
end
_all_empty(v) = val_empty(v) || (v isa Dict && all(val_empty.(values(v))))

"""`isdefined` (seq.paramval.isdefined)."""
function isdefined(pv::ParamVal)
    if !val_empty(pv.value)
        if pv.value isa Dict
            if haskey(pv.value, "number")
                return !val_empty(pv.value["number"])
            elseif haskey(pv.value, "letter")
                return !val_empty(pv.value["letter"])
            elseif haskey(pv.value, "inbar")
                return !val_empty(pv.value["inbar"])
            else
                return true
            end
        else
            return pv.name != "channel"
        end
    elseif isempty(_inter(pv))
        return any(isdefined, general(pv))
    else
        # MATLAB: `obj.inter.isdefined` — the inter is a single paramval
        # (the first element of the port's inter list)
        return isdefined(_inter(pv)[1])
    end
end
isvaldefined(pv::ParamVal) = !val_empty(pv.value)
isinterdefined(pv::ParamVal) =
    isempty(_inter(pv)) ? false : isdefined(_inter(pv)[1])

# ---------------------------------------------------------------------------
# ParamStruct
# ---------------------------------------------------------------------------
"""`type2val` (seq.paramstruct.type2val)."""
function type2val(ps::ParamStruct)
    ps2 = ParamStruct(ps.name, ps.names, ps.iscell, ps.validfield)
    if ps.iscell
        for f in ps.fields
            if f isa Number
                push!(ps2.fields, missing)
            elseif f isa Dict
                push!(ps2.fields, Dict())
            else
                push!(ps2.fields, type2val(f))
            end
        end
    else
        push!(ps2.fields, ParamVal(ps.fields[1], 0))
    end
    return ps2
end

"""`getfield` by name (seq.paramstruct.getfield)."""
function getfield(ps::ParamStruct, name; sub = missing)
    idx = findfirst(n -> n == name, ps.names)
    if idx === nothing
        return missing
    end
    y = ps.fields[idx]
    if !isemptyval(sub)
        return getfield(y, sub)
    end
    return y
end

# NOTE: the `getfield` definition above *shadows* the Core builtin inside
# this module (you cannot add methods to a builtin). These fallbacks route
# any other `getfield(obj, name)` call to Base so struct field access keeps
# working on non-ParamStruct objects.
getfield(o, name) = Base.getfield(o, name)

"""`getfield(o, name, default)`: `default` when the field is absent (or the
key missing for dicts)."""
function getfield(o, name, default)
    if o isa Dict
        return get(o, name, default)
    end
    return Base.isdefined(o, name) ? Base.getfield(o, name) : default
end

"""`setfield` by name (seq.paramstruct.setfield)."""
function setfield!(ps::ParamStruct, name, val)
    idx = findfirst(n -> n == name, ps.names)
    if idx === nothing
        return ps
    end
    if idx <= length(ps.fields)
        ps.fields[idx] = val
    else
        push!(ps.fields, val)
    end
    return ps
end

"""`paraminter` on two paramstructs (seq.paramstruct.paraminter)."""
function paraminter(p1::ParamStruct, p2::ParamStruct)
    # MATLAB value-class semantics: `obj = obj1` copies; non-paramval fields
    # are copies of `obj2`'s fields, paramval fields are `paraminter` copies.
    obj = param_copy(p1)
    f = similar(p2.fields, length(p1.fields))
    for i = 1:length(p1.fields)
        if !(p1.fields[i] isa ParamVal) || !(p2.fields[i] isa ParamVal)
            f[i] = param_copy(p2.fields[i])
        else
            f[i] = paraminter(p1.fields[i], p2.fields[i])
        end
    end
    obj.fields = f
    return obj
end

"""`common` on two paramstructs (seq.paramstruct.common)."""
function common(p1::ParamStruct, p2::ParamStruct, options = nothing)
    # MATLAB value-class semantics: `obj = obj1` copies, so the caller's
    # parameter is never mutated.
    obj = param_copy(p1)
    f = copy(p1.fields)
    for i = 1:length(p1.fields)
        if !p1.validfield(i, options)
            f[i] = missing
            continue
        end
        a = p1.fields[i]; b = p2.fields[i]
        if isemptyval(a) && isemptyval(b)
            f[i] = missing
        elseif isemptyval(a)
            f[i] = b
        elseif isemptyval(b)
            f[i] = a
        elseif a isa ParamVal && b isa ParamVal
            f[i] = common(a, b, options)
        else
            f[i] = b
        end
    end
    obj.fields = f
    return obj
end

"""`implies` on two paramstructs (seq.paramstruct.implies)."""
function implies(ps1::ParamStruct, ps2::ParamStruct; nargout = 1)
    # MATLAB value-class semantics: `param = obj2` copies.
    param = param_copy(ps2)
    if isemptyval(ps2) || ps2 isa ParamType
        return nargout < 2 ? true : (true, param)
    end
    test = true
    pfields = similar(ps2.fields, length(ps1.fields))
    for i = 1:length(ps1.fields)
        a = ps1.fields[i]; b = ps2.fields[i]
        ti, pfields[i] = implies(a, b; nargout = 2)
        test = test && ti
    end
    param.fields = pfields
    return nargout < 2 ? test : (test, param)
end

"""`tabulize` (seq.paramstruct / paramval.tabulize): flatten to a value vector."""
function tabulize(ps::ParamStruct)
    out = Float64[]
    for f in ps.fields
        if f isa ParamVal
            out = tabulize(f, out)
        end
    end
    return out
end
function tabulize(pv::ParamVal, tab)
    if pv.value isa Dict
        for (k, v) in pv.value
            push!(tab, v isa Number ? Float64(v) : NaN)
        end
    elseif val_empty(pv.value)
        push!(tab, NaN)
    else
        push!(tab, pv.value isa Number ? Float64(pv.value) : NaN)
    end
    if !isemptyval(pv.inter) && pv.inter isa ParamVal
        tab = tabulize(pv.inter, tab)
    end
    return tab
end
tabulize(pv::ParamVal) = tabulize(pv, Float64[])

# ---------------------------------------------------------------------------
# Event (seq.event): a node in the event linked structure
# ---------------------------------------------------------------------------
"""
SeqEvent — an event of a [`Sequence`](@ref): a node in the linked event
structure.

MATLAB counterpart: `seq.event`. An event stores its `parameter`
(`ParamVal`), its position in the chain (`previous` / `next`), the
`suffix` chains that extend it (used by the pattern miner), and the
analysis flags set while scoring (`isprefix`, `issuffix`, `from`, `to`,
`constructs`, `property`, `passing`, `ornament`, `closing`).
"""
mutable struct SeqEvent
    sequence
    address
    parameter
    previous
    next
    suffix
    extends
    extension
    isprefix
    issuffix
    from
    to
    constructs
    property
    passing
    ornament
    closing
    occurrences
    processed
    function SeqEvent(sequence = missing, parameter = missing,
                      prev = missing, suffix = missing)
        o = new(sequence, missing, parameter,
                prev, missing, suffix,
                missing, Vector{Any}(), missing, Vector{Any}(),
                missing, missing, missing, missing, missing,
                0, 0, missing, missing)
        if !isemptyval(prev)
            connect(prev, o)
        end
        if !isemptyval(sequence)
            integrate!(sequence, o)
        end
        return o
    end
end

"""`connect` (seq.event.connect)."""
function connect(prev, nxt)
    prev.next = nxt
    return prev
end

"""`extend` (seq.event.extend)."""
function extend(prefix, suffix, param)
    obj = SeqEvent(prefix.sequence, param, missing, suffix)
    return extension_routine(obj, prefix, suffix)
end

# MATLAB event-link fields (`previous` / `next` / `extension` / `issuffix`)
# hold either a single event or an array of them (empty when unset); these
# helpers normalize for iteration / append.
function _each_event(v)
    v isa AbstractVector ? v : (isemptyval(v) ? Any[] : Any[v])
end
function _append_event(v, e)
    out = _each_event(v)
    push!(out, e)
    return out
end

"""`extension_routine` (seq.event.extension_routine)."""
function extension_routine(obj, prefix, suffix)
    obj.extends = prefix
    prefix.extension = _append_event(prefix.extension, obj)
    suffix.issuffix = _append_event(suffix.issuffix, obj)
    obj.previous = prefix.previous
    obj.next = suffix.next
    for p in _each_event(prefix.previous)
        p.next = _append_event(p.next, obj)
    end
    for n in _each_event(suffix.next)
        n.previous = _append_event(n.previous, obj)
    end
    return obj
end

"""`extent` (seq.event.extent)."""
function extent(obj, idx)
    if obj.suffix isa SeqEvent
        l = obj.suffix
    else
        l = obj
    end
    if !isemptyval(obj.isprefix)
        l = [l, extent(obj.isprefix[idx], 1)]
    end
    return l
end

"""`findstartmetanote` (seq.event.findstartmetanote)."""
function findstartmetanote(note)
    ends = []
    for start in note.issuffix
        st = start
        if isemptyval(st.property) && !isemptyval(st.extends)
            while !isemptyval(st.extends)
                while !isemptyval(st.extends)
                    st = st.extends
                end
                while !isemptyval(st.suffix)
                    st = st.suffix
                end
            end
            st = [st, findstartmetanote(st)]
            if isempty(ends)
                ends = st
            else
                ends = [ends; st]
            end
        end
    end
    return ends
end

# ---------------------------------------------------------------------------
# Syntagm (seq.syntagm): a from->to link with a derived parameter
# ---------------------------------------------------------------------------
"""
SeqSyntagm — a link from one event to another, with a derived parameter.

MATLAB counterpart: `seq.syntagm`. A syntagm records a relationship between
the `from` and `to` events (e.g. an interval or a transition); `weight` and
descriptor fields (`descript`) carry the value computed by the linking
rule, and `passing` / `processed` flag the events already visited by the
traversal algorithms.
"""
mutable struct SeqSyntagm
    from
    to
    weight
    descript
    passing
    processed
    function SeqSyntagm(from, to)
        o = new(from, to, missing, missing, missing, missing)
        if !isemptyval(from) && !(from isa SeqSyntagm)
            from.from = [from.from, o]
        end
        to.to = [to.to, o]
        return o
    end
end

"""`parameter` (dependent) on a syntagm (seq.syntagm.get.parameter)."""
function syntagm_parameter(s::SeqSyntagm)
    if isemptyval(s.from.parameter) || !(s.from.parameter isa SeqParam)
        return s.to.parameter
    else
        return paraminter(s.from.parameter, s.to.parameter)
    end
end

# ---------------------------------------------------------------------------
# Sequence (seq.Sequence): an ordered collection of events
# ---------------------------------------------------------------------------
"""
    SeqSequence(content = Any[], name = "Sequence"; date = missing, ver = missing)

An event-based sequence (the `seq.Sequence` object from MATLAB): an ordered
collection of `SeqEvent`s plus the design/parameter model that governs them.
Each entry of `content` is a `SeqEvent` (onset + parameters). Use
[`sequence`](@ref) to build one, and [`plot_sequence`](@ref) to display it.
"""
mutable struct SeqSequence
    content::Vector{Any}
    design
    name::String
    date
    ver
    celllayers
    files
    concept
    scale
    function SeqSequence(content = Any[], name = "Sequence",
                         date = missing, ver = missing)
        c = content isa AbstractVector ? Any[content...] : Any[content]
        return new(c, missing, String(name), date, ver,
                   missing, missing, missing, missing)
    end
end

"""`integrate` (seq.Sequence.integrate): append an event to the content."""
function integrate!(seq, ev)
    if seq.files isa Vector && !isemptyval(seq.files)
        if isempty(seq.content)
            push!(seq.content, Any[ev])
        else
            push!(seq.content[end], ev)
        end
    else
        push!(seq.content, ev)
    end
    return seq
end
