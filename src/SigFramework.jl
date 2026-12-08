# SigFramework.jl — transcription of the MiningSuite `sig` object model
# (sig.unit, sig.subunit, sig.axis, sig.position, sig.defaults, sig.options,
#  sig.operate, sig.data and its methods, sig.sync, and the remaining
#  sig.Signal methods: channel, selectfile, saveclass).
#
# The MATLAB framework is a handle-class system; this transcription keeps the
# same *shape* of the API in idiomatic Julia:
#
#   * the small value classes (unit / subunit / axis / position) are plain
#     structs with their methods as functions (`unit_generate`, …);
#   * `sig.defaults` is a process-wide singleton with get/set accessors;
#   * `sig_options` parses MATLAB `'key', value` argument lists into a
#     `Dict{Symbol, Any}` of option values;
#   * `sig_operate` is the operator dispatcher: it parses the options, runs
#     the `init` routine, and either builds a lazy `Design` or executes
#     `main`/`after` immediately on a `Signal`;
#   * `sig.data` is the `SigData` container: a `content` array plus a list
#     of dimension *names* (`dims`), with the dimension-addressing methods
#     (whichdim / size / extract / concat / sum / … / apply / median).

# ---------------------------------------------------------------------------
# sig.unit — a unit of measurement with an origin, a rate, and (optionally)
#            custom generator/finder functions
# ---------------------------------------------------------------------------

"""
    SigUnit

A unit of measurement (the `sig.unit` class): a `name`, an `origin` offset,
a `rate` (value per index step) and optional custom `generator` / `finder`
functions. With the defaults, index `i` maps to `(i - 1 + origin) * rate`
and the inverse maps a value `x` to `round(x / rate) - origin + 1`.
"""
struct SigUnit
    name::String
    origin::Any
    rate::Any
    generator
    finder
    function SigUnit(name, origin = 0, rate = 0; generator = nothing,
                     finder = nothing)
        gen = isnothing(generator) ? _unit_defaultval : generator
        fnd = isnothing(finder) ? _unit_defaultfind : finder
        return new(String(name), origin, rate, gen, fnd)
    end
end

"""`sig.unit` — build a [`SigUnit`](@ref): `sig_unit(name, origin, rate)`."""
sig_unit(name, origin = 0, rate = 0; generator = nothing, finder = nothing) =
    SigUnit(name, origin, rate; generator = generator, finder = finder)

"""Default unit generator: `(index - 1 + origin) * rate` (per-segment)."""
function _unit_defaultval(u::SigUnit, index, segment = 1)
    rate = u.rate isa AbstractVector ? u.rate[segment] : u.rate
    origin = u.origin isa AbstractVector ? u.origin[segment] : u.origin
    return (index .- 1 .+ origin) .* rate
end

"""Default unit finder: `round(x / rate) - origin + 1`."""
function _unit_defaultfind(u::SigUnit, x)
    return round.(x ./ u.rate) .- u.origin .+ 1
end

"""
    unit_generate(u, index; segment=1) -> values

Generate the axis values from indices (sig.unit.generate).
"""
function unit_generate(u::SigUnit, index; segment = 1)
    try
        return u.generator(u, index, segment)
    catch e
        if e isa MethodError
            return u.generator(u, index)
        end
        rethrow()
    end
end

"""
    unit_find(u, x) -> indices

Find the index of a value (sig.unit.finder).
"""
unit_find(u::SigUnit, x) = u.finder(u, x)

# ---------------------------------------------------------------------------
# sig.subunit — a secondary conversion applied to a named dimension
# ---------------------------------------------------------------------------

"""
    SigSubunit

A subunit (the `sig.subunit` class): a `converter` applied to the values of
the dimension `dimname` whenever that dimension is expressed in the unit
`unitname`; `parameter` is passed to the converter when it is not `NaN`.
"""
struct SigSubunit
    dimname::String
    unitname::String
    converter
    parameter::Float64
    function SigSubunit(dimname, unitname, converter; parameter = NaN)
        return new(String(dimname), String(unitname), converter, Float64(parameter))
    end
end

"""`sig.subunit` — build a [`SigSubunit`](@ref)."""
sig_subunit(dimname, unitname, converter; parameter = NaN) =
    SigSubunit(dimname, unitname, converter; parameter = parameter)

"""Apply the subunit conversion to values (`x` in the subunit unit)."""
function subunit_convert(s::SigSubunit, x)
    if isnan(s.parameter)
        return s.converter(x)
    end
    return s.converter(x, s.parameter)
end

# ---------------------------------------------------------------------------
# sig.axis — an axis: a start position plus a unit (and optional subunit)
# ---------------------------------------------------------------------------

"""
    SigAxis

An axis (the `sig.axis` class): a `name`, a `start` value and a `unit`
(generating values from indices); optionally a `subunit` conversion applied
when the axis name matches the subunit dimension.
"""
struct SigAxis
    name::String
    start::Any
    unit::SigUnit
    subunit::Union{SigSubunit,Nothing}
    function SigAxis(name, start; unit = nothing, subunit = nothing)
        u = isnothing(unit) ? SigUnit("", 0, 1) : unit
        return new(String(name), start, u, subunit)
    end
end

"""`sig.axis` — build a [`SigAxis`](@ref)."""
sig_axis(name, start; unit = nothing, subunit = nothing) =
    SigAxis(name, start; unit = unit, subunit = subunit)

"""
    axis_index(a, sd, sd2=0, segment=1) -> Vector{Float64}

Index of an axis (sig.axis.index): the start position (selected by
`segment` when it is a vector) shifted by the sample offset `sd` (an
integer, or a start with step `sd2` giving `sd:sd2`).
"""
function axis_index(a::SigAxis, sd, sd2 = 0, segment = 1)
    x = a.start
    if x isa AbstractVector && length(x) > 1
        x = x[segment]
    end
    if sd2 != 0 && !(sd isa AbstractVector && length(sd) > 1)
        sd = sd:sd2
    end
    return x .+ (sd isa Number ? [sd] : Float64.(sd)) .- 1
end

"""
    axis_data(a, sd, sd2=0, segment=1) -> Vector{Float64}

Data of an axis (sig.axis.data): the unit-generated values at the axis
indices, converted by the subunit when it applies to this axis.
"""
function axis_data(a::SigAxis, sd, sd2 = 0, segment = 1)
    x = unit_generate(a.unit, axis_index(a, sd, sd2, segment); segment = segment)
    if !isnothing(a.subunit) && a.name == a.subunit.dimname
        x = subunit_convert(a.subunit, x)
    end
    return x
end

"""
    axis_find(a, param; unit="") -> Vector{Int}

Find the index of a value on an axis (sig.axis.find). `param` is a
`(value=..., unit=...)` pair; a value in the subunit unit is converted back
first. The returned index is relative to the axis start
(`index = unit.finder(value) - start + 1`).
"""
function axis_find(a::SigAxis, param; unit = "")
    v = get(param, :value, param)
    v = v isa AbstractVecOrMat ? vec(v) : Any[v]
    if !isnothing(a.subunit) && unit != "" && unit == a.subunit.unitname
        v = subunit_convert(a.subunit, v)
        v = reverse(Float64.(v))
    end
    idx = unit_find(a.unit, Float64.(v))
    st = a.start isa AbstractVector ? a.start[1] : a.start
    return Int.(idx .- st .+ 1)
end

# ---------------------------------------------------------------------------
# sig.position — a position in a signal
# ---------------------------------------------------------------------------

"""A position (the `sig.position` class): just an index."""
struct SigPosition
    index::Int
end

"""`sig.position` — build a [`SigPosition`](@ref)."""
sig_position(index) = SigPosition(Int(index))

# ---------------------------------------------------------------------------
# sig.defaults — process-wide default values for the signal classes
# ---------------------------------------------------------------------------

"""
    SigDefaults

The `sig.defaults` singleton: default option values for the signal classes
(`signal`: `Mix` / `Center`; `Sequence`: `Mix`).
"""
mutable struct SigDefaults
    signal::Dict{String, Any}
    Sequence::Dict{String, Any}
    function SigDefaults()
        return new(Dict("Mix" => 0, "Center" => 0), Dict("Mix" => 0))
    end
end

const _sig_defaults = Ref{SigDefaults}(SigDefaults())

"""Return the `sig.defaults` singleton."""
sig_defaults() = _sig_defaults[]

"""
    defaults_get(class, field=nothing)

Get a default value (sig.defaults.get): `defaults_get("signal")` returns the
whole class struct; `defaults_get("signal", "Mix")` the field.
"""
function defaults_get(class, field = nothing)
    d = getproperty(sig_defaults(), Symbol(class))
    if field === nothing
        return copy(d)
    end
    return d[String(field)]
end

"""
    defaults_set!(class, field, value)

Set a default value (sig.defaults.set).
"""
function defaults_set!(class, field, value)
    d = getproperty(sig_defaults(), Symbol(class))
    d[String(field)] = value
    return copy(d)
end

"""Reset the defaults to their initial values."""
function defaults_reset!()
    _sig_defaults[] = SigDefaults()
    return _sig_defaults[]
end

# ---------------------------------------------------------------------------
# sig_options — parse a MATLAB `'key', value` argument list
# ---------------------------------------------------------------------------

"""
    sig_options(specif, args, name) -> (options, extract)

Parse a MATLAB-style `'key', value` argument list (the `sig.options`
routine). `specif` is a `Dict{Symbol, Dict{Symbol, Any}}` mapping an option
field to its specification:

  * `:key`       — the string key (or a vector of alternative keys);
  * `:type`      — "String", "Boolean", "Numeric" or "Unit";
  * `:default`   — the default value (also the value when the key is
                   given without an argument);
  * `:keydefault`— the value used when the key is given without an argument
                   (falls back to `:default`);
  * `:choice`    — allowed values for a "String" option;
  * `:unit`      — the allowed unit names for a "Unit" option
                   (`["second", "sample"]`, …);
  * `:defaultunit`— the unit used when none is given;
  * `:opposite`  — the opposite option (a "Unit" value on the second unit
                   name inverts the value and sets the opposite option);
  * `:number`    — 2 for options that take two values;
  * `:position`  — a positional argument (matched by position in `args`).

A field without a `:key` may have a `:choice` list (the key is then one of
the choices) or a `:position` (matched by argument position). `args` is the
full operator argument list: `args[1]` is the input (signal / file name)
and is not parsed, options start at `args[2]` (exactly as in MATLAB's
`sig.options`, where the loop starts at `i = 2`). A "Unit" value given with
the *second* unit name and an `:opposite` is inverted (`1 / value`) and
stored in the opposite option (e.g. `"Max" 100 "Hz"` sets `min =
(0.01, "s")`). Returns the option values as a `Dict{Symbol, Any}` (a "Unit"
option is a `(value=…, unit=…)` named tuple) and the value of the special
`:extract` option (empty when absent). Throws an `ArgumentError` with the
MATLAB syntax-error messages on bad input.
"""
function sig_options(specif::Dict, args, name)
    options = Dict{Symbol, Any}()
    extract = Any[]
    fields = collect(keys(specif))
    for f in fields
        spec = specif[f]
        if haskey(spec, :default)
            if haskey(spec, :type) &&
               uppercase(String(spec[:type])) == "UNIT" &&
               haskey(spec, :defaultunit)
                options[f] = (value = spec[:default], unit = spec[:defaultunit])
            else
                options[f] = spec[:default]
            end
        else
            options[f] = 0
        end
    end

    _err(msg) = throw(ArgumentError("SYNTAX ERROR IN $name: $msg"))
    nfields = length(fields)
    # args[1] is the input (signal / file name), not an option (MATLAB: i = 2)
    i = 2
    while i <= length(args)
        arg = args[i]
        match_ = false
        k = 0
        field = missing
        optionvalue = missing
        while !match_ && k < nfields
            k += 1
            f = fields[k]
            spec = specif[f]
            if haskey(spec, :key)
                key = spec[:key]
                keys_ = key isa AbstractVector ? key : Any[key]
                for kk in keys_
                    if arg isa String && kk isa String &&
                       uppercase(arg) == uppercase(kk)
                        match_ = true
                    end
                end
                if match_
                    field = f
                    typ = haskey(spec, :type) ?
                        uppercase(String(spec[:type])) : ""
                    if typ == "STRING"
                        if i < length(args) &&
                           (args[i+1] isa String || args[i+1] == 0 ||
                            args[i+1] == 1)
                            if haskey(spec, :choice)
                                match2 = false
                                arg2 = args[i+1]
                                for j in spec[:choice]
                                    ok = (arg2 isa String && j isa String &&
                                          uppercase(arg2) == uppercase(j)) ||
                                         (!(arg2 isa String) &&
                                          isequal(arg2, j))
                                    if ok
                                        match2 = true
                                        i += 1
                                        optionvalue = arg2
                                    end
                                end
                                if !match2
                                    if haskey(spec, :keydefault)
                                        optionvalue = spec[:keydefault]
                                    elseif haskey(spec, :default)
                                        optionvalue = spec[:default]
                                    else
                                        _err("Unexpected keyword after key '$(arg)'.")
                                    end
                                end
                            else
                                i += 1
                                optionvalue = args[i]
                            end
                        elseif haskey(spec, :keydefault)
                            optionvalue = spec[:keydefault]
                        elseif haskey(spec, :default)
                            optionvalue = spec[:default]
                        else
                            _err("A string should follow the key '$(arg)'.")
                        end
                    elseif typ == "BOOLEAN"
                        if i < length(args) &&
                           (args[i+1] isa Number || args[i+1] isa Bool)
                            i += 1
                            optionvalue = args[i]
                        elseif i < length(args) && args[i+1] isa String &&
                               uppercase(args[i+1]) in ("ON", "YES")
                            i += 1
                            optionvalue = 1
                        elseif i < length(args) && args[i+1] isa String &&
                               uppercase(args[i+1]) in ("OFF", "NO")
                            i += 1
                            optionvalue = 0
                        else
                            optionvalue = 1
                        end
                    elseif typ == "NUMERIC" || typ == "UNIT"
                        if i < length(args) &&
                           (args[i+1] isa Number ||
                            args[i+1] isa AbstractVector)
                            i += 1
                            optionvalue = args[i]
                        elseif haskey(spec, :keydefault)
                            optionvalue = spec[:keydefault]
                        elseif haskey(spec, :default)
                            optionvalue = spec[:default]
                        else
                            _err("An integer should follow the key '$(arg)'.")
                        end
                        if haskey(spec, :number) && spec[:number] == 2
                            if i < length(args) && args[i+1] isa Number
                                i += 1
                                optionvalue = [optionvalue, args[i]]
                            elseif haskey(spec, :keydefault)
                                optionvalue =
                                    [optionvalue, spec[:keydefault][2]]
                            elseif haskey(spec, :default)
                                optionvalue =
                                    [optionvalue, spec[:default][2]]
                            else
                                _err("Two integers should follow the key '$(arg)'.")
                            end
                        end
                        if typ == "UNIT"
                            unit = spec[:unit]
                            value = optionvalue
                            optionvalue = (value = value, unit = unit[1])
                            found = false
                            if i < length(args) && args[i+1] isa String
                                for (j, u) in enumerate(unit)
                                    if u isa String &&
                                       uppercase(args[i+1]) == uppercase(u)
                                        i += 1
                                        if j == 2 && haskey(spec, :opposite)
                                            # the value is inverted and stored
                                            # in the *opposite* option
                                            field = Symbol(spec[:opposite])
                                            optionvalue =
                                                (value = 1 / value,
                                                 unit = unit[1])
                                        else
                                            optionvalue =
                                                (value = value, unit = args[i])
                                        end
                                        found = true
                                        break
                                    end
                                end
                            end
                            if !found
                                if haskey(spec, :defaultunit)
                                    optionvalue =
                                        (value = optionvalue.value,
                                         unit = spec[:defaultunit])
                                else
                                    optionvalue =
                                        (value = optionvalue.value,
                                         unit = unit[1])
                                end
                            end
                            if field in (:fsize, :fhop)
                                options[:frame] = 1
                            end
                        end
                    else
                        if i < length(args)
                            i += 1
                            optionvalue = args[i]
                        elseif haskey(spec, :keydefault)
                            optionvalue = spec[:keydefault][1]
                        else
                            _err("Data should follow the key '$(arg)'.")
                        end
                    end
                    if field == :extract
                        extract = optionvalue
                    end
                    options[field] = optionvalue
                end
            elseif haskey(spec, :choice)
                for j in spec[:choice]
                    if (arg isa String && j isa String &&
                        uppercase(arg) == uppercase(j)) || isequal(arg, j)
                        match_ = true
                        optionvalue = arg
                    end
                end
                if match_
                    field = f
                    if f == :extract
                        extract = optionvalue
                    end
                    options[f] = optionvalue
                end
            elseif haskey(spec, :position) && spec[:position] == i
                match_ = true
                field = f
                optionvalue = arg
                if f == :extract
                    extract = optionvalue
                end
                options[f] = optionvalue
            end
        end
        if !match_
            if arg isa Number
                arg = string(arg)
            end
            _err("Unknown parameter '$(arg)'.")
        end
        i += 1
    end
    return options, extract
end

# ---------------------------------------------------------------------------
# sig_operate — the operator dispatcher
# ---------------------------------------------------------------------------

"""
    sig_operate(pack, name, specif, init, main, after, argin;
                combine="no", extensive=false, variable_options=false)

The operator dispatcher (the `sig.operate` routine): parse the options
(`sig_options`), run the `init` routine on the input
(`[args, type] = init(arg, options)`, `args` a vector), then either build a
lazy [`Design`](@ref) (when the first argument is a `Design`) or execute
`main` + `after` immediately (when it is a `Signal` or a sequence). A string
argument is first loaded as a signal (with the `Mix` option from the
defaults). This is the workhorse behind all MiningSuite operators.
"""
function sig_operate(pack, name, specif, init, main, after, argin;
                     combine = "no", extensive = false,
                     variable_options = false)
    arg = argin[1]
    if arg isa AbstractVector && length(arg) == 1 &&
       !(arg[1] isa AbstractString)
        arg = arg[1]
    end
    (options, extract) = sig_options(specif, argin, "$pack.$name")

    if arg isa AbstractString
        # a file name: build a lazy signal design (sig.signal with the Mix
        # option from the class defaults)
        mix = defaults_get("signal", "Mix")
        arg = Design("sig", "signal",
                     (p; mix = 0) -> loadwav(p), arg, [Pair(:mix, mix)])
    end

    (arglist, typ) = init(arg, options)
    arglist = arglist isa AbstractVector ? Any[arglist...] : Any[arglist]

    a1 = arglist[1]
    if isdesign(a1) && a1.package == "phy"
        a1 = first(evaluate(a1))
        arglist[1] = a1
    end

    if isdesign(a1)
        argin1 = length(arglist) == 1 ? a1 : arglist
        composed = (x; kwargs...) -> after(main(x, options), options)
        return Design(pack, name, composed, argin1,
                      [Pair(k, v) for (k, v) in options])
    elseif a1 isa Signal
        out = main(a1, options)
        out = after(out, options)
        d = Design(pack, name,
                   (x; kwargs...) -> after(main(x, options), options),
                   a1, [Pair(k, v) for (k, v) in options])
        sig_recent(d)
        return out
    elseif a1 isa SeqSequence
        out = main(a1, options)
        return after(out, options)
    else
        return arglist
    end
end

# ---------------------------------------------------------------------------
# SigData — the data container with named dimensions (sig.data)
# ---------------------------------------------------------------------------

"""
    SigData

A data container (the `sig.data` class): a `content` array plus `dims`, a
list of dimension *names* (e.g. `["sample", "element"]`), a `layers` count
(1 = plain array, 2 = cell of arrays) and a `multioutput` flag. This is the
workhorse behind the `sig.data` methods below.
"""
mutable struct SigData
    content::Any
    dims::Vector{String}
    layers::Int
    multioutput::Int
    function SigData(content; dims = String[], layers = 1, multioutput = 0)
        if isempty(dims) && content isa AbstractArray
            dims = string.(1:ndims(content))
        end
        return new(content, String.(dims), Int(layers), Int(multioutput))
    end
end

"""`sig.data` — build a [`SigData`](@ref)."""
sig_data(content; dims = String[], layers = 1, multioutput = 0) =
    SigData(content; dims = dims, layers = layers, multioutput = multioutput)

Base.size(d::SigData) = size(d.content)
Base.getindex(d::SigData, i::Vararg{Any}) = d.content[i...]

"""
    data_whichdim(d, dimname) -> Vector{Int}

Index of the dimension(s) named `dimname` (sig.data.whichdim). Names with a
numeric suffix (e.g. `"freqband1"`) match the base name and are reported in
numeric order; an exact match returns immediately.
"""
function data_whichdim(d::SigData, dimname)
    out = Int[]
    for (i, dimi) in enumerate(d.dims)
        if dimi == dimname
            return [i]
        end
        m = match(r"\d+", dimi)
        if m !== nothing
            number = parse(Int, m.match)
            base = replace(dimi, m.match => "")
            if base == dimname
                while length(out) < number
                    push!(out, 0)
                end
                out[number] = i
            end
        end
    end
    return out
end

"""
    data_size(d, field="element") -> Vector{Int}

Size along the named dimension(s) (sig.data.size); `[1]` when the dimension
is not present.
"""
function data_size(d::SigData, field = "element")
    dim = data_whichdim(d, field)
    isempty(dim) && return [1]
    return Int[size(d.content, i) for i in dim]
end

"""Rename a dimension (sig.data.rename)."""
function data_rename(d::SigData, dim1, dim2)
    dims = copy(d.dims)
    for i in eachindex(dims)
        if dims[i] == dim1
            dims[i] = dim2
            return SigData(d.content; dims = dims, layers = d.layers,
                           multioutput = d.multioutput)
        end
    end
    return d
end

"""Deframe: `element`→`sample`, `frame`→`element` (sig.data.deframe)."""
function data_deframe(d::SigData)
    dims = copy(d.dims)
    for i in eachindex(dims)
        if dims[i] == "sample"
            dims[i] = "element"
            break
        end
    end
    return data_rename(SigData(d.content; dims = dims, layers = d.layers,
                               multioutput = d.multioutput),
                       "frame", "sample")
end

"""Reframe: `sample`→`frame`, `element`→`sample` (sig.data.reframe)."""
function data_reframe(d::SigData)
    d = data_rename(d, "sample", "frame")
    return data_rename(d, "element", "sample")
end

"""
    data_extract(d, pairs...) -> SigData

Extract a sub-array along named dimensions (sig.data.extract):
`data_extract(d, "channel" => 2, "frame" => (3, 5))`. A two-element integer
pair is a start:end range; a scalar picks one element.
"""
function data_extract(d::SigData, pairs::Vector{<:Pair})
    content = d.content
    for (dim, param) in pairs
        di = data_whichdim(d, dim)
        isempty(di) && continue
        for i in di
            ax = _dim_axis(content, d.dims, i)
            if param isa Tuple && length(param) == 2 &&
               all(p -> p isa Integer, param)
                content = selectdim(content, ax, param[1]:param[2])
            else
                content = selectdim(content, ax, param)
            end
        end
    end
    return SigData(content; dims = copy(d.dims), layers = d.layers,
                   multioutput = d.multioutput)
end
data_extract(d::SigData, p::Pair) = data_extract(d, [p])

"""
    data_select(d, dim, pos; newtype="()") -> SigData

Select, for each slice along the other dimensions, the element at the
position given by the (integer) data `pos` (sig.data.select): `pos` has the
same dimensions as `d` (a unit size along `dim`) and holds, for every other
slice, the 1-based index to gather. The result keeps `d`'s dimensions, with
a unit size along `dim`.
"""
function data_select(d::SigData, dim, pos::SigData; newtype = "()")
    di = data_whichdim(d, dim)
    isempty(di) && error("data_select: unknown dimension $dim")
    p = di[1]
    ax = _dim_axis(d.content, d.dims, p)
    data = d.content
    posdata = pos.content
    nd = ndims(data)
    sz = ntuple(j -> j == ax ? 1 : size(data, j), nd)
    out = similar(data, Tuple(sz))
    for idx in CartesianIndices(sz)
        i = Tuple(idx.I)
        pidx = ntuple(j -> j == ax ? 1 : i[j], nd)
        pi = Int(posdata[pidx...])
        out[i...] = data[ntuple(j -> j == ax ? pi : i[j], nd)...]
    end
    return SigData(out; dims = copy(d.dims), layers = d.layers,
                   multioutput = d.multioutput)
end

"""
    data_concat(d, d2, field="element"; from=0) -> SigData

Concatenate two data objects along a named dimension (sig.data.concat). With
`from > 0`, the first `from` elements of `d` are dropped and only elements
after `from` of `d2` are kept (the overlap-removal form).
"""
function data_concat(d::SigData, d2::SigData, field = "element"; from = 0)
    dim = data_whichdim(d, field)
    isempty(dim) && error("data_concat: unknown dimension $field")
    i = dim[1]
    c1 = d.content
    c2 = d2.content
    if from > 0
        l1 = size(c1, i)
        c1 = selectdim(c1, i, 1:(l1 - from))
        l2 = size(c2, i)
        c2 = selectdim(c2, i, (from + 1):l2)
    end
    content = cat(c1, c2; dims = i)
    return SigData(content; dims = copy(d.dims), layers = d.layers,
                   multioutput = d.multioutput)
end

"""Concatenate along the `sample` dimension (sig.data.concat_sample)."""
data_concat_sample(d::SigData, d2::SigData) = data_concat(d, d2, "sample")

"""Map a `dims`-list position `p` to the actual 1-based axis of `content`.
When the `dims` list has fewer names than the content has dimensions, the
names are assumed to refer to the non-singleton dimensions of the content,
in order (so a 1×N row named "sample" refers to the N axis)."""
function _dim_axis(content, dims, p)
    nd = ndims(content)
    if length(dims) >= nd
        return p
    end
    nonsing = [i for i in 1:nd if size(content, i) > 1]
    return p <= length(nonsing) ? nonsing[p] : p
end

"""
    data_sum(d, field="element"; adjacent=1, keep=false) -> SigData

Sum over a named dimension (sig.data.sum). `adjacent > 1` sums blocks of
`adjacent` elements; `keep` keeps the (unit-sized) dimension in `dims`.
"""
function data_sum(d::SigData, field = "element"; adjacent = 1, keep = false)
    dim = data_whichdim(d, field)
    isempty(dim) && return d
    content = d.content
    dims = copy(d.dims)
    for i in dim
        ax = _dim_axis(content, dims, i)
        if adjacent < 2
            content = _drop_dim(sum(content; dims = ax), ax)
            if !keep
                dims = deleteat!(dims, i)
            end
        else
            nc1 = size(content, ax)
            nc2 = Base.div(nc1 - 1, adjacent) + 1  # ceiling division
            res = nothing
            for j in 1:nc2
                seg = selectdim(content, ax, (j - 1) * adjacent + 1 :
                                min(j * adjacent, nc1))
                # keep the (unit-sized) dimension so `cat` works at any
                # position
                s = sum(seg; dims = ax)
                res = res === nothing ? s : cat(res, s; dims = ax)
            end
            # MATLAB: all per-block sums are concatenated along the field
            # and the named dimension is kept (size nc2) when adjacent >= 2
            # (it is only removed for adjacent < 2).
            content = res
        end
    end
    return SigData(content; dims = dims, layers = d.layers,
                   multioutput = d.multioutput)
end

"""Internal: drop axis `i` (1-based) from an array (size must be 1)."""
function _drop_dim(a, i)
    if ndims(a) == 1
        return a
    end
    # `selectdim` already removes the axis and keeps the others in order.
    return copy(selectdim(a, i, 1))
end

"""Mean over a named dimension (sig.data.mean)."""
function data_mean(d::SigData, field = "element")
    dim = data_whichdim(d, field)
    isempty(dim) && return d
    content = d.content
    dims = copy(d.dims)
    for i in dim
        ax = _dim_axis(content, dims, i)
        content = _drop_dim(sum(content; dims = ax) ./ size(content, ax), ax)
        dims = deleteat!(dims, i)
    end
    return SigData(content; dims = dims, layers = d.layers,
                   multioutput = d.multioutput)
end

"""Subtract the mean over a named dimension (sig.data.center)."""
function data_center(d::SigData, field = "element")
    dim = data_whichdim(d, field)
    isempty(dim) && return d
    content = copy(d.content)
    dims = copy(d.dims)
    for i in dim
        ax = _dim_axis(content, dims, i)
        nd = ndims(content)
        m = sum(content; dims = ax) ./ size(content, ax)
        m = _drop_dim(m, ax)
        # reshape the reduced mean back to `nd` axes with a unit axis at `ax`
        shp = Tuple(ntuple(j -> j == ax ? 1 : size(m, j < ax ? j : j - 1), nd))
        # out-of-place: integer content must promote to float (MATLAB `x - mean`)
        content = content .- reshape(m, shp)
    end
    return SigData(content; dims = copy(d.dims), layers = d.layers,
                   multioutput = d.multioutput)
end

"""Half-wave rectification (sig.data.hwr): `(x + |x|) / 2`."""
function data_hwr(d::SigData)
    return SigData((d.content .+ abs.(d.content)) ./ 2; dims = copy(d.dims),
                   layers = d.layers, multioutput = d.multioutput)
end

"""Max over a named dimension (sig.data.max)."""
function data_max(d::SigData, field = "element")
    dim = data_whichdim(d, field)
    isempty(dim) && return d
    content = d.content
    dims = copy(d.dims)
    for i in dim
        ax = _dim_axis(content, dims, i)
        content = _drop_dim(maximum(content; dims = ax), ax)
        dims = deleteat!(dims, i)
    end
    return SigData(content; dims = dims, layers = d.layers,
                   multioutput = d.multioutput)
end

# Internal: flip dimension `i` (1-based) of an array.
# `flipdim` is not available in this Julia build, so use reversed indexing.
function _flip_dim(a, i)
    idx = ntuple(j -> j == i ? (size(a, i):-1:1) : (1:size(a, j)), ndims(a))
    return a[idx...]
end

"""Flip a named dimension (sig.data.flip)."""
function data_flip(d::SigData, field = "element")
    dim = data_whichdim(d, field)
    isempty(dim) && return d
    content = d.content
    dims = copy(d.dims)
    for i in dim
        content = _flip_dim(content, _dim_axis(content, dims, i))
    end
    return SigData(content; dims = copy(d.dims), layers = d.layers,
                   multioutput = d.multioutput)
end

"""
    data_apply(d, func, argin=[]; dimfunc=["element"], maxdimfunc=Inf,
               type="()") -> SigData

Apply a function to each slice of the data along named dimensions
(sig.data.apply). `dimfunc` lists the dimensions to iterate over (in order);
`maxdimfunc` limits how many of them are iterated (the rest stay inside each
slice). For each slice, `func` is called with the slice first, then the
`argin` entries — where an `argin` entry equal to a dimension name of `d`
is replaced by that dimension's index, `"self"` by the slice itself, and a
`SigData` is sliced in parallel. With `layers == 2` the function is applied
to each cell of the content.
"""
function data_apply(d::SigData, func, argin = Any[];
                    dimfunc = ["element"], maxdimfunc = Inf, type = "()")
    if d.layers == 2
        obji = SigData(d.content[1]; dims = copy(d.dims), layers = 1,
                       multioutput = d.multioutput)
        newcontent = copy(d.content)
        for (i, cell) in enumerate(d.content)
            obji.content = cell
            argini = Any[]
            for (j, a) in enumerate(argin)
                if a isa AbstractVector && length(a) == length(d.content) &&
                   !(a isa AbstractString)
                    push!(argini, a[j])
                else
                    push!(argini, a)
                end
            end
            newcontent[i] = data_apply(obji, func, argini;
                                       dimfunc = dimfunc,
                                       maxdimfunc = maxdimfunc, type = type)
        end
        return SigData(newcontent; dims = copy(d.dims), layers = d.layers,
                       multioutput = d.multioutput)
    end

    content = d.content
    if isempty(content)
        return d
    end
    if !(content isa AbstractArray)
        # 1 layer with cell-like content: apply to each element
        return SigData([func(c, argin...) for c in content];
                       dims = copy(d.dims), layers = d.layers)
    end

    nd = ndims(content)
    # 1. locate the dimfunc dimensions (adding missing ones as virtual,
    #    size-1 dimensions, as MATLAB does)
    dims = copy(d.dims)
    # pad the name list so it covers every content dimension
    while length(dims) < nd
        push!(dims, "")
    end
    foundim = Int[]
    nvirtual = 0
    for dn in dimfunc
        f = data_whichdim(SigData(content; dims = dims), dn)
        if isempty(f)
            nvirtual += 1
            push!(foundim, nd + nvirtual)
            push!(dims, dn)
        else
            push!(foundim, f[1])
        end
    end
    if nvirtual > 0
        content = reshape(
            content,
            ntuple(j -> j <= nd ? size(content, j) : 1, nd + nvirtual))
        nd += nvirtual
    end
    nfd = length(foundim)
    mdf = isinf(maxdimfunc) ? nfd : min(Int(maxdimfunc), nfd)
    # 2. order: dimfunc dims first (in order), then the rest, largest first
    rest = sort(setdiff(1:nd, foundim), by = i -> -size(content, i))
    ordim = vcat(foundim, rest)
    # 3. permute
    pcontent = permutedims(content, ordim)
    pdims = [dims[i] for i in ordim]
    # 4. enumerate the first `mdf` dimensions
    sizes = size(pcontent)[1:mdf]
    results = Any[]
    if mdf == 0
        olddatai = pcontent
        push!(results, func(olddatai, argin...))
    else
        for k in CartesianIndices(Tuple(sizes))
            idx = Tuple(k.I)
            idxfull = ntuple(j -> j <= mdf ? idx[j] : Colon(),
                             ndims(pcontent))
            olddatai = pcontent[idxfull...]
            # build the argument list (after the slice)
            args = Any[]
            hasself = false
            for a in argin
                if a isa SigData
                    push!(args, a.content)
                elseif a isa String && in(a, pdims[1:mdf])
                    push!(args, idx[findfirst(==(a), pdims[1:mdf])])
                elseif a == "self"
                    push!(args, olddatai)
                    hasself = true
                else
                    push!(args, a)
                end
            end
            res = hasself ? func(args...) : func(vcat([olddatai], args)...)
            push!(results, res)
        end
    end
    # scalar results: build the output array
    if all(r -> r isa Number, results)
        # `sizes` is empty when maxdimfunc = 0 (the whole array is one slice);
        # the empty product is 1, matching the MATLAB single-result case.
        nslice = isempty(sizes) ? 1 : prod(Int, sizes)
        if length(results) == 1 && nslice == 1
            # single slice: MATLAB returns the scalar result as-is
            return SigData(results[1]; dims = copy(pdims[1:mdf]),
                           layers = d.layers, multioutput = d.multioutput)
        end
        out = Float64.(results)
        if mdf > 1
            out = reshape(out, sizes)
        end
        return SigData(out; dims = copy(pdims[1:mdf]), layers = d.layers,
                       multioutput = d.multioutput)
    end
    # array results of the same shape: collect into a vector
    return SigData(results; dims = copy(pdims[1:mdf]), layers = d.layers,
                   multioutput = d.multioutput)
end

"""
    data_median(d, field, order, offset) -> SigData

Median filter along a named dimension (sig.data.median):
`y(i) = x(i) - offset * median(x(i-order : i+order))` (clamped at the
edges).
"""
function data_median(d::SigData, field, order, offset)
    di = data_whichdim(d, field)
    isempty(di) && error("data_median: unknown dimension $field")
    i = _dim_axis(d.content, d.dims, di[1])
    n = size(d.content, i)
    # The result mixes the content with a float (median of a float window),
    # so integer content must promote the output to float (MATLAB is double).
    out = (d.content isa AbstractArray{<:Integer}) ?
          similar(d.content, Float64) : similar(d.content)
    for k in CartesianIndices(size(d.content))
        idx = Tuple(k.I)
        pos = idx[i]
        lo = max(1, pos - order)
        hi = min(n, pos + order)
        win = Float64[]
        for j in lo:hi
            idxj = setindex(idx, i, j)
            push!(win, d.content[idxj...])
        end
        out[idx...] = d.content[idx...] - offset * _vmedian(win)
    end
    return SigData(out; dims = copy(d.dims), layers = d.layers,
                   multioutput = d.multioutput)
end

"""Internal: set index `i` of a tuple to `j`."""
function setindex(idx, i, j)
    t = collect(idx)
    t[i] = j
    return Tuple(t)
end

# ---------------------------------------------------------------------------
# sig.Signal methods (channel / selectfile / saveclass)
# ---------------------------------------------------------------------------

"""
    sig_channel(x, param; keyword="channel", channels=[]) -> (x, channels)

Extract a channel (sig.Signal.channel). For a mono [`Signal`](@ref) the
channel is 1 (any other `param` is an error) and the signal is returned
unchanged. For a [`SigData`](@ref) with a named channel dimension
(`keyword`), the `param`-th channel is extracted; `channels` (when given) is
reduced to the selected channel number(s).
"""
function sig_channel(x::Signal, param; keyword = "channel", channels = [])
    if param isa Number && param != 1
        error("sig_channel: signal has a single channel, got param = $param")
    end
    return x, channels
end
function sig_channel(d::SigData, param; keyword = "channel", channels = [])
    out = data_extract(d, Pair(keyword, param))
    if !isempty(channels)
        channels = channels[param]
    end
    return out, channels
end

"""
    sigselectfile(x, index)

Select the `index`-th file of a multi-file input (the transcription of
sig.Signal.selectfile / vid.Video.selectfile). A plain [`Signal`](@ref) is a
single-file input: it is returned unchanged (with `index == 1`, an error
otherwise). A `Design` whose input is a vector of file names / signals
selects the `index`-th element.
"""
function sigselectfile(x::Signal, index)
    index == 1 || error("sigselectfile: single-file signal, index = $index")
    return x
end
function sigselectfile(d::Design, index)
    inp = d.input
    if inp isa AbstractVector
        sel = inp[index]
        return Design(d.package, d.name, d.f, sel, d.options)
    end
    index == 1 || error("sigselectfile: single-file design, index = $index")
    return d
end
sigselectfile(x, index) = x

"""
    sigsavel(x, options; path="signal.wav")

Save the data of a signal / data object to a file (the transcription of
sig.Signal.saveclass, which in MATLAB writes the `.mir` container). For a
[`Signal`](@ref) or a sample-1-D [`SigData`](@ref) the WAV writer is used;
otherwise the content is written as a `.txt` matrix dump. Returns the file
name.
"""
function sigsavel(x::Signal, options; path = "signal.wav")
    return sigsave(path, x)
end
function sigsavel(d::SigData, options; path = "signal.txt")
    if !isempty(d.dims) && d.dims[1] == "sample" && ndims(d.content) == 1
        return sigsave(path, Signal(d.content, 1))
    end
    open(path, "w") do io
        for i in 1:size(d.content, 1)
            println(io, join(string.(d.content[i, :]), "\t"))
        end
    end
    return path
end

# ---------------------------------------------------------------------------
# sig.sync — synchronised display of audio + data
# ---------------------------------------------------------------------------

"""
    SigSync

A synchronised audio/data display (the `sig.sync` class): an audio file
(with a delay) plus a list of data objects (signals or `Data`), each with
its own delay and channel range.
"""
mutable struct SigSync
    audiofilename::String
    audiodelay::Float64
    data::Vector{Any}
    datadelays::Vector{Float64}
    channel_ids::Matrix{Int}
    nbplots::Int
    plotdelays::Vector{Float64}
end

"""
    sig_sync(args...) -> SigSync

Build a synchronised display (sig.sync). Accepts a file name (the audio,
optionally followed by its delay in seconds) and any number of signals /
data objects (each optionally followed by its delay in seconds).
"""
function sig_sync(args...)
    audiofilename = ""
    audiodelay = 0.0
    data = Any[]
    datadelays = Float64[]
    channel_ids = Int[]
    plotdelays = Float64[]
    nbplots = 0
    i = 1
    n = length(args)
    while i <= n
        a = args[i]
        if a isa AbstractString
            audiofilename = a
            if i < n && args[i+1] isa Number && !(args[i+1] isa AbstractString)
                i += 1
                audiodelay = Float64(args[i])
            end
        elseif a isa Signal || isdesign(a)
            datargin = isdesign(a) ? first(evaluate(a)) : a
            push!(data, datargin)
            if i < n && args[i+1] isa Number && !(args[i+1] isa AbstractString)
                i += 1
                delay = Float64(args[i])
            else
                delay = 0.0
            end
            push!(datadelays, delay)
            nchans = datargin isa Data ? datargin.fbchannels : 1
            push!(channel_ids, nbplots + 1, nbplots + nchans)
            append!(plotdelays, fill(delay, nchans))
            nbplots += nchans
        end
        i += 1
    end
    return SigSync(audiofilename, audiodelay, data, datadelays,
                   isempty(channel_ids) ? zeros(Int, 0, 2) :
                       reshape(channel_ids, 2, :)', nbplots, plotdelays)
end

"""
    sync_display(s; size=(900, 700)) -> Figure

Display the synchronised data (the transcription of sig.sync.display): one
subplot per data channel, aligned in time.
"""
function sync_display(s::SigSync; size = (900, 700))
    fig = Figure(size = size)
    for (j, d) in enumerate(s.data)
        if d isa Data
            for c in 1:d.fbchannels
                ax = Axis(fig[1, (j - 1) * d.fbchannels + c],
                          title = string(c), xlabel = "time (s)", ylabel = "value")
                lines!(ax, d.xdata, d.ydata; linewidth = 0.8, color = :black)
            end
        elseif d isa Signal
            ax = Axis(fig[1, j], title = "signal", xlabel = "time (s)",
                      ylabel = "amplitude")
            lines!(ax, (0:length(d.data) - 1) / d.sr, d.data;
                   linewidth = 0.8, color = :black)
        end
    end
    return fig
end
