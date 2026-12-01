# Framework.jl — lightweight transcription of the MiningSuite design/operator
# framework (sig.design, sig.operate, sig.options, sig.data, sig.compute).
#
# The MATLAB framework is a lazy-evaluation object system: operators are built
# with sig.operate and return sig.design objects that are evaluated on demand
# with .eval, and options are passed as 'key',value pairs. This port keeps the
# same *shape* of the API in idiomatic Julia:
#
#   * operators are plain functions whose configurable parameters are
#     keyword arguments (the transcription of the options system);
#   * a `Design` value wraps an unevaluated operator call and is forced with
#     `eval` (the transcription of sig.design + .eval);
#   * operator results are `Data` containers carrying the values plus the axis
#     and signal metadata that the MATLAB @data/@axis/@unit classes provide.

# ---------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------

"""A single operator option (transcription of a sig.options entry)."""
struct Opt
    key::String
    type::String
    default::Any
    choice::Vector{String}
    unit::String
    Opt(key, type, default, choice = String[], unit = "") =
        new(key, type, default, choice, unit)
end

"""Return the value of option `key` from `opts`, or its default."""
function getopt(opts::Dict, key::String, default = nothing)
    haskey(opts, key) ? opts[key] : default
end

# ---------------------------------------------------------------------------
# Data container (transcription of sig.data + sig.axis + sig.unit)
# ---------------------------------------------------------------------------

"""
    Data

A container for operator output, mirroring the fields of the MATLAB
`sig.data`/`sig.axis`/`sig.unit` objects used throughout MiningSuite:

  * `ydata`    : the values (a Vector for 1-D, a Matrix otherwise).
  * `xdata`    : the x-axis (time, frequency, …).
  * `fcenters` : filterbank / frequency channel centres (when present).
  * `sr`       : sampling rate of the *original* signal (Hz).
  * `ssize`    : number of samples of the original signal.
  * `sstart`   : start time (s) of the analysed segment.
  * `send`     : end time (s).
  * `fbchannels`: number of filterbank channels (1 for a plain signal).
  * `xname`    : what the x-axis is (:sample, :time, :frequency, :mel, …).
  * `yname`    : a short name for the y values (e.g. "Spectrum").
  * `xstep`    : spacing of the x-axis (when regular).
  * `origin`   : origin of the x-axis unit (e.g. the cent offset of a
                 cent axis, as in the MATLAB x-axis `unit.origin`).
"""
struct Data
    ydata::Any
    xdata::Vector{Float64}
    fcenters::Vector{Float64}
    sr::Float64
    ssize::Int
    sstart::Float64
    send::Float64
    fbchannels::Int
    xname::Symbol
    yname::String
    xstep::Float64
    origin::Float64

    function Data(ydata; xdata = Float64[], fcenters = Float64[],
                  sr = 0, ssize = 0, sstart = 0.0, send = 0.0,
                  fbchannels = 1, xname::Symbol = :sample,
                  yname = "Data", xstep = 0.0, origin = 0.0)
        xd = isempty(xdata) ? Float64.(1:length(ydata)) : Float64.(xdata)
        new(ydata, xd, Float64.(fcenters), Float64(sr), Int(ssize),
            Float64(sstart), Float64(send), Int(fbchannels),
            xname, string(yname), Float64(xstep), Float64(origin))
    end
end

# Convenience accessors -----------------------------------------------------
"""Values of the data (Vector for 1-D, Matrix otherwise)."""
Base.getindex(d::Data, i) = d.ydata[i]
ydata(d::Data) = d.ydata
xdata(d::Data) = d.xdata

"""Number of samples/frames of the data."""
Base.length(d::Data) = d.ydata isa AbstractMatrix ? size(d.ydata, 2) : length(d.ydata)
Base.size(d::Data) = size(d.ydata)

# ---------------------------------------------------------------------------
# Design (lazy operator call)
# ---------------------------------------------------------------------------

"""
    Design

An unevaluated operator call (transcription of `sig.design`). `f` is the
computing function, `input` its argument and `options` the keyword options.
Call `eval(d)` (or `d()` ) to force the computation.
"""
struct Design
    package::String
    name::String
    f::Function
    input::Any
    options::Vector{Pair}
    Design(package, name, f, input, options = Pair[]) =
        new(package, name, f, input, options)
end

"""Force a lazy [`Design`](@ref) to compute its result."""
evaluate(d::Design) = d.f(d.input; d.options...)

# Allow `design()` to be used like a call.
(d::Design)() = evaluate(d)

"""True if `d` is a design that can be evaluated."""
isdesign(d) = d isa Design

# ---------------------------------------------------------------------------
# compute (transcription of sig.compute: apply an algo over the data)
# ---------------------------------------------------------------------------

"""
    sigcompute(algo, ydata)

Apply `algo` to each column of `ydata` (the 'element' dimension of the MATLAB
data model) and return the result. For a 1-D input `algo` is applied once.
This is the workhorse behind the simple sig operators (mean, std, entropy, …).
"""
function sigcompute(algo, ydata::Vector)
    return algo(ydata)
end
function sigcompute(algo, ydata::Matrix)
    nf = size(ydata, 2)
    out = Matrix{Float64}(undef, 1, nf)
    for i in 1:nf
        r = algo(ydata[:, i])
        out[1, i] = r isa AbstractVecOrMat ? r[1] : r
    end
    return out
end
