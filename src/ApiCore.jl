# ApiCore.jl — shared infrastructure for the MATLAB-compatible API layer
# (modules `sig`, `aud`, `mus`, `seq`, `pat`, `phy`, `vid`, `abst`).
#
# Design
# ------
# * Public operator names match MATLAB MiningSuite R2026a exactly:
#   `sig.spectrum`, `sig.flux`, `aud.pitch`, `mus.chromagram`, ...
# * Option names match the MATLAB `'Key', value` pairs and their default
#   values are identical to MATLAB's.
# * Options that the Julia port does not implement yet throw an
#   `ArgumentError` with a clear message when a non-default value is passed.
# * Operators accept a `Signal`, the corresponding result type (e.g.
#   `sig.Spectrum`), or a plain `(S, f)` / `(y, x)` tuple.

# ---------------------------------------------------------------------------
# Option checking
# ---------------------------------------------------------------------------

"""
    api_check(op, name, value, default)

Throw an `ArgumentError` when the user passes a non-default value for an
option that the Julia port does not implement yet. Passing the MATLAB
default value is always accepted (and ignored).
"""
function api_check(op, name, value, default)
    value === default && return
    if value isa Number && default isa Number && isnan(value) && isnan(default)
        return
    end
    if value isa AbstractVector && default isa AbstractVector
        isequal(value, default) && return
    end
    value == default && return
    throw(ArgumentError(
        "Miningsuite.$(op): the '$(name)' option is not yet supported by the " *
        "Julia port (got $(repr(value)); MATLAB's default is $(repr(default)))."))
end

"""MATLAB-style on/off value (0, 1, false, true) -> Bool."""
onoff(v) = (v === false || v == 0) ? false : true

# ---------------------------------------------------------------------------
# Input adapters
# ---------------------------------------------------------------------------

as_signal(x::Signal) = x

"""Sampling rate implied by a uniformly spaced time axis (seconds)."""
function sr_of(x)
    x isa AbstractVector && length(x) > 1 || return 1
    return round(Int, 1 / median(diff(x)))
end

"""
    as_spectrum(x) -> (S, f)

Accept a `Signal` (computes the full-signal magnitude spectrum), a
`Spectrum` result, or a `(S, f)` tuple, and return `(S, f)`.
"""
function as_spectrum(x)
    x isa Signal && return spectrum(x)
    x isa Spectrum && return (x.S, x.f)
    if x isa Tuple && length(x) == 2
        S, f = x
        return S, f
    end
    throw(ArgumentError(
        "Miningsuite: expected a Signal, a sig.Spectrum, or a (S, f) tuple; " *
        "got $(typeof(x))"))
end

"""
    as_timeseries(x) -> (y, x)

Accept a `Signal` or a time-series result (`sig.Envelope`, `(y, x)` tuple)
and return the data and abscissa.
"""
function as_timeseries(x)
    x isa Signal && return (x.data, (0:length(x) - 1) ./ x.sr)
    if x isa Envelope
        return (x.y, x.x)
    end
    if x isa Tuple && length(x) == 2
        y, xx = x
        return y, xx
    end
    if x isa AbstractVector
        # plain vector: unit sample spacing (MATLAB `sig.peaks` semantics)
        return (vec(x), 1:length(x))
    end
    throw(ArgumentError(
        "Miningsuite: expected a Signal or a (y, x) time series; got $(typeof(x))"))
end

"""Apply `fn` to each frame (column) of `S`; `S` may be a single-frame vector."""
function frame_wise(fn, S)
    S isa AbstractMatrix || return fn(vec(S))
    return [fn(@view S[:, i]) for i in 1:size(S, 2)]
end

# ---------------------------------------------------------------------------
# MATLAB-style result types
# ---------------------------------------------------------------------------
#
# Each type mirrors a MATLAB `sig.*` data object. All of them support:
#   * iteration:  `y, f = d`  (y first, then the abscissa)
#   * indexing:   `d[i]`
#   * `size(d)`
#   * `ydata(d)` / `xdata(d)` accessors

# --- Spectrum ------------------------------------------------------------

"""
    Spectrum(S, f, sr=0.0, phase=nothing)

A spectral representation: `S` (frequency×time matrix, or a single
frequency vector) with frequency axis `f` in Hz, (optional) sampling rate
`sr` in Hz (0 = unknown, as in MATLAB where `S.sampling` may be empty) and
an optional phase `phase` (same shape as `S`; MATLAB `S.phase` holds the
real angles from `out.apply(@angle)`, not the complex spectrum).
MATLAB counterpart: `sig.Spectrum`.
"""
struct Spectrum
    S::Any
    f::AbstractVector
    sr::Float64
    phase::Any
    function Spectrum(S, f, sr = 0.0, phase = nothing)
        f = vec(f)
        S = S isa AbstractVector ? vec(S) : Matrix(S)
        if S isa AbstractMatrix
            size(S, 1) == length(f) || throw(
                DimensionMismatch("Spectrum: size(S,1) must equal length(f)"))
        end
        new(S, f, Float64(sr), phase)
    end
end

"""Phase in radians (real angles, same shape as `S`), or `nothing`
(MATLAB `S.phase`)."""
phase(d::Spectrum) = d.phase

"""Sampling rate in Hz (0 when unknown; MATLAB `S.sampling`)."""
sampling(d::Spectrum) = d.sr

Base.size(d::Spectrum) = size(d.S)
Base.getindex(d::Spectrum, i::Vararg{Any,N}) where {N} = @inbounds d.S[i...]
Base.iterate(d::Spectrum) = (d.S, :f)
Base.iterate(d::Spectrum, ::Symbol) = (d.f, nothing)
function Base.show(io::IO, d::Spectrum)
    nfr = d.S isa AbstractMatrix ? size(d.S, 2) : 1
    print(io, "sig.Spectrum(", size(d.S, 1), "×", nfr, ")")
end
Sdata(d::Spectrum) = d.S
xdata(d::Spectrum) = d.f
ydata(d::Spectrum) = d.S

# --- (y, x) time-series types ---------------------------------------------
#
# y = the computed values, x = the abscissa (lags / time in seconds, or
# sample numbers for a bare signal).

# NOTE: the types are generated at runtime (not with a macro) because a
# macro argument symbol carries a line-number tag, which breaks the
# trailing self-reference once the struct also has an inner constructor.
function def_ts(name::Symbol, desc::String)
    # NOTE: string values are spliced in at generation time; a `$(...)`
    # inside a quote block is a *code* interpolation that would be evaluated
    # in the module scope at `eval` time.
    dim_msg = "$desc: y and x must have the same length"
    # docstring so that `[\`$name\`](@ref)` cross-references resolve
    doc = """
        $desc

        A time-series result: `y` (the values) and `x` (the time/frequency
        axis, in seconds or Hz). Supports `size`, `length`, `getindex`,
        iteration (yields the `(y, x)` pair, as MATLAB `y, x = op(...)`),
        plus the `ydata` and `xdata` accessors.
        """
    eval(quote
        @doc $(doc) struct $name
            # `y` is a plain `AbstractArray` (not `AbstractVector`) because
            # `Autocor` can hold a matrix (one column per exponent) when
            # `sig.autocor` is called with a vector `Generalized` option, as
            # in MATLAB. All other types store a vector.
            y::AbstractArray
            x::AbstractVector
            function $name(y, x)
                y = y isa AbstractVector ? y : y
                x = vec(x)
                (y isa AbstractVector ? length(y) : size(y, 1)) == length(x) ||
                    throw(DimensionMismatch($(dim_msg)))
                new(y, x)
            end
        end
        Base.size(d::$name) = size(d.y)
        Base.length(d::$name) = size(d.y, 1)
        Base.getindex(d::$name, i::Vararg{Any,N}) where {N} = @inbounds d.y[i...]
        Base.iterate(d::$name) = (d.y, :x)
        Base.iterate(d::$name, ::Symbol) = (d.x, nothing)
        Base.show(io::IO, d::$name) =
            print(io, $(desc), "(", join(string.(size(d.y)), "\u00d7"), ")")
        ydata(d::$name) = d.y
        xdata(d::$name) = d.x
        # dot-syntax accessors, as on `Data` (`.ydata` / `.xdata`)
        Base.getproperty(d::$name, n::Symbol) =
            n === :ydata ? d.y : n === :xdata ? d.x : getfield(d, n)
    end)
end

def_ts(:Autocor,   "sig.Autocor")
def_ts(:Cepstrum,  "sig.Cepstrum")
def_ts(:Crosscor,  "sig.Crosscor")
def_ts(:Envelope,  "sig.Envelope")
def_ts(:Flux,      "sig.Flux")

"""Convert a time-series result to a `Signal` (implied sampling rate)."""
as_signal(d::Envelope) = Signal(d.y, sr_of(d.x))

# --- Peaks ------------------------------------------------------------------

"""
    Peaks(index, x, y)

Selected peaks: `index` (1-based indices in the input), `x` (peak
positions), `y` (peak values). As in MATLAB, iteration yields `(y, x)`:
`y, x = sig.peaks(...)`. MATLAB counterpart: `sig.Peaks`.
"""
struct Peaks
    index::AbstractVector
    x::AbstractVector
    y::AbstractVector
    function Peaks(index, x, y)
        length(x) == length(y) || throw(
            DimensionMismatch("sig.Peaks: x and y must have the same length"))
        new(vec(index), vec(x), vec(y))
    end
end
Base.size(d::Peaks) = (length(d.y),)
Base.getindex(d::Peaks, i::Vararg{Any,N}) where {N} = @inbounds d.y[i...]
Base.iterate(d::Peaks) = (d.y, :x)
Base.iterate(d::Peaks, ::Symbol) = (d.x, nothing)
Base.show(io::IO, d::Peaks) = print(io, "sig.Peaks(", length(d.y), ",)")
ydata(d::Peaks) = d.y
xdata(d::Peaks) = d.x

# --- Simatrix -------------------------------------------------------------

"""
    Simmatrix(S)

A (symmetric) inter-frame similarity/dissimilarity matrix.
MATLAB counterpart: `sig.Simatrix`, which also carries the metadata
`similarity` (0 for a raw dissimilarity matrix, otherwise the name of the
similarity function applied), `view` (`:standard`/`:timelag`), `half` and
`diagwidth` (the odd `Width`, `Inf` when full), plus the frame rate `sr`.
"""
struct Simmatrix
    S::AbstractMatrix
    similarity
    view
    half
    diagwidth
    sr
    Simmatrix(S) = new(Matrix(S), 0, :standard, false, Inf, 0.0)
    Simmatrix(S, similarity, view, half, diagwidth, sr) =
        new(Matrix(S), similarity, view, half, diagwidth, sr)
end
Base.size(d::Simmatrix) = size(d.S)
Base.getindex(d::Simmatrix, i::Vararg{Any,N}) where {N} = @inbounds d.S[i...]
Base.show(io::IO, d::Simmatrix) = print(io, "sig.Simatrix(", size(d.S), ")")
Sdata(d::Simmatrix) = d.S
# The MATLAB `similarity` / `view` / `half` / `diagwidth` properties are plain
# fields, read directly as `d.similarity`, `d.view`, ... (deliberately no
# accessor functions: a generic `view` would shadow `Base.view`).
