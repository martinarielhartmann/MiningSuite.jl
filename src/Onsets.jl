# Onsets.jl — onset detection via spectral flux peak-picking

"""
    onsets(x::Signal; fsize=0.05, fhop=0.5, contrast=0.1, total=Inf,
           threshold=NaN, interpol=true) -> (times, PeakResult)

Onset detection: compute the spectral flux and pick its peaks (MiningSuite
`sig.flux` + `sig.peaks`). Returns the onset times (seconds, the frame /
`peakpos` values, matching the reference `onsets`) and the full
[`PeakResult`](@ref). The quadratic-interpolated (`peakprecisepos`) times are
in `r.pos` and the refined peak values (on the normalised flux curve) in
`r.val`; the original, un-normalised flux amplitudes (`peakval`) are in
`r.raw_val`.
"""
function onsets(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
                contrast::Real = 0.1, total::Real = Inf,
                threshold::Real = NaN, interpol::Bool = true)
    v, t = flux(x; fsize = fsize, fhop = fhop)
    r = peaks(v; xaxis = t, total = total, contrast = contrast,
              threshold = threshold, interpol = interpol,
              order = :amplitude)
    return r.exact_pos, r
end

"""
    onset_curve(x::Signal; ...) -> (v, t)

Alias of [`flux`](@ref): returns the (un-peak-picked) onset curve.
"""
onset_curve(x::Signal; kw...) = flux(x; kw...)
