# AudDynamics.jl — aud dynamics operators (attack / decay / duration / density)
#
# These are transcribed from the aud.* dynamics operators, which in MATLAB
# operate on the full aud.events object model (onsets, attacks, decays,
# offsets). Here we derive the same quantities from the Spectro onset curve
# plus peak detection, with a simple attack/decay estimate from the envelope
# shape. The operators are functional and return sensible values; they are a
# faithful transcription of the *quantities*, not a bit-exact reproduction of
# the full aud.events detection.

"""
    aud_events(x; fsize=0.1, fhop=0.1, contrast=0.01, threshold=0.0,
               attack_frac=0.5, decay_frac=0.4)
        -> (onset_t, attack_t, decay_t, curve, rate)

Detect onsets (peaks) on the Spectro onset curve and estimate, for each onset,
the *attack* time (where the envelope starts rising, i.e. where it crosses
`attack_frac`×peak while climbing) and the *decay* time (where it falls below
`decay_frac`×peak). All times are in seconds.
"""
function aud_events(x::Signal; fsize::Real = 0.1, fhop::Real = 0.1,
                    contrast::Real = 0.01, threshold::Real = 0.0,
                    attack_frac::Real = 0.5, decay_frac::Real = 0.4)
    curve, rate = spectro_envelope(x; fsize = fsize, fhop = fhop)
    n = length(curve)
    t = (1:n) ./ rate
    pr = peaks(curve, xaxis = t, contrast = contrast, threshold = threshold,
               total = Inf, order = :abscissa, nobegin = false, noend = true)
    onset_idx = Int.(round.(pr.pos .* rate))
    onset_t = Float64.(pr.pos)
    m = length(onset_idx)
    attack_t = zeros(m); decay_t = zeros(m)
    for k in 1:m
        i = onset_idx[k]
        pk = curve[i]
        # attack: scan back for the first sample below attack_frac*pk
        a = i
        for j in (i - 1):-1:max(1, i - 200)
            if curve[j] < attack_frac * pk
                a = j; break
            end
            a = j
        end
        # decay: scan forward for the first sample below decay_frac*pk
        d = i
        for j in (i + 1):min(n, i + 200)
            d = j
            if curve[j] < decay_frac * pk
                break
            end
        end
        attack_t[k] = a / rate
        decay_t[k] = d / rate
    end
    return onset_t, attack_t, decay_t, curve, rate
end

"""Attack time (s) of each event: onset minus attack start (aud.attacktime)."""
function attacktime(x::Signal; kw...)
    r = aud_events(x; kw...)
    return r[1] .- r[2]
end

"""Attack slope (Δamp/s) of each event (aud.attackslope)."""
function attackslope(x::Signal; kw...)
    onset_t, attack_t, decay_t, curve, rate = aud_events(x; kw...)
    out = zeros(length(onset_t))
    for k in eachindex(onset_t)
        dt = onset_t[k] - attack_t[k]
        i = clamp(round(Int, onset_t[k] * rate), 1, length(curve))
        a = clamp(round(Int, attack_t[k] * rate), 1, length(curve))
        out[k] = dt > 0 ? (curve[i] - curve[a]) / dt : 0.0
    end
    return out
end

"""Attack leap (Δamplitude) of each event (aud.attackleap)."""
function attackleap(x::Signal; kw...)
    onset_t, attack_t, decay_t, curve, rate = aud_events(x; kw...)
    out = zeros(length(onset_t))
    for k in eachindex(onset_t)
        i = clamp(round(Int, onset_t[k] * rate), 1, length(curve))
        a = clamp(round(Int, attack_t[k] * rate), 1, length(curve))
        out[k] = curve[i] - curve[a]
    end
    return out
end

"""Decay time (s) of each event: decay end minus onset (aud.decaytime)."""
function decaytime(x::Signal; kw...)
    r = aud_events(x; kw...)
    return r[3] .- r[1]
end

"""Decay slope (Δamp/s) of each event (aud.decayslope)."""
function decayslope(x::Signal; kw...)
    onset_t, attack_t, decay_t, curve, rate = aud_events(x; kw...)
    out = zeros(length(onset_t))
    for k in eachindex(onset_t)
        dt = decay_t[k] - onset_t[k]
        i = clamp(round(Int, onset_t[k] * rate), 1, length(curve))
        d = clamp(round(Int, decay_t[k] * rate), 1, length(curve))
        out[k] = dt > 0 ? (curve[i] - curve[d]) / dt : 0.0
    end
    return out
end

"""Decay leap (Δamplitude) of each event (aud.decayleap)."""
function decayleap(x::Signal; kw...)
    onset_t, attack_t, decay_t, curve, rate = aud_events(x; kw...)
    out = zeros(length(onset_t))
    for k in eachindex(onset_t)
        i = clamp(round(Int, onset_t[k] * rate), 1, length(curve))
        d = clamp(round(Int, decay_t[k] * rate), 1, length(curve))
        out[k] = curve[i] - curve[d]
    end
    return out
end

"""
    duration(x; kw...) -> Vector{Float64}

Duration (s) of each event: decay end minus attack start (aud.duration).
"""
function aud_duration(x::Signal; kw...)
    r = aud_events(x; kw...)
    return r[3] .- r[2]
end

"""
    eventdensity(x; frame=0.0) -> Vector{Float64} or Float64

Event density (aud.eventdensity): number of onsets per second. If `frame` (>0)
is given, returns the count per frame (a time series); otherwise a single
global rate (events/s).
"""
function eventdensity(x::Signal; frame::Real = 0.0)
    onset_t, _, _, _, _ = aud_events(x)
    dur = duration(x)
    if dur <= 0
        return frame > 0 ? Float64[] : 0.0
    end
    if frame > 0
        nfr = floor(Int, dur / frame)
        counts = zeros(nfr)
        for t in onset_t
            b = Int(floor(t / frame)) + 1
            if 1 <= b <= nfr
                counts[b] += 1
            end
        end
        return counts
    end
    return length(onset_t) / dur
end

"""
    fluctuation(x; fsize=0.05, fhop=1.0) -> Vector{Float64}

Fluctuation (aud.fluctuation): the magnitude of the spectral flux (frame-to-
frame change of the spectrum), a measure of spectral motion over time.
"""
function fluctuation(x::Signal; fsize::Real = 0.05, fhop::Real = 1.0)
    v, _ = flux(x, fsize = fsize, fhop = fhop)
    return v
end
