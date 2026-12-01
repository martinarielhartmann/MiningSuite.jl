# SigEnvelope.jl — amplitude envelope (transcription of sig.envelope)

"""
Amplitude envelope via the analytic signal (Hilbert transform).

The analytic signal `z = x + j·H(x)` has the spectrum `Z[0] = X[0]`,
`Z[k] = 2·X[k]` for `0 < k < n/2`, `Z[n/2] = X[n/2]` (n even) and `Z[k] = 0`
for `k > n/2`. Its magnitude `|z|` is the envelope. A full complex FFT/IFFT
is required: the analytic signal is complex, so the real-only `irfft` (which
assumes Hermitian symmetry) cannot reconstruct it.
"""
function _hilbenv(x::Vector{Float64}, sr::Int)
    n = length(x)
    X = fft(x)
    Z = zero(X)                           # zeros of the same size/type
    Z[1] = X[1]                           # DC
    if iseven(n)
        # double k = 1..n/2-1 (indices 2..n/2); Nyquist (index n/2+1) stays ×1
        @inbounds for i in 2:(n >> 1)
            Z[i] = X[i] * 2
        end
        Z[n >> 1 + 1] = X[n >> 1 + 1]
    else
        # odd: double every positive bin k = 1..(n-1)/2 (indices 2..(n-1)/2+1)
        @inbounds for i in 2:((n >> 1) + 1)
            Z[i] = X[i] * 2
        end
    end
    return abs.(ifft(Z))
end

"""
    envelope(x; method=:Filter, hilb=false, tau=0.02, filter=:IIR,
             cutoff=37.0, decim=0, down=16, up=0, hwr=false, center=false,
             log=false, norm=false, diff=false, smooth=0, gauss=0) -> Data

Amplitude envelope (sig.envelope). The default `method=:Filter` rectifies the
signal (optionally via the Hilbert transform), low-pass filters it zero-phase
with `filtfilt`, and downsamples by `down` (default 16).

`filter` selects the low-pass (MATLAB `FilterType`):
  * `:IIR` (default) — first-order IIR, time constant `tau` (s):
    `b = 1-a2`, `a = [1, -a2]`, `a2 = exp(-1/(tau*sr))`;
  * `:HalfHann` — FIR, second half of a symmetric Hann window of length
    `round(0.4*sr)` (MATLAB `hann(sampling*.4)`);
  * `:Butter` — 3rd-order Butterworth low-pass, cut-off `cutoff` (Hz,
    MATLAB default 37).

Post-options mirror the MATLAB post-processing order:
`diff` (difference), `diffhwr` (half-wave rectify right after the
difference), `smooth` (moving average), `gauss` (Gaussian smoothing, sigma in
samples), `hwr` (half-wave), `center`, `oplog` (log10, MATLAB `Log`) and `norm`
(max-normalise). Returns a [`Data`](@ref) with the envelope values and their
time axis.
"""
function envelope(x::Signal; method::Symbol = :Filter, hilb::Bool = false,
                  tau::Real = 0.02, filter::Symbol = :IIR, cutoff::Real = 37.0,
                  decim::Int = 0, down::Union{Int,Missing} = missing, up::Int = 0,
                  hwr::Bool = false, center::Bool = false,
                  oplog::Bool = false, norm::Bool = false,
                  diff::Bool = false, diffhwr::Bool = false,
                  smooth::Int = 0, gauss::Real = 0)
    sr = x.sr
    v = x.data

    if method == :Spectro
        # Spectral-energy envelope: short-time total energy.
        S, _ = stft(x)
        nf = size(S, 2)
        e = Vector{Float64}(undef, nf)
        @inbounds @views for j in 1:nf
            e[j] = sqrt(dot(S[:, j], S[:, j]))
        end
        hop = 0.5 * 0.05                  # default fhop*fsize
        t = (0:length(e)-1) .* hop
        return Data(e, xdata = t, sr = sr, ssize = length(v),
                    xname = :time, yname = "Envelope")
    end

    # --- Filter method ---------------------------------------------------
    # Work on a copy from here on: the post-filtering steps are applied in
    # place, so the caller's signal data must not be modified.
    if decim > 1
        v = v[1:decim:end]
        sr = sr / decim
    else
        v = copy(v)
    end
    if hilb
        v = _hilbenv(v, sr)
    else
        @inbounds for i in eachindex(v)
            v[i] = abs(v[i])
        end
    end

    # zero-phase low-pass (MATLAB sig.envelope 'FilterType')
    v = _envelope_lp(v, filter, tau, cutoff, sr)
    @inbounds for i in eachindex(v)
        if v[i] < 0
            v[i] = 0
        end
    end

    # post-decimation (`down`, default 16 for the Filter method)
    ds = ismissing(down) ? 16 : down
    if ds > 1
        v = v[1:ds:end]
        sr = sr / ds
    end
    if up > 1
        v = repeat(v, inner = up)
        sr = sr * up
    end

    # MATLAB order: diff -> diffhwr -> smooth(aver) -> gauss -> hwr ->
    # center -> log/norm.  (The local `diff` flag shadows Base.diff.)
    if diff || diffhwr
        v = Base.diff(v)
    end
    if diffhwr
        @inbounds for i in eachindex(v)
            if v[i] < 0
                v[i] = 0
            end
        end
    end
    if smooth > 0
        v = _moving_smooth(v, smooth)
    end
    if gauss > 0
        sg = gauss
        r = Int(ceil(4 * sg))
        g = exp.(-(( -r:r).^2) / (2 * sg^2))
        g = g / sum(g)
        v = _conv_smooth(v, g)
    end
    if hwr
        @inbounds for i in eachindex(v)
            if v[i] < 0
                v[i] = 0
            end
        end
    end
    if center
        m = sum(v) / length(v)
        @inbounds for i in eachindex(v)
            v[i] -= m
        end
    end
    if oplog
        # MATLAB 'Log' postoption: log10 (sig.envelope rescale.m).
        @inbounds for i in eachindex(v)
            v[i] = log10(v[i])
        end
    end
    if norm
        m = maximum(abs, v)
        if m > 0
            @inbounds for i in eachindex(v)
                v[i] /= m
            end
        end
    end

    t = (1:length(v)) / sr
    return Data(v, xdata = t, sr = sr, ssize = length(x.data),
                xname = :time, yname = "Envelope")
end

"""
Zero-phase low-pass for the envelope (MATLAB `sig.envelope` 'FilterType').
The default first-order IIR uses the dedicated O(n) [`filtfilt1`](@ref)
path; the FIR variants go through the generic [`filtfilt`].  The concrete
return type keeps the in-place post-processing in `envelope` typed.
"""
function _envelope_lp(v::Vector{Float64}, filter, tau, cutoff,
                      sr)::Vector{Float64}
    if filter == :IIR
        a2 = exp(-1 / (tau * sr))
        return filtfilt1(v, a2, 1 - a2)
    elseif filter == :HalfHann
        # MATLAB: b = hann(sampling*.4); b = b(ceil(length(b)/2):end);
        m = max(2, round(Int, 0.4 * sr))
        b = hannw(m)
        b = b[(m + 1) ÷ 2 : end]
        return filtfilt(b, [1.0], v)
    elseif filter == :Butter
        b, a = butter_ba(3, cutoff / (sr / 2))
        return filtfilt(b, a, v)
    else
        throw(ArgumentError(
            "envelope: unknown filter type $(repr(filter)) (use :IIR, :HalfHann or :Butter)"))
    end
end

# moving-average smoother (edge-trimmed like MATLAB's `smooth`)
function _moving_smooth(x, n)
    m = length(x)
    if n <= 1 || m < n
        return copy(x)
    end
    y = similar(x)
    h = (n + 1) >> 1
    for i in 1:m
        lo = max(1, i - h + 1)
        hi = min(m, i + h - 1)
        y[i] = sum(x[lo:hi]) / (hi - lo + 1)
    end
    return y
end

# linear (zero-padded) convolution smoother
function _conv_smooth(x, g)
    y = Float64[0; x; zeros(length(g))]
    n = length(x)
    out = similar(x)
    ghalf = (length(g) + 1) >> 1
    for i in 1:n
        s = 0.0
        for j in 1:length(g)
            idx = (i + ghalf - 1) - j + 1 + 1   # offset into y
            if 1 <= idx <= length(y)
                s += g[j] * y[idx]
            end
        end
        out[i] = s
    end
    return out
end
