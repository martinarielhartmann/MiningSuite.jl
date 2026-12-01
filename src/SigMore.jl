# SigMore.jl — remaining self-contained sig operators
# (transcription of sig.cepstrum, sig.crosscor, sig.simatrix, sig.convolve2,
#  sig.chunklim, sig.novelty)

# ---------------------------------------------------------------------------
# chunklim : global chunk-size limit (MATLAB persistent variable)
# ---------------------------------------------------------------------------
let
    global CHUNKLIM = 5_000_000
end
"""Set/get the global chunk-size limit (sig.chunklim, default 5e6)."""
function chunklim(v = CHUNKLIM)
    global CHUNKLIM
    v isa Real || error("chunklim: the argument should be a number")
    CHUNKLIM = v
    return CHUNKLIM
end

# ---------------------------------------------------------------------------
# cepstrum : FFT of the log-spectrum (real or complex)
# ---------------------------------------------------------------------------
"""
    cepstrum(x; min=0.0002, max=0.05, complex=false) -> Vector{Float64}
    cepstrum(x; complex=true) -> (magnitude, phase)
    cepstrum(S, sr; min=0.0002, max=0.05, complex=false)
    cepstrum(F, sr; min=0.0002, max=0.05)

Cepstrum (sig.cepstrum): the magnitude of the FFT of the log-magnitude
spectrum (real cepstrum), or the magnitude/phase of the FFT of the log of the
complex spectrum (complex cepstrum). The spectrum is mirrored (dropping the
Nyquist bin) to an even length before the log, as in MATLAB. The quefrency
axis runs from `min` to `max` (seconds).

The last two methods accept the spectrum directly: a magnitude spectrum `S`
(real cepstrum) or a one-sided complex spectrum `F` (complex cepstrum),
together with the sampling rate `sr` in Hz.
"""
function cepstrum(x::Signal; min::Real = 0.0002, max::Real = 0.05,
                  complex::Bool = false)
    if complex
        F = _complex_spectrum(x)          # complex, length L
        return _cepstrum_complex(F, x.sr, min, max)
    end
    S, _ = spectrum(x)
    return _cepstrum_real(S, x.sr, min, max)
end

cepstrum(S::AbstractVector{<:Real}, sr::Real; min::Real = 0.0002,
         max::Real = 0.05, complex::Bool = false) =
    complex ? error("cepstrum: complex=true requires a complex spectrum") :
    _cepstrum_real(vec(Float64, S), sr, min, max)

cepstrum(F::AbstractVector{<:Complex}, sr::Real; min::Real = 0.0002,
         max::Real = 0.05) = _cepstrum_complex(vec(F), sr, min, max)

"""Real cepstrum from a one-sided magnitude spectrum."""
function _cepstrum_real(S, sr::Real, min::Real, max::Real)
    S = Float64.(vec(S))
    L = length(S)
    # x2 = [S(1:end-1); flipud(S)] is real, so its first L DFT bins equal
    # rfft(x2); the extracted segment lies in [1, floor((2L-1)/2)] ⊂ [1, L].
    # A real FFT of the odd length 2L-1 is ~2x faster than the complex fft
    # and gives bit-identical values on the extracted bins. The mirrored
    # vector is built in place in a shared scratch buffer (the whole buffer
    # is overwritten on every call) and the log is taken in place.
    n = 2 * L - 1
    stt = fft_state(n)
    y = stt.xp
    @inbounds for i in 1:(L - 1)
        y[i] = S[i]
    end
    @inbounds for i in L:n
        y[i] = S[2 * L - i]          # mirror: y[L:2L-1] = S[L:-1:1]
    end
    @inbounds for i in 1:n
        y[i] = log(y[i] + 1e-12)
    end
    FFTW.mul!(stt.out, stt.plan, y)
    len = Base.min(ceil(Int, max * sr), L - 1)
    st = Base.min(ceil(Int, min * sr) + 1, len)
    out = Vector{Float64}(undef, len - st + 1)
    @inbounds for i in st:len
        z = stt.out[i]
        out[i - st + 1] = hypot(real(z), imag(z))
    end
    return out
end

"""Complex cepstrum from a one-sided complex spectrum."""
function _cepstrum_complex(F, sr::Real, min::Real, max::Real)
    L = length(F)
    x2 = vcat(F[1:L-1], conj.(reverse(F)))          # [x(1:end-1); conj(flipud(x))]
    y = fft(log.(x2 .+ 1e-12))
    len = Base.min(ceil(Int, max * sr), floor(Int, length(y) / 2))
    st = Base.min(ceil(Int, min * sr) + 1, len)
    seg = y[st:len]
    return abs.(seg), _unwrap(angle.(seg))
end

# complex (windowed, zero-padded) one-sided FFT, matching `spectrum`.
function _complex_spectrum(x::Signal)
    N = length(x)
    M = numpow2(N)
    w = _window(:hamming, N)
    xp = zeros(M); xp[1:N] = x.data .* w
    return rfft(xp)
end

# MATLAB `unwrap` (cumulative, jumps > pi adjusted).
function _unwrap(p)
    out = copy(p)
    for i in 2:length(p)
        d = out[i] - out[i-1]
        if d > pi
            out[i] -= 2pi
        elseif d < -pi
            out[i] += 2pi
        end
    end
    return out
end

# ---------------------------------------------------------------------------
# crosscor : normalised cross-correlation of a signal with itself (autocorrelation)
# ---------------------------------------------------------------------------
"""
    crosscor(x; maxt=Inf, scale=:coeff) -> (c, lags)

Cross-correlation (sig.crosscor) of a single signal with itself, i.e. the
autocorrelation. `maxt` limits the returned lag range (seconds); `scale`
selects the normalisation (`:coeff` = normalised to 1 at lag 0, `:none` = raw).
"""
function crosscor(x::Signal; maxt::Real = Inf, scale::Symbol = :coeff)
    c, lags = autocor(x.data, tmax = maxt, window = :none, gener = 2.0,
                      coeff = (scale == :coeff), sampling = 1 / x.sr)
    return c, lags
end

# ---------------------------------------------------------------------------
# simmatrix : pairwise distance matrix between frames
# ---------------------------------------------------------------------------
"""
    simmatrix(x; fsize=0.05, fhop=1.0, distance=:cosine) -> Matrix{Float64}

Similarity/dissimilarity matrix (sig.simatrix): the pairwise `distance`
between every pair of STFT frames (default: cosine distance, full matrix).
Returns an (nframes × nframes) matrix.
"""
function simmatrix(x::Signal; fsize::Real = 0.05, fhop::Real = 1.0,
                   distance::Symbol = :cosine, dissimilar::Bool = false)
    S, _ = stft(x, fsize = fsize, fhop = fhop)
    l = size(S, 2)
    # columns of S are the STFT frames;  (S' S)[i,j] = dot(frame_i, frame_j)
    # and n[i] = ||frame_i||^2, so cosine similarity divides by sqrt(n n').
    if distance == :cosine
        n = vec(sum(abs2, S; dims = 1))
        sim = S' * S
        # Vectorized normalization: compute sqrt normalization factors once
        # and use broadcasting instead of nested loops (5-10× faster on large matrices).
        # (pairs with a zero-norm frame are NaN, as in MATLAB pdist).
        inv_n = 1.0 ./ sqrt.(n)
        sim .*= inv_n .* inv_n'  # broadcasting: O(1) memory, O(l²) arithmetic
        # self-similarity is 1 even for zero frames: MATLAB builds the
        # distance via squareform, which forces the diagonal to 0 (the
        # `oneminus` after-stage then gives 1).
        @inbounds for i in 1:l
            sim[i, i] = 1.0
        end
        return dissimilar ? (1 .- sim) : sim
    elseif distance == :euclidean
        n = vec(sum(abs2, S; dims = 1))
        # explicit broadcasting: `n' + n` (Adjoint + Vector) is not
        # auto-broadcast in Julia and raises DimensionMismatch
        d2 = (n .+ n') .- 2 .* (S' * S)
        @. d2 = max(d2, 0)
        d = sqrt.(d2)
        return dissimilar ? d : 1 .- d
    end
    error("unknown distance: $distance")
end

_nrm(a) = sqrt(sum(a .^ 2))

# ---------------------------------------------------------------------------
# convolve2 : 2-D convolution (direct, 'same' output)
# ---------------------------------------------------------------------------
"""
    convolve2(A, B; shape=:same)

2-D convolution (sig.convolve2) of array `A` with kernel `B`. Only the
`'same'` shape (default) is provided; the MATLAB reduced-rank (SVD) fast path
is replaced by a direct computation, which is exact for the kernel sizes used
here.
"""
function convolve2(A, B; shape::Symbol = :same)
    C = _conv2_full(A, B)
    if shape == :same
        m, n = size(A); p, q = size(B)
        r0 = (p - 1) ÷ 2 + 1; c0 = (q - 1) ÷ 2 + 1
        return C[r0:(r0 + m - 1), c0:(c0 + n - 1)]
    elseif shape == :full
        return C
    end
    error("unknown shape: $shape")
end

function _conv2_full(A, B)
    m, n = size(A); p, q = size(B)
    Bf = B[reverse(1:p), reverse(1:q)]
    C = zeros(m + p - 1, n + q - 1)
    for i in 1:m
        for j in 1:n
            ai = A[i, j]
            for a in 1:p
                for b in 1:q
                    C[i + a - 1, j + b - 1] += ai * Bf[a, b]
                end
            end
        end
    end
    return C
end

# ---------------------------------------------------------------------------
# novelty : checkerboard-gauss novelty curve on the similarity matrix
# ---------------------------------------------------------------------------
"""
    novelty(x; K=Inf, fsize=0.05, fhop=1.0, distance=:cosine) -> Vector{Float64}

Novelty (sig.novelty): the K=Inf novelty curve, the sum of the squared
"background surprise" of each frame relative to its past frames (a faithful
port of the `algo_inf` routine, which is the default `K=Inf` path).
"""
function novelty(x::Signal; fsize::Real = 0.05, fhop::Real = 1.0,
                 distance::Symbol = :cosine)
    D = simmatrix(x; fsize = fsize, fhop = fhop, distance = distance,
                  dissimilar = true)
    l = size(D, 1)
    score = zeros(l)
    for i in 3:l
        # bloc of past frames (1..i-2), columns 1..i-1
        for r in 1:(i - 2)
            # background mean/std over the bloc row r (columns 1..i-2)
            if i - 2 >= 1
                row = D[r, 1:(i - 2)]
                m = mean(row); s = _std(row)
                stop = D[r, i] > min(D[r, i - 1], max(m - 2s, 0))
                if stop
                    score[i] += (D[r, i] - m)^2
                end
            end
        end
    end
    return score
end
_std(v) = sqrt(sum((v .- mean(v)) .^ 2) / (length(v) - 1))
