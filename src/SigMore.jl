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
    _cepstrum_real(S isa Vector{Float64} ? S : Float64.(vec(S)), sr, min, max)

cepstrum(F::AbstractVector{<:Complex}, sr::Real; min::Real = 0.0002,
         max::Real = 0.05) = _cepstrum_complex(vec(F), sr, min, max)

"""Real cepstrum from a one-sided magnitude spectrum."""
function _cepstrum_real(S, sr::Real, min::Real, max::Real)
    S = S isa Vector{Float64} ? S : Float64.(vec(S))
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
    # MATLAB: `start = ceil(min*sr)+1` is NOT clamped to `len`, so
    # `y(start:len)` is empty when `min >= max`.
    st = Base.max(1, ceil(Int, min * sr) + 1)
    out_len = Base.max(0, len - st + 1)
    
    if out_len == 0
        return Float64[]
    end
    
    out = Vector{Float64}(undef, out_len)
    @inbounds for i in st:len
        z = stt.out[i]
        out[i - st + 1] = hypot(real(z), imag(z))
    end
    return out
end

"""Complex cepstrum from a one-sided complex spectrum."""
function _cepstrum_complex(F, sr::Real, min::Real, max::Real)
    L = length(F)
    # Build mirrored complex spectrum efficiently
    n = 2 * L - 1
    x2 = Vector{Complex{Float64}}(undef, n)
    
    # First L-1 elements: F[1:L-1]
    @inbounds for i in 1:(L-1)
        x2[i] = F[i]
    end
    
    # Remaining elements: conj(reverse(F)) = conj(F[L:-1:1])
    @inbounds for i in 1:L
        x2[L - 1 + i] = conj(F[L - i + 1])
    end
    
    # Apply log in-place
    @inbounds for i in 1:n
        x2[i] = log(x2[i] + 1e-12)
    end
    
    # Compute FFT
    y = fft(x2)
    
    len = Base.min(ceil(Int, max * sr), floor(Int, length(y) / 2))
    # MATLAB: `start` is not clamped to `len` (empty when `min >= max`).
    st = Base.max(1, ceil(Int, min * sr) + 1)
    
    out_len = Base.max(0, len - st + 1)
    if out_len == 0
        return Float64[], Float64[]
    end
    
    # Compute magnitude and phase without intermediate allocations
    mag = Vector{Float64}(undef, out_len)
    phase = Vector{Float64}(undef, out_len)
    
    @inbounds for i in st:len
        z = y[i]
        mag[i - st + 1] = hypot(real(z), imag(z))
        phase[i - st + 1] = atan(imag(z), real(z))
    end
    
    # Unwrap phase in-place
    @inbounds for i in 2:out_len
        d = phase[i] - phase[i-1]
        if d > pi
            phase[i] -= 2pi
        elseif d < -pi
            phase[i] += 2pi
        end
    end
    
    return mag, phase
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
# Optimized to work with pre-computed phases instead of angle.
function _unwrap_phase(phase::Vector{Float64})
    # Already unwrapped in _cepstrum_complex, this is kept for compatibility
    return phase
end

# ---------------------------------------------------------------------------
# crosscor : normalised cross-correlation of a signal with itself (autocorrelation)
# ---------------------------------------------------------------------------
"""
    crosscor(x; maxt=Inf, scale=:coeff, hwr=false) -> (c, lags)

Cross-correlation (sig.crosscor) of a single signal with itself, i.e. the
autocorrelation. `maxt` limits the returned lag range (seconds); `scale`
selects the normalisation (`:coeff` = normalised to 1 at lag 0, `:none` = raw);
`hwr` applies half-wave rectification (maximum with zero) to the result.
"""
function crosscor(x::Signal; maxt::Real = Inf, scale::Symbol = :coeff, hwr::Bool = false)
    c, lags = autocor(x.data, tmax = maxt, window = :none, gener = 2.0,
                      coeff = (scale == :coeff), sampling = 1 / x.sr)
    if hwr
        # In-place half-wave rectification
        @inbounds for i in eachindex(c)
            if c[i] < 0
                c[i] = 0.0
            end
        end
    end
    return c, lags
end

# ---------------------------------------------------------------------------
# simmatrix : pairwise distance / similarity matrix between frames
# ---------------------------------------------------------------------------
"""
    simmatrix(x; fsize=0.05, fhop=1.0, distance=:cosine, K=Inf,
              view=:standard, half=false, dissimilar=false, simf="oneminus")
              -> Matrix{Float64}

Core of `sig.simatrix`: the pairwise dissimilarity between STFT frames, with
the MATLAB layout options:

* `distance` — `:cosine` (default), `:euclidean`, `:cityblock`,
  `:correlation`, `:chebychev`, `:hamming`, `:jaccard` or `:spearman`
  (the `pdist` metrics).
* `K` (`Width`) — `Inf` (full matrix, default) or a positive number; a finite
  `K` keeps only a band of half-width `floor(K/2)` around the diagonal,
  tapered with the second half of a Hanning window (Standard view).
* `view` — `:standard` (full `l×l` matrix, default) or `:timelag`
  (`(2l-1)×l`, or `lK×l`, NaN-paged offset matrix, row `hK` = lag 0).
* `half` — keep the upper triangle only (Standard) / one side (TimeLag,
  where it also reduces the width to `l` when `K=Inf`).
* `dissimilar` — return the raw distance (`true`) or apply `simf` (`false`).
* `simf` (`Similarity`) — `"oneminus"` (default, `1-d`), `"exponential"`
  (`(exp(-d)-exp(-1))/(1-exp(-1))`), or any univariate `Function`.

Returns the dissimilarity matrix when `dissimilar=true`, otherwise the
similarity matrix after applying `simf`.
"""
function simmatrix(x::Signal; fsize::Real = 0.05, fhop::Real = 1.0,
                   distance::Symbol = :cosine, K::Real = Inf,
                   view::Symbol = :standard, half::Bool = false,
                   dissimilar::Bool = false, simf = "oneminus")
    S, _ = stft(x, fsize = fsize, fhop = fhop)
    return _simmatrix_core(S; distance = distance, K = K, view = view,
                           half = half, dissimilar = dissimilar, simf = simf)
end

"""
    simmatrix(V; distance=:cosine, K=Inf, view=:standard, half=false,
              dissimilar=false, simf="oneminus") -> Matrix{Float64}

Matrix-level core: the columns of `V` are the frames. This mirrors MATLAB's
ability to feed a `sig.Simatrix` back into `sig.simatrix` (re-application).
"""
simmatrix(V::AbstractMatrix; kwargs...) = _simmatrix_core(V; kwargs...)

# -- internal core ------------------------------------------------------------

function _simmatrix_core(V; distance::Symbol = :cosine, K::Real = Inf,
                         view::Symbol = :standard, half::Bool = false,
                         dissimilar::Bool = false, simf = "oneminus")
    # MATLAB `pdist`/`simatrix` accepts any numeric frame matrix; work in
    # Float64 (the full Gram path and `_simmatrix_normalize` assume it —
    # in-place normalisation of an integer matrix throws an InexactError).
    V = eltype(V) == Float64 ? V : Matrix{Float64}(V)
    D = _simmatrix_distance(V, distance, K, view, half)
    return _simmatrix_simf(D, dissimilar, simf)
end

"""Pairwise dissimilarity matrix between the columns of `V` (frames), laid
out per `view`/`half`/`K`, mirroring the MATLAB `algo` routine."""
function _simmatrix_distance(V, distance, K, view, half)
    l = size(V, 2)
    is_tl = (view == :timelag)
    lK = isinf(K) ? Inf : 2 * floor(Int, K / 2) + 1
    if isinf(lK) && !is_tl
        # full matrix (the squareform/pdist path)
        D = _simmatrix_full(V, distance)
        if half
            @inbounds for i in 1:l
                for r in (i + 1):l
                    D[r, i] = 0
                end
            end
        end
        return D
    end
    # manual path: finite-K Standard (banded) or any TimeLag.  For cosine the
    # columns are pre-normalised (zero-norm columns are left as is), exactly
    # like the MATLAB `manually = 1` branch.
    if distance == :cosine
        Vm = _simmatrix_normalize(V)
    else
        Vm = V
    end
    return is_tl ? _simmatrix_timelag(Vm, distance, lK, l, half) :
                  _simmatrix_banded(Vm, distance, lK, l, half)
end

"""Full `l×l` distance matrix (K=Inf Standard view)."""
function _simmatrix_full(V, distance)
    l = size(V, 2)
    if distance == :cosine
        # Gram-matrix cosine (BLAS):  (S'S)[i,j] = dot(frame_i, frame_j) and
        # n[i] = ||frame_i||², so similarity = S'S ./ sqrt(n n').
        n = vec(sum(abs2, V; dims = 1))
        # Compute inverse norms in-place to reduce allocations
        @inbounds for i in eachindex(n)
            n[i] = 1.0 / sqrt(n[i])
        end
        sim = V' * V
        # Apply normalization in-place: sim[i,j] *= n[i] * n[j]
        @inbounds for i in 1:l
            for j in 1:l
                sim[i, j] *= n[i] * n[j]
            end
        end
        # squareform forces the diagonal to 0 (the `oneminus` after-stage then
        # gives 1); zero-norm pairs stay NaN, as in pdist.
        @inbounds for i in 1:l
            sim[i, i] = 1.0
        end
        # Apply 1 - sim in-place
        @. sim = 1.0 - sim
        return sim
    end
    # Generic symmetric loop for the remaining pdist metrics, including
    # euclidean.  (The fast d²-`S'S` Gram trick matches MATLAB's euclidean
    # `pdist` to only ~1e-8 via catastrophic cancellation for similar frames;
    # the direct `norm(a-b)` below matches it to machine precision.)
    D = zeros(l, l)
    @inbounds for i in 1:l
        for j in (i + 1):l
            dij = _simdist_pair(view(V, :, i), view(V, :, j), distance)
            D[i, j] = dij
            D[j, i] = dij
        end
    end
    return D
end

"""Distances from column `i` to columns `i..j` (inclusive); length `j-i+1`.
Mirrors the MATLAB manual path (`cosine(vv(:,i), vv(:,i:ij))` or
`squareform(pdist(vv(:,i:ij)', distance))(:,1)`)."""
function _simmatrix_row(V, i, j, distance, d_cache::Union{Vector{Float64}, Nothing} = nothing)
    m = j - i + 1
    d = d_cache !== nothing ? d_cache : Vector{Float64}(undef, m)
    if m > length(d)
        resize!(d, m)
    end
    a = view(V, :, i)
    if distance == :cosine
        # columns are pre-normalised; a zero frame is left unnormalised and
        # yields distance 1, as in the MATLAB manual path.
        @inbounds for k in 1:m
            d[k] = 1 - dot(a, view(V, :, i + k - 1))
        end
    else
        @inbounds for k in 1:m
            d[k] = _simdist_pair(a, view(V, :, i + k - 1), distance)
        end
    end
    return view(d, 1:m)
end

"""TimeLag view: `(lK × l)` (or `(2l-1 × l)` / `(l × l)` when K=Inf) NaN-paged
matrix, row `hK` = lag 0, matching the MATLAB `algo` TimeLag branch."""
function _simmatrix_timelag(V, distance, lK, l, half)
    lK = isinf(lK) ? (half ? l : 2 * l - 1) : lK
    hK = cld(lK, 2)
    D = fill(NaN, lK, l)
    d_cache = Vector{Float64}(undef, lK)  # Reuse buffer across iterations
    @inbounds for i in 1:l
        ij = min(i + lK - 1, l)
        ij == i && continue
        dkij = _simmatrix_row(V, i, ij, distance, d_cache)
        if half
            for j in 1:length(dkij)
                D[j, i + j - 1] = dkij[j]
            end
        else
            for j in 0:(ij - i)
                if hK - j > 0
                    D[hK - j, i] = dkij[j + 1]
                end
                if hK + j <= lK
                    D[hK + j, i + j] = dkij[j + 1]
                end
            end
        end
    end
    return D
end

"""Finite-K Standard view: a Hanning-tapered band of half-width `hK-1`
around the diagonal (the MATLAB branch, with its undefined-`g` typo fixed)."""
function _simmatrix_banded(V, distance, lK, l, half)
    hK = cld(lK, 2)
    win = _matlab_hann2ndhalf(lK)
    D = zeros(l, l)
    d_cache = Vector{Float64}(undef, hK)  # Reuse buffer
    @inbounds for i in 1:l
        j = min(i + hK - 1, l)
        j == i && continue
        dkij = _simmatrix_row(V, i, j, distance, d_cache)
        # Multiply by window in-place
        for k in eachindex(dkij)
            D[i, i + k - 1] = dkij[k] * win[k]
            if !half
                D[i + k - 1, i] = dkij[k] * win[k]
            end
        end
    end
    return D
end

"""Pre-normalise the columns (unit norm), leaving zero-norm columns as is —
the MATLAB manual-path cosine preparation."""
function _simmatrix_normalize(V)
    # Optimize for common case: avoid copy if not needed, use in-place division
    W = V isa Matrix ? copy(V) : convert(Matrix{Float64}, V)
    @inbounds for i in axes(W, 2)
        nm = _nrm(view(W, :, i))
        if !isnan(nm) && nm > 0
            # In-place normalization (explicit loop: `@.` with a `view` LHS
            # expands to an undefined local `view` in this Julia build)
            for r in axes(W, 1)
                W[r, i] = W[r, i] / nm
            end
        end
    end
    return W
end

"""Second half (from the centre) of MATLAB R2026a's `hanning(lK)` —
`0.5 - 0.5*cos(2π·j/(lK+1))` for `j = hK..lK`.  Length `hK`; `win[1] = 1`."""
function _matlab_hann2ndhalf(lK)
    hK = cld(lK, 2)
    win = Vector{Float64}(undef, hK)
    @inbounds for k in 1:hK
        win[k] = 0.5 - 0.5 * cos(2pi * (hK + k - 1) / (lK + 1))
    end
    return win
end

"""`pdist`-compatible distance between two frame vectors (columns).  Matches
MATLAB `pdist` semantics, including `NaN` for degenerate inputs."""
function _simdist_pair(a, b, metric)
    if metric == :cosine
        na = _nrm(a)
        nb = _nrm(b)
        (na == 0 || nb == 0) && return 1.0
        return 1 - dot(a, b) / (na * nb)
    elseif metric == :euclidean
        # Compute ||a - b|| without allocating temporary
        s = 0.0
        @inbounds for i in eachindex(a)
            d = a[i] - b[i]
            s += d * d
        end
        return sqrt(s)
    elseif metric == :cityblock
        # Sum of absolute differences
        s = 0.0
        @inbounds for i in eachindex(a)
            s += abs(a[i] - b[i])
        end
        return s
    elseif metric == :chebychev
        # Maximum absolute difference
        m = 0.0
        @inbounds for i in eachindex(a)
            m = max(m, abs(a[i] - b[i]))
        end
        return m
    elseif metric == :correlation
        return 1 - _sim_pearson(a, b)
    elseif metric == :hamming
        s = 0
        @inbounds for i in eachindex(a)
            s += (a[i] != b[i]) ? 1 : 0
        end
        return s / length(a)
    elseif metric == :jaccard
        # MATLAB pdist2 `jac`: fraction of the union support (positions where
        # either value is nonzero) whose values differ; NaN for the empty
        # support (and when either observation contains a NaN).
        if any(isnan, a) || any(isnan, b)
            return NaN
        end
        num = 0
        den = 0
        @inbounds for i in eachindex(a)
            if a[i] != 0 || b[i] != 0
                den += 1
                a[i] != b[i] && (num += 1)
            end
        end
        den == 0 && return NaN
        return num / den
    elseif metric == :spearman
        return 1 - _sim_pearson(_rankavg(a), _rankavg(b))
    end
    error("simmatrix: unknown distance '$(metric)'")
end

"""Pearson correlation of `a` and `b` (`NaN` if either is constant)."""
function _sim_pearson(a, b)
    am = a .- mean(a)
    bm = b .- mean(b)
    den = sqrt(sum(abs2, am) * sum(abs2, bm))
    den == 0 && return NaN
    return dot(am, bm) / den
end

"""1-based ranks of `a`, ties given the mean of their ordinal ranks
(MATLAB `rank` convention, used by `pdist`'s spearman)."""
function _rankavg(a)
    n = length(a)
    order = sortperm(a)
    r = Vector{Float64}(undef, n)
    i = 1
    while i <= n
        j = i
        while j < n && a[order[j + 1]] == a[order[i]]
            j += 1
        end
        avg = (i + j) / 2
        @inbounds for k in i:j
            r[order[k]] = avg
        end
        i = j + 1
    end
    return r
end

"""The `after` stage: raw distance (`dissimilar`) or the element-wise
similarity function `simf` applied to the distance."""
function _simmatrix_simf(D, dissimilar, simf)
    dissimilar && return D
    if simf isa Function
        return simf.(D)
    end
    name = lowercase(string(simf))
    if name == "similarity"
        name = "oneminus"
    end
    if name == "oneminus"
        return 1 .- D
    elseif name == "exponential"
        e1 = exp(-1.0)
        return (exp.(.-D) .- e1) ./ (1 - e1)
    end
    error("simmatrix: unknown Similarity function '$(simf)' " *
          "(supported: 'oneminus', 'exponential', or a Function)")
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
    # 1-D inputs follow MATLAB `conv2` semantics: `A` a column vector, the
    # kernel `B` a row vector (`1:n` is 1×n in MATLAB).
    A = A isa AbstractVector ? reshape(A, :, 1) : A
    B = B isa AbstractVector ? reshape(B, 1, :) : B
    C = _conv2_full(A, B)
    if shape == :same
        m, n = size(A); p, q = size(B)
        # MATLAB `conv2(..., 'same')` offset: `n÷2+1` (for even kernel sizes
        # this differs from `(n-1)÷2+1`; verified against R2026a with a 1×2
        # kernel, where the crop starts at column 2 of the full output).
        r0 = p ÷ 2 + 1; c0 = q ÷ 2 + 1
        return C[r0:(r0 + m - 1), c0:(c0 + n - 1)]
    elseif shape == :full
        return C
    end
    error("unknown shape: $shape")
end

function _conv2_full(A, B)
    # 1-D kernels are row vectors (MATLAB `1:n` is 1×n)
    B = B isa AbstractVector ? reshape(B, 1, :) : B
    m, n = size(A); p, q = size(B)
    # Direct 2-D convolution: C[i+a-1, j+b-1] += A[i,j]*B[a,b] is exactly
    # `conv2(A, B, 'full')` (verified against MATLAB R2026a, incl. even
    # kernel sizes).  Flipping B here (as an FFT-style pre-step) would turn
    # the result into a cross-correlation.
    C = zeros(m + p - 1, n + q - 1)
    for i in 1:m
        for j in 1:n
            ai = A[i, j]
            for a in 1:p
                for b in 1:q
                    C[i + a - 1, j + b - 1] += ai * B[a, b]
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
    novelty(x; fsize=0.05, fhop=1.0, distance=:cosine, K=Inf,
            simf="exponential", view=:standard, half=true, normal=true) -> Vector{Float64}

Novelty (sig.novelty): faithful port of MATLAB's `sig.novelty`.

The frame similarity matrix is built with `simmatrix` using the given `simf`
(default `"exponential"`, the MATLAB novelty default) and passed to the
scoring routine:

* `K = Inf` (default): the `algo_inf` routine — for each frame, the sum of
  positive "background surprise" differences over its past frames (lower
  triangular similarity matrix).
* `K < Inf`: the `algo_K` routine — MATLAB forces `half = false` and the
  `:standard` view to `:timelag`; the score is a checkerboard-gauss
  convolution of the normalised TimeLag similarity, with rows outside the
  active region padded with `NaN`.
* `normal` — kept for API compatibility; a no-op, matching the MATLAB
  implementation (whose `after` routine is empty).

Verified against MATLAB R2026a (chord: K=Inf and K=7).
"""
function novelty(x::Signal; fsize::Real = 0.05, fhop::Real = 1.0,
                 distance::Symbol = :cosine, K::Real = Inf,
                 simf = "exponential", view::Symbol = :standard,
                 half::Bool = true, normal::Bool = true)
    # MATLAB `novelty.init`: finite K forces half=0 and Standard→TimeLag
    if !isinf(K)
        half = false
        view = view == :standard ? :timelag : view
    end
    D = simmatrix(x; fsize = fsize, fhop = fhop, distance = distance,
                  dissimilar = false, K = K, view = view,
                  half = half, simf = simf)
    if isinf(K)
        score = _algo_inf(D)
    else
        # MATLAB: `cgs = min(K, x.diagwidth)`; with `diagwidth = 2*floor(K/2)+1
        # >= K` this is `K` itself (integer K).
        cgs = floor(Int, K)
        cg = _checkergauss(cgs, view) / cgs
        score = _algo_K(D, cg)
    end
    # `normal` is a no-op, as in MATLAB (the `after` routine is empty).
    return score
end

# MATLAB `checkergauss` (novelty.m): checkerboard-modulated 2-D gaussian.
# Note: MATLAB declares `y = zeros(2*N, N)` but the loop runs `i = 1:2*N+1`,
# so indexed assignment auto-expands the result to `(2N+1) x N`.
function _checkergauss(N::Int, transf::Symbol)
    hN = (N - 1) / 2 + 1
    if transf == :timelag || transf == :standard
        y = zeros(2 * N + 1, N)
        for j in 1:N
            for i in 1:(2 * N + 1)
                g = exp(-((((i - N) - (j - hN)) / hN)^2 + ((j - hN) / hN)^2) * 4)
                if xor(j > hN, j - hN > i - N)
                    y[i, j] = -g
                elseif j > hN + i || j - hN < i - 2 * N
                    y[i, j] = 0.0
                else
                    y[i, j] = g
                end
            end
        end
        return y
    else  # Horizontal
        y = zeros(N, N)
        for i in 1:N
            for j in 1:N
                g = exp(-(((i - hN) / hN)^2 + ((j - hN) / hN)^2) * 4)
                if xor(j - hN > floor((i - hN) / 2), j - hN > floor((hN - i) / 2))
                    y[i, j] = -g
                else
                    y[i, j] = g
                end
            end
        end
        return y
    end
end

# MATLAB `algo_inf` (novelty.m): background-surprise novelty, K = Inf path.
function _algo_inf(x::AbstractMatrix{<:Real})
    l = size(x, 2)
    score = zeros(l)
    for i in 3:l
        # `bloc(r, :)` = `x[i-1-r, 1:i-1]` for r = 1..(i-2): the past rows in
        # reverse order, truncated before the current frame.
        stopidx = Int[]
        for r in 1:(i - 2)
            k = i - 1 - r
            row = view(x, k, 1:i - 1)
            m = mean(row)
            sd = _std(row)
            mn = minimum(row)
            thr = min(x[k, i - 1], max(m - 2 * sd, mn))
            if x[k, i] > thr
                push!(stopidx, r)
            end
        end
        stop = 0
        if length(stopidx) < 2
            stop = i - 1
        else
            stop2 = vcat(stopidx, stopidx[end] + 1)
            stopp = 0
            for p in 1:length(stopidx)
                if stop2[p + 1] - stop2[p] == 1 &&
                   (stop2[p + 2] - stop2[p + 1]) == (stop2[p + 1] - stop2[p])
                    stopp = p
                    break
                end
            end
            stop = stopp == 0 ? i - 1 : stop2[stopp]
        end
        # `dist = sum(diff([x(i-stop:i-2, i), x(i-stop:i-2, i-1)], 1, 2))`
        dist = 0.0
        for r in (i - stop):(i - 2)
            dist += x[r, i - 1] - x[r, i]
        end
        score[i] = max(dist, 0.0)
    end
    return score
end

# MATLAB `algo_K` (novelty.m): checkerboard-gauss novelty, finite K path.
# MATLAB `max`/`min` ignore NaN by default.
function _algo_K(x::AbstractMatrix{<:Real}, cg)
    fin = x[.!isnan.(x)]
    ma = maximum(fin)
    mi = minimum(fin)
    x = 2 * (x .- mi) / (ma - mi) .- 1
    x[isnan.(x)] .= 0.0
    cv = convolve2(x, cg)
    nl = size(cv, 1)
    if nl == 0
        @warn "WARNING IN NOVELTY: No frame decomposition. The novelty score cannot be computed."
        return Float64[]
    end
    score = copy(cv[nl ÷ 2, :])
    d = diff(score)
    incr = findall(d .>= 0)
    if !isempty(incr)
        decr = findall(d .<= 0)
        if incr[1] > 1
            score[1:incr[1] - 1] .= NaN
        end
        if !isempty(decr) && decr[end] < length(score)
            r0 = decr[end] + 1
            score[r0:end] .= NaN
        end
        d = diff(score)
        incr = findall(d .>= 0)
        sco2 = score
        if !isempty(incr)
            sco2 = view(sco2, 1:incr[end] + 1)
        end
        decr = findall(d .<= 0)
        if !isempty(decr) && decr[1] > 2
            r0 = decr[1] - 1
            sco2 = view(sco2, r0:length(sco2))
        end
        sco2fin = sco2[.!isnan.(sco2)]
        if !isempty(sco2fin)
            mins = minimum(sco2fin)
            nm = isnan.(score)
            rang = findall(.!nm .& (score .>= mins))
            if !isempty(rang)
                if rang[1] > 1
                    score[1:rang[1] - 1] .= NaN
                end
                if rang[end] < length(score)
                    r0 = rang[end] + 1
                    score[r0:end] .= NaN
                end
            end
        end
    end
    return score
end

_std(v) = sqrt(max(0.0, sum(abs2, v .- mean(v)) / (length(v) - 1)))
