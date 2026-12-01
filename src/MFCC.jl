# MFCC.jl — Mel-frequency cepstral coefficients

"""
    mel_spectrum(x::Signal; nbbands=40, window=:hamming) -> (M, f)

Mel-scaled log-energy spectrum of the whole signal (MiningSuite
`aud.spectrum(..., 'Mel', 'log')`): full FFT → triangular mel filterbank
(`weights * S + 1e-16`) → `log10(· + 1e-16)`. Returns the mel bands `M`
(nbbands × 1) and the FFT frequency axis `f`.
"""
function mel_spectrum(x::Signal; nbbands::Integer = 40, window::Symbol = :hamming)
    S, f = spectrum(x; window = window)
    W = mel_weights(f; nbbands = nbbands)
    M = W * S .+ 1e-16          # band energies
    M = log10.(M .+ 1e-16)     # log
    return M, f
end

"""
    mfcc_delta(C, delta, radius=2) -> C'

MiningSuite `aud.mfcc` `delta_algo` (HTK-style derivative): applied
`delta` times to the coefficient matrix `C` (ncoef × nframes). Each pass:
`y[:,t] = sum_{i=1}^{M} i*(x[:,t+M+i] - x[:,t+M-i]) / (2*sum(i^2))` with
`M = radius`. Returns fewer columns (`nframes - 2*M` per pass); empty when
not enough frames.
"""
function mfcc_delta(C::AbstractMatrix{<:Real}, delta::Integer, radius::Integer = 2)
    M = radius
    x = C
    for j in 1:delta
        nc = size(x, 2) - 2 * M
        if nc <= 0
            return zeros(size(x, 1), 0)
        end
        y = zeros(size(x, 1), nc)
        for i in 1:M
            y .+= i * (x[:, (M+i+1):(M+i+nc)] .- x[:, (M-i+1):(M-i+nc)])
        end
        x = y / 2 / sum((1:M) .^ 2)
    end
    return x
end

"""
    mfcc(x::Signal; nbbands=40, rank=1:13, frame=0, delta=0, radius=2,
         window=:hamming, fsize=0.05, fhop=0.5) -> C

Mel-frequency cepstral coefficients (MiningSuite `aud.mfcc`): the orthonormal
DCT-II of the mel log-spectrum. `rank` selects the coefficients to return
(default `1:13`); `frame=1` computes per-frame MFCCs (`fsize` s, hop `fhop`,
0.05/0.5 by default); `delta` applies the HTK delta derivative `delta` times
(radius `radius`). Returns `length(rank) × (frame ? nframes' : 1)`.
"""
function mfcc(x::Signal; nbbands::Integer = 40, rank::AbstractVector = 1:13,
              frame::Integer = 0, delta::Integer = 0, radius::Integer = 2,
              window::Symbol = :hamming, fsize::Real = 0.05, fhop::Real = 0.5)
    M = aud_spectrum(x; band = :Mel, nbbands = nbbands, log = 1, frame = frame,
                     fsize = fsize, fhop = fhop)
    N = size(M, 1)                     # number of bands
    nfr = size(M, 2)
    scale = 1 / sqrt(N / 2)
    n = 0:(N-1)
    # DCT-II rows as a constant matrix: C = R * M (one GEMM instead of
    # per-coefficient per-frame dot products)
    R = Matrix{Float64}(undef, length(rank), N)
    @inbounds for (i, k) in enumerate(rank)
        row = scale * cos.(k * (2n .+ 1) * pi / (2N))
        if k == 0
            row = row * sqrt(2) / 2
        end
        R[i, :] = row
    end
    C = R * M
    if delta > 0
        C = mfcc_delta(C, delta, radius)
    end
    return C
end
