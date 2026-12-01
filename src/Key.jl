# Key.jl — musical key detection (Gomez keystrength + peak picking)

# --- data loading (tab-separated matrices shipped in data/) ----------------

function _readmatrix(path)
    lines = filter(l -> !isempty(strip(l)), readlines(path))
    rows = [split(strip(l), '\t') for l in lines]
    n = length(rows[1])
    M = zeros(length(rows), n)
    for (i, r) in enumerate(rows)
        for j in 1:n
            M[i, j] = parse(Float64, r[j])
        end
    end
    return M
end

# Static package data, parsed once and cached (MATLAB loads these files
# persistently on first use, not on every call).
let
    global GOMEZ_PROFS::Union{Matrix{Float64}, Nothing} = nothing
    global SOM_WEIGHTS::Union{Array{Float64,3}, Nothing} = nothing
end

"""Gomez & Widmer key profiles (24 keys × 12 pitch classes)."""
function gomezprofs()
    if GOMEZ_PROFS === nothing
        global GOMEZ_PROFS
        GOMEZ_PROFS = _readmatrix(joinpath(DATADIR, "gomezprofs.txt"))
    end
    return GOMEZ_PROFS
end

"""KeySOM weights (12 × 36 × 24)."""
function keysom_weights()
    if SOM_WEIGHTS === nothing
        global SOM_WEIGHTS
        SOM_WEIGHTS = reshape(_readmatrix(joinpath(DATADIR, "somw.txt")), 12, 36, 24)
    end
    return SOM_WEIGHTS
end

"""
    keystrength(x; wth=0.5, triangle=false, transpose=0, center=false) -> ks

Keystrength: the 24 Pearson correlations between the L1-normalised wrapped
chromagram and the Gomez & Widmer key profiles. Returns a 24-vector.

Parameters:
* `wth` — weight parameter for chromagram windowing
* `triangle` — use triangular window (Boolean)
* `transpose` — shift pitch by N semitones (Integer)
* `center` — center around C (Boolean)
"""
function keystrength(x::Signal; wth::Real = 0.5, triangle::Bool = false,
                     transpose::Int = 0, center::Bool = false)
    chroma = chromagram_l1(x; wth = wth, triangle = triangle,
                           transpose = transpose, center = center)  # 12
    G = gomezprofs()                               # 24 × 12
    ks = zeros(24)
    for k in 1:24
        ks[k] = _pearson(chroma, G[k, :])
    end
    return ks
end

function _pearson(a, b)
    am, bm = mean(a), mean(b)
    d = 0.0
    @inbounds for i in eachindex(a)
        d += (a[i] - am) * (b[i] - bm)
    end
    va = 0.0; vb = 0.0
    @inbounds for i in eachindex(a)
        va += (a[i] - am)^2
        vb += (b[i] - bm)^2
    end
    den = sqrt(va * vb)
    return den == 0 ? 0.0 : d / den
end

"""
    key(x; contrast=0.1, wth=0.5, triangle=false, transpose=0, center=false) -> (key, clarity, keystrength)

Estimate the musical key: pick the strongest keystrength peak (MiningSuite
`sig.peaks(..., 'Total',1,'Contrast',0.1)`). Returns the key index (1..24;
see `PITCH_NAMES`), its clarity (correlation) and the full keystrength.
"""
function key(x::Signal; contrast::Real = 0.1, wth::Real = 0.5, 
             triangle::Bool = false, transpose::Int = 0, center::Bool = false)
    ks = keystrength(x; wth = wth, triangle = triangle, transpose = transpose, center = center)
    r = peaks(ks; xaxis = 1:24, total = 1, contrast = contrast,
              order = :amplitude, interpol = false)
    if isempty(r.index)
        k = argmax(ks)
        return k, ks[k], ks
    end
    k = r.index[1]
    return k, ks[k], ks
end

"""Human-readable key name (1=C … 12=B, 13=c … 24=b)."""
keyname(k::Integer) = PITCH_NAMES[k]

# --- KeySOM ----------------------------------------------------------------

"""
    keysom(x; wth=0.5, triangle=false, transpose=0, center=false) -> z

Key estimation with the KeySOM self-organising map (port of `mus.keysom`).
For each of the 24 keys and 36 SOM neurons, compute the Pearson correlation
between the (L1-normalised) chromagram and the corresponding SOM weight. Returns
the 24 × 36 activation matrix `z` (`z[key, neuron]`), matching the MATLAB
`Ydata` (24 × nframes × 36) for a whole-signal (single-frame) input.
"""
function keysom(x::Signal; wth::Real = 0.5, triangle::Bool = false,
                transpose::Int = 0, center::Bool = false)
    chroma = chromagram_l1(x; wth = wth, triangle = triangle,
                           transpose = transpose, center = center)   # 12, L1-normalised
    W = keysom_weights()                   # 12 × 36 × 24
    z = zeros(24, 36)
    for ll in 1:24
        for kk in 1:36
            z[ll, kk] = _pearson(chroma, W[:, kk, ll])
        end
    end
    return z
end
