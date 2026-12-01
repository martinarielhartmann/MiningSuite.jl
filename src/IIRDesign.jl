# IIRDesign.jl — faithful port of the MATLAB Signal Processing Toolbox IIR
# machinery used by MiningSuite's filterbank chain:
#   ellip (Orfanidis's exact elliptic design), zp2sos, df2t/df2tsos filtering,
#   butter (lp/hp/bandpass).
#
# The elliptic prototype and its digital transforms reproduce MATLAB
# R2026a's `ellip` output to ~1e-13 (validated against ref/audref/ellipNN).

using LinearAlgebra

# ---------------------------------------------------------------------------
# Jacobi elliptic machinery (Orfanidis, as in the MATLAB toolbox source)
# ---------------------------------------------------------------------------

"""
    landen(k; tol=eps()) -> v

Descending Landen transformation of the elliptic modulus `k`:
`v` is the vector of successively transformed moduli (all < `k`), computed
with `k = (k/(1+sqrt(1-k^2)))^2` until `k <= tol`.
"""
function landen(k::Real; tol::Real = eps())
    if k == 0 || k == 1
        return [k]
    end
    v = Float64[]
    kcur = k
    @inbounds while kcur > tol
        kcur = (kcur / (1 + sqrt(1 - kcur^2)))^2
        push!(v, kcur)
    end
    return v
end

"""
    ellipk_agm(k) -> K

Complete elliptic integral of the first kind K(k), as MATLAB's `ellipk`:
Landen product `prod(1+v)*pi/2` with a log approximation when k is close to 1
(where the AGM loop would stall at a 1-ulp difference).
"""
function ellipk_agm(k::Real)
    kmin = 1e-6
    kmax = sqrt(1 - kmin^2)
    if k == 1
        return Inf
    elseif k > kmax
        kp = sqrt(1 - k^2)
        L = -log(kp / 4)
        return L + (L - 1) * kp^2 / 4
    else
        v = landen(k)
        return prod(1 .+ v) * π / 2
    end
end

"""
    cde(u, k) -> cd(u*K(k), k)   (normalized-argument cd; complex safe)
"""
function cde(u::Number, k::Real)
    v = landen(k)
    w = cos(u * π / 2)
    @inbounds for n in length(v):-1:1
        w = (1 + v[n]) * w / (1 + v[n] * w^2)
    end
    return w
end

"""
    sne(u, k) -> sn(u*K(k), k)   (normalized-argument sn; complex safe)
"""
function sne(u::Number, k::Real)
    v = landen(k)
    w = sin(u * π / 2)
    @inbounds for n in length(v):-1:1
        w = (1 + v[n]) * w / (1 + v[n] * w^2)
    end
    return w
end

"""
    srem(x, y) -> remainder of x/y in (-y/2, y/2]  (MATLAB's srem)
"""
function srem(x::Real, y::Real)
    z = rem(x, y)
    return z - y * sign(z) * (abs(z) > y / 2)
end

"""
    acde(w, k) -> u such that cd(u*K(k), k) = w   (inverse cd; complex safe)
"""
function acde(w::Number, k::Real)
    v = landen(k)
    @inbounds for n in 1:length(v)
        v1 = (n == 1) ? k : v[n - 1]
        w = w / (1 + sqrt(1 - w^2 * v1^2)) * 2 / (1 + v[n])
    end
    u = 2 / π * acos(w)
    K = ellipk_agm(k)
    Kp = ellipk_agm(sqrt(1 - k^2))
    R = Kp / K
    u = srem(real(u), 4) + 1im * srem(imag(u), 2R)
    return u
end

"""
    asne(w, k) -> u such that sn(u*K(k), k) = w   (= 1 - acde(w,k))
"""
function asne(w::Number, k::Real)
    return 1 - acde(w, k)
end

"""
    ellipdeg(n, k1) -> k

Solve the elliptic degree equation (Orfanidis): find the modulus `k` such
that the n-th order elliptic rational function has cross-ratio `k1`.
"""
function ellipdeg(n::Integer, k1::Real)
    L = floor(Int, n / 2)
    ui = (2 * (1:L) .- 1) / n
    if k1 < 1e-6
        # nome-based approximation (ellipdeg2 in the MATLAB source)
        k = k1
        K = ellipk_agm(k)
        Kp = ellipk_agm(sqrt(1 - k^2))
        q = exp(-π * Kp / K)
        q1 = q^(1 / n)
        m = 1:7
        return 4 * sqrt(q1) * ((1 + sum(q1 .^ (m .*(m + 1)))) / (1 + 2 * sum(q1 .^ (m.^2))))^2
    else
        kc = sqrt(1 - k1^2)
        kp = kc^n * prod(sne.(ui, kc))^4
        return sqrt(1 - kp^2)
    end
end

"""
    ellipap2(n, rp, rs) -> (z, p, H0)

Analog lowpass elliptic prototype (Orfanidis's ellipap2):
zeros `z` (2L entries), poles `p` (2L or 2L+1 entries), DC gain factor H0.
Transfer function: H(s) = H0 * [1/(1-s/p0)]^r * Π (1-s/zi)(1-s/ziz)/[(1-s/pi)(1-s/piz)]
"""
function ellipap2(n::Integer, rp::Real, rs::Real)
    Gp = 10^(-rp / 20)
    ep = sqrt(10^(rp / 10) - 1)
    es = sqrt(10^(rs / 10) - 1)
    k1 = ep / es
    k = ellipdeg(n, k1)
    L = floor(Int, n / 2)
    r = n % 2
    ui = (2 * (1:L) .- 1) / n
    zeta_i = cde.(ui, k)
    z = 1im ./ (k * zeta_i)
    v0 = -1im * asne(1im / ep, k1) / n
    p = 1im .* cde.(ui .- 1im * v0, k)
    p0 = 1im * sne(1im * v0, k)
    zfull = vcat(z, conj.(z))
    pfull = vcat(p, conj.(p))
    if r == 1
        pfull = vcat(pfull, [p0])
    end
    H0 = Gp^(1 - r)
    return zfull, pfull, H0
end

# ===========================================================================
# MATLAB-compatible state-space IIR machinery
# Faithful ports of the MATLAB R2026a internals: cplxpair, poly (mtpoly),
# housh, tzreduce, tzero, ss2zp, zp2ss, lp2lp/lp2hp/lp2bp/lp2bs (SS form),
# bilinear (SS form).  ellip/butter are implemented through this state-space
# path, exactly as MATLAB does, which is far more robust for narrow-band
# designs than polynomial root extraction.
# ===========================================================================

"""
    cplxpair(v; tol=nothing) -> v

MATLAB-compatible `cplxpair` (R2026a algorithm):
- real entries (|imag| <= tol*|x|) are sorted ascending and appended last;
- the rest are sorted by real part; maximal groups of values with (nearly)
  identical real parts are processed in order; within a group, values are
  sorted by imaginary part and must form exact conjugate pairs;
- each conjugate pair is emitted as (lower, upper); in a group containing
  several pairs, pairs are ordered by decreasing |imag|.
Default tolerance: 100*eps (relative).  Pass tol=0 for exact matching
(as MATLAB's zp2ss does).
"""
function cplxpair(v::Vector{<:Complex}; tol::Union{Nothing,Real} = nothing)
    isempty(v) && return copy(v)
    tol === nothing && (tol = 100 * eps(Float64))
    n = length(v)
    xc = [Complex{Float64}(x) for x in v]
    out = zeros(Complex{Float64}, n)
    # real entries -> sorted ascending, appended last
    ridx = findall(x -> abs(imag(x)) <= tol * abs(x), xc)
    nr = length(ridx)
    if nr > 0
        reals = sort(real.(xc[ridx]))
        out[n - nr + 1:n] = ComplexF64.(reals)
        xc = [xc[i] for i in eachindex(xc) if !(i in ridx)]
    end
    nc = length(xc)
    if nc > 0
        iseven(nc) || error("cplxpair: complex values not paired")
        ord = sort(1:nc, by = i -> real(xc[i]))
        xc = xc[ord]
        xtemp = real.(xc)
        if any(abs.(xtemp[1:2:nc] .- xtemp[2:2:nc]) .> tol .* abs.(xc[1:2:nc]))
            error("cplxpair: complex values not paired")
        end
        nxt = 1
        while !isempty(xc)
            r0 = real(xc[1])
            gidx = findall(x -> abs(real(x) - r0) <= tol * abs(x), xc)
            nn = length(gidx)
            nn >= 2 || error("cplxpair: complex values not paired")
            g = xc[gidx]
            g = g[sort(1:nn, by = i -> imag(g[i]))]
            imv = imag.(g)
            if any(abs.(imv .+ reverse(imv)) .> tol .* abs.(g))
                error("cplxpair: complex values not paired")
            end
            # emit each conjugate pair as (lower, upper); pairs by |imag| desc
            up = g[nn ÷ 2 + 1:nn]
            prs = [(conj(up[j]), up[j]) for j in 1:(nn ÷ 2)]
            sort!(prs, by = pr -> -abs(imag(pr[2])))
            for (j, pr) in enumerate(prs)
                out[nxt + 2j - 2] = pr[1]
                out[nxt + 2j - 1] = pr[2]
            end
            nxt += nn
            keep = setdiff(1:length(xc), gidx)
            xc = xc[keep]
        end
    end
    return out
end

# MATLAB's poly(): descending coefficients of prod_i (s - r_i)
function mtpoly(r::Vector{<:Complex})
    c = [1.0]
    for ρ in r
        c = _poly_mul(c, [1.0, -ρ])
    end
    return real.(c)
end

# MATLAB's private housh: Householder vector builder
function _housh(u::AbstractVector{T}, j::Integer, heps::Real) where T<:Number
    u = [Complex{Float64}(x) for x in u]
    s = sum(u .* conj.(u))
    alfa = sqrt(real(s))
    if alfa <= heps
        return u, real(s), true
    end
    beta = (sign(u[j]) + (u[j] == 0)) * alfa
    s = 1.0 / (real(s) + real(conj(beta) * u[j]))
    u[j] = u[j] + beta
    return u, s, false
end

# MATLAB's private tzreduce (mechanical port)
function _tzreduce(abcd, m, n, p, Zeps, ro, sigma)
    if norm(abcd[:, 1:m], 1) == 0
        return abcd, 0, n
    end
    Sum2 = zeros(Float64, max(p, m))
    mu = p
    nu = n
    while mu != 0
        ro1 = ro
        mnu = m + nu
        if m != 0
            ro1 = ro1 + 1
            irow = nu
            for icol = 1:sigma-1
                rows = irow .+ (1:ro1)
                dummy, s, _ = _housh(abcd[rows, icol], 1, Zeps)
                abcd[rows, icol:mnu] -= s * dummy * (dummy' * abcd[rows, icol:mnu])
                irow = irow + 1
            end
            if sigma == 0
                sigma = 1
                ro1 = ro1 - 1
            end
            if sigma != m
                Sum2[sigma:m] = sum(real.(abcd[irow+1:irow+ro1, sigma:m] .* conj.(abcd[irow+1:irow+ro1, sigma:m])), dims = 1)[:]
            end
            for icol = sigma:m
                if icol != m
                    ibar = indmax(Sum2[icol:m]) + icol - 1
                    if ibar != icol
                        Sum2[ibar], Sum2[icol] = Sum2[icol], Sum2[ibar]
                        abcd[:, icol], abcd[:, ibar] = abcd[:, ibar], abcd[:, icol]
                    end
                end
                dummy, s, isz = _housh(abcd[irow+1:irow+ro1, icol], 1, Zeps)
                if isz
                    break
                end
                if ro1 == 1
                    return abcd, mu, nu
                end
                abcd[irow+1:irow+ro1, icol:mnu] -= s * dummy * (dummy' * abcd[irow+1:irow+ro1, icol:mnu])
                irow = irow + 1
                ro1 = ro1 - 1
                Sum2[icol:m] -= real.(abcd[irow, icol:m] .* conj.(abcd[irow, icol:m]))
            end
        end
        tau = ro1
        sigma = mu - tau
        if nu <= 0
            return abcd, sigma, 0
        end
        i1 = nu + sigma
        mm1 = m + 1
        n1 = nu
        if tau != 1
            Sum2[1:tau] = sum(real.(abcd[i1+1:i1+tau, mm1:mnu] .* conj.(abcd[i1+1:i1+tau, mm1:mnu])), dims = 2)[:]
        end
        isz = false
        for ro1 = 1:tau
            ro = ro1 - 1
            i = tau - ro
            i2 = i + i1
            if i != 1
                ibar = indmax(Sum2[1:i])
                if ibar != i
                    Sum2[ibar], Sum2[i] = Sum2[i], Sum2[ibar]
                    abcd[i2, mm1:mnu] = abcd[ibar+i1, mm1:mnu]
                    abcd[ibar+i1, mm1:mnu] = abcd[i2, mm1:mnu]
                end
            end
            cols = m .+ (1:n1)
            dummy, s, isz = _housh(vec(abcd[i2, cols]), n1, Zeps)
            if isz
                break
            end
            if n1 != 1
                abcd[1:i2, cols] -= s * (abcd[1:i2, cols] * dummy) * dummy'
                mn1 = m + n1
                abcd[1:n1, 1:mn1] -= s * dummy * (dummy' * abcd[1:n1, 1:mn1])
                Sum2[1:i] -= real.(abcd[i1+1:i1+i, mn1] .* conj.(abcd[i1+1:i1+i, mn1]))'
                mnu = mnu - 1
            end
            n1 = n1 - 1
        end
        if !isz
            ro = tau
        end
        nu = nu - ro
        mu = sigma + ro
        if ro == 0
            return abcd, mu, nu
        end
    end
    return abcd, mu, nu
end

# MATLAB's tzero: transmission zeros and DC gain of a state-space system
function tzero(a::Matrix{<:Real}, b::Matrix{<:Real}, c::Matrix{<:Real}, d::Real)
    nn = size(a, 1)
    pp = size(c, 1)
    mm = size(b, 2)
    issiso = (mm == 1 && pp == 1)
    if isempty(b) && isempty(c)
        return Complex{Float64}[], d
    end
    Zeps = 10 * eps(Float64) * norm(a)
    # bf = [b a; d c]   ((nn+pp) x (mm+nn))
    bf = vcat(hcat(b, a), hcat([d], c))
    bf, mu, nu = _tzreduce(bf, mm, nn, pp, Zeps, pp, 0)
    Rank = mu
    z = Complex{Float64}[]
    gain = NaN
    if nu > 0
        mnu = mm + nu
        numu = nu + mu
        af = zeros(Float64, mnu, numu)
        af[reverse(1:mnu), reverse(1:numu)] = bf[1:numu, 1:mnu]'
        mm2 = mm
        if mu != mm
            pp2 = mm; nn2 = nu; mm2 = mu
            af, mu, nu = _tzreduce(af, mm2, nn2, pp2, Zeps, pp2 - mm2, mm2)
            mnu = mm2 + nu
        end
        if nu > 0
            bf[1:nu, 1:mnu] = hcat(zeros(Float64, nu, mm2), Matrix{Float64}(I, nu, nu))
            if Rank != 0
                nu1 = nu + 1
                i1 = nu + mu
                i0 = mm2
                for i in 1:mm2
                    i0 = i0 - 1
                    cols = i0 .+ (1:nu1)
                    dummy, s, _ = _housh(vec(af[i1, cols]), nu1, Zeps)
                    af[1:i1, cols] -= s * (af[1:i1, cols] * dummy) * dummy'
                    bf[1:nu, cols] -= s * (bf[1:nu, cols] * dummy) * dummy'
                    i1 = i1 - 1
                end
            end
            z = collect(ComplexF64, eigvals(af[1:nu, 1:nu], bf[1:nu, 1:nu]))
        end
    end
    if issiso
        if nu == nn
            gain = bf[nu + 1, 1]
        else
            gain = bf[nu + 1, 1] * prod(diag(bf[nu+2:nn+1, nu+2:nn+1]))
        end
    end
    return z, gain
end

# MATLAB's ss2zp: poles via eig, zeros + gain via tzero
function ss2zp(a::Matrix{<:Real}, b::Matrix{<:Real}, c::Matrix{<:Real}, d::Real)
    p = collect(ComplexF64, eigvals(a))
    z, k = tzero(a, b, c, d)
    return z, p, k
end

# MATLAB's zp2ss: cascade of second-order (and first-order) sections
function zp2ss(z::Vector{<:Complex}, p::Vector{<:Complex}, k::Real)
    z = [Complex{Float64}(ρ) for ρ in z if isfinite(ρ)]
    p = [Complex{Float64}(ρ) for ρ in p if isfinite(ρ)]
    nz = length(z)
    np = length(p)
    try
        z = cplxpair(z, tol = 0)
        p = cplxpair(p, tol = 0)
    catch
        z = cplxpair(z, tol = 1e6 * nz * norm(z) * eps() + eps())
        p = cplxpair(p, tol = 1e6 * np * norm(p) * eps() + eps())
    end

    # one second-order section helper: balanced canonical form
    function sec2(den, wn)
        t = diagm(0 => [1.0, 1.0 / wn])      # balancing transformation
        a1 = (t \ [-den[2] -den[3]; 1.0 0.0]) * t
        b1 = reshape(t \ [1.0; 0.0], 2, 1)   # Julia 1.13: A\b returns a Vector
        return a1, b1, t
    end

    a = Matrix{Float64}(undef, 0, 0)
    b = zeros(Float64, 0, 1)
    c = ones(Float64, 1, 0)
    d = 1.0

    if mod(np, 2) == 1 && mod(nz, 2) == 1
        a = fill(real(p[np]), 1, 1)                  # 1x1 matrices (not 1-elem Vectors)
        b = fill(1.0, 1, 1)
        c = fill(real(p[np] - z[nz]), 1, 1)
        d = 1.0
        np = np - 1
        nz = nz - 1
    end

    if mod(np, 2) == 1
        a = fill(real(p[np]), 1, 1)
        b = fill(1.0, 1, 1)
        c = fill(1.0, 1, 1)
        d = 0.0
        np = np - 1
    end

    if mod(nz, 2) == 1
        num = real.(mtpoly(z[nz:nz]))
        den = mtpoly(p[np-1:np])
        wn = sqrt(abs(p[np-1]) * abs(p[np]))
        if wn == 0
            wn = 1.0
        end
        a, b, t = sec2(den, wn)
        c = hcat(1.0, num[2]) * t
        d = 0.0
        nz = nz - 1
        np = np - 2
    end

    i = 1
    while i < nz
        num = mtpoly(z[i:i+1])
        den = mtpoly(p[i:i+1])
        wn = sqrt(abs(p[i]) * abs(p[i+1]))
        if wn == 0
            wn = 1.0
        end
        a1, b1, t = sec2(den, wn)
        c1 = hcat(num[2]-den[2], num[3]-den[3]) * t
        d1 = 1.0
        a = [a zeros(size(a, 1), 2); b1 * c a1]
        b = vcat(b, b1 * d)
        c = hcat(d1 * c, c1)
        d = d1 * d
        i = i + 2
    end

    while i < np
        den = mtpoly(p[i:i+1])
        wn = sqrt(abs(p[i]) * abs(p[i+1]))
        if wn == 0
            wn = 1.0
        end
        a1, b1, t = sec2(den, wn)
        c1 = hcat(0.0, 1.0) * t
        d1 = 0.0
        a = [a zeros(size(a, 1), 2); b1 * c a1]
        b = vcat(b, b1 * d)
        c = hcat(d1 * c, c1)
        d = d1 * d
        i = i + 2
    end

    c = c * k
    d = d * k
    return a, b, c, d
end

# MATLAB's analog SS frequency transformations
function lp2lp_ss(a, b, c, d, wo)
    return wo * a, wo * b, c, d
end

function lp2hp_ss(a, b, c, d, wo)
    return wo * inv(a), -wo * reshape(a \ b, size(b, 1), 1), c / a, d - ((c / a) * b)[1]
end

function lp2bp_ss(a, b, c, d, wo, bw)
    q = wo / bw
    n = size(a, 1)
    at = [wo / q * a wo * Matrix{Float64}(I, n, n); -wo * Matrix{Float64}(I, n, n) zeros(Float64, n, n)]
    bt = [wo / q * b; zeros(Float64, n, size(b, 2))]
    ct = [c zeros(1, n)]
    dt = d
    return at, bt, ct, dt
end

function lp2bs_ss(a, b, c, d, wo, bw)
    q = wo / bw
    n = size(a, 1)
    at = [wo / q * inv(a) wo * Matrix{Float64}(I, n, n); -wo * Matrix{Float64}(I, n, n) zeros(Float64, n, n)]
    bt = -[wo / q * (a \ b); zeros(Float64, n, size(b, 2))]
    ct = [c / a zeros(1, n)]
    dt = d - ((c / a) * b)[1]
    return at, bt, ct, dt
end

# MATLAB's bilinear transform, SS form (Tustin; fs = 2 in our convention,
# so s = 4*(z-1)/(z+1))
function bilinear_ss(a, b, c, d, fs)
    t = 1.0 / fs
    r = sqrt(t)
    n = size(a, 1)
    t1 = Matrix{Float64}(I, n, n) + a * t / 2
    t2 = Matrix{Float64}(I, n, n) - a * t / 2
    ad = t2 \ t1
    bd = reshape(t2 \ b, size(b, 1), 1) * (t / r)
    cd = r * c / t2
    dd = (c / t2 * b)[1] * t / 2 + d
    return ad, bd, cd, dd
end

"""
    ellip(n, rp, rs, Wn, form=1) -> (z, p, k)

Elliptic (Cauer) digital filter — exact MATLAB R2026a `ellip` semantics
(state-space path: ellipap2 -> zp2ss -> lp2xx -> bilinear -> ss2zp).
form: 1 = lowpass, 2 = highpass, 3 = bandpass, 4 = bandstop.
Wn in Nyquist-normalized rad/sample units (fs = 2), scalar or [w1 w2].
"""
function ellip(n::Integer, rp::Real, rs::Real, Wn, form::Integer = 1)
    Wn = collect(Float64, Wn)
    u = 4 * tan.(π * Wn / 2)          # fs = 2: u = 2*fs*tan(pi*Wn/fs)
    zp, pp, H0 = ellipap2(n, rp, rs)
    k = abs(H0 * prod(pp) / prod(zp))
    a, b, c, d = zp2ss(zp, pp, k)
    if form == 1
        a, b, c, d = lp2lp_ss(a, b, c, d, u[1])
    elseif form == 2
        a, b, c, d = lp2hp_ss(a, b, c, d, u[1])
    elseif form == 3
        a, b, c, d = lp2bp_ss(a, b, c, d, sqrt(u[1] * u[2]), u[2] - u[1])
    elseif form == 4
        a, b, c, d = lp2bs_ss(a, b, c, d, sqrt(u[1] * u[2]), u[2] - u[1])
    else
        error("ellip: unknown form $form")
    end
    a, b, c, d = bilinear_ss(a, b, c, d, 2.0)
    z, p, k = ss2zp(a, b, c, d)
    return z, p, real(k)
end

"""
_butterap(n) — internal: analog Butterworth lowpass prototype (the
MATLAB `buttap` step of the `butter_zpk` state-space path).
"""
function _butterap(n::Integer)
    # MATLAB `buttap`: analog Butterworth lowpass prototype (no zeros)
    p = Complex{Float64}[]
    if n >= 2
        th = π .* collect(1:2:(n-1)) / (2n) .+ π / 2
        pu = exp.(1im * th)
        p = vcat(pu, conj.(pu))
    end
    if isodd(n)
        push!(p, -1.0)
    end
    k = isempty(p) ? 1.0 : real(prod(-p))
    return Complex{Float64}[], p, k
end

"""
    butter_zpk(n, Wn, form=1)

Butterworth digital filter design in zero-pole-gain form — exact MATLAB
R2026a `butter` semantics (state-space path; zeros replaced by the exact
analytic values of `buttzeros`, gain from `ss2zp`).

`n` is the filter order. `Wn` is the cutoff frequency in rad/sample with
fs = 2 (π = Nyquist), scalar, or `[w1 w2]` for the band cases. `form`
selects the filter type: 1 = lowpass, 2 = highpass, 3 = bandpass,
4 = bandstop.

Returns `(z, p, k)` (zeros, poles, gain), convertible to other forms with
`zp2sos` / `zp2ss`.
"""
function butter_zpk(n::Integer, Wn, form::Integer = 1)
    Wn = collect(Float64, Wn)
    u = 4 * tan.(π * Wn / 2)
    zp, pp, k = _butterap(n)
    a, b, c, d = zp2ss(zp, pp, k)
    if form == 1
        a, b, c, d = lp2lp_ss(a, b, c, d, u[1])
    elseif form == 2
        a, b, c, d = lp2hp_ss(a, b, c, d, u[1])
    elseif form == 3
        a, b, c, d = lp2bp_ss(a, b, c, d, sqrt(u[1] * u[2]), u[2] - u[1])
    elseif form == 4
        a, b, c, d = lp2bs_ss(a, b, c, d, sqrt(u[1] * u[2]), u[2] - u[1])
    else
        error("butter: unknown form $form")
    end
    a, b, c, d = bilinear_ss(a, b, c, d, 2.0)
    z, p, k = ss2zp(a, b, c, d)
    # buttzeros: the exact, analytically known zeros
    if form == 1
        z = -ones(Complex{Float64}, n)
    elseif form == 2
        z = ones(Complex{Float64}, n)
    elseif form == 3
        z = vcat(ones(Complex{Float64}, n), -ones(Complex{Float64}, n))
    else
        w = 2 * atan2(sqrt(u[1] * u[2]), 4.0)
        z = exp.(1im * w * ((-1.0) .^ (0:2n-1)))
    end
    return z, p, real(k)
end

"""
    butter_ba(n, Wn, form=1) -> (b, a)

MATLAB `butter` b/a form (nargout<=2 path): `b = k*poly(z)`, `a = poly(p)`
with the exact `buttzeros` zeros and `buttnum` gain (the state-space gain
from `butter_zpk` reproduces the `buttnum` normalisation exactly).
"""
function butter_ba(n::Integer, Wn, form::Integer = 1)
    z, p, k = butter_zpk(n, Wn, form)
    b = k * _poly_complex(z)
    a = _poly_complex(p)
    return real(b), real(a)
end

function _poly_mul(a::Vector{<:Number}, b::Vector{<:Number})
    T = promote_type(eltype(a), eltype(b), Float64)
    out = zeros(T, length(a) + length(b) - 1)
    @inbounds for i in eachindex(a)
        if a[i] != 0
            for j in eachindex(b)
                out[i + j - 1] += a[i] * b[j]
            end
        end
    end
    return out
end

# ---------------------------------------------------------------------------
# zp2sos — sectionize a real zpk filter into second-order sections
# (faithful port of the MATLAB Signal Processing Toolbox zp2sos,
#  with the default scale='none')
# ---------------------------------------------------------------------------

function _poly_roots(c::Vector{<:Number})
    # roots of a real/complex polynomial (ascending coefficients) via the
    # companion matrix — same algorithm as MATLAB's polyroots.  A REAL
    # companion matrix is used whenever the coefficients are real, so that
    # LAPACK exploits real structure and returns conjugate-symmetric roots.
    cn = c ./ c[end]
    n = length(cn) - 1
    if n == 0
        return Complex{Float64}[]
    end
    cmax = maximum(abs.(real.(cn)))
    if maximum(abs, imag.(cn)) <= 1e-12 * max(1.0, cmax)
        cr = real.(cn)
        A = zeros(Float64, n, n)
        @inbounds for i in 1:n
            A[i + 1, i] = 1.0
            A[i, n] = -cr[i]
        end
        r = collect(Complex{Float64}, LinearAlgebra.eigvals(A))
    else
        A = zeros(Complex{Float64}, n, n)
        @inbounds for i in 1:n
            A[i + 1, i] = 1.0
            A[i, n] = -cn[i]
        end
        r = collect(Complex{Float64}, LinearAlgebra.eigvals(A))
    end
    # Newton refinement against the original polynomial: the companion-matrix
    # eigenproblem is ill-conditioned when roots cluster (e.g. narrow band
    # transforms), but a simple root is quadratically reachable by Newton.
    for k in eachindex(r)
        for _ in 1:50
            pval, dpval = _horner_deriv(cn, r[k])
            dpval == 0 && break
            step = pval / dpval
            r[k] -= step
            if abs(step) <= 1e-15 * max(1.0, abs(r[k]))
                break
            end
        end
    end
    return r
end

function _horner_deriv(c::Vector{<:Number}, x::Number)
    # (p(x), p'(x)) by simultaneous Horner evaluation
    p = c[end]
    dp = Complex{Float64}(0)
    for i in (length(c) - 1):-1:1
        dp = p + dp * x
        p = c[i] + p * x
    end
    return p, dp
end

function _poly_complex(r::Vector{<:Complex})
    # monic polynomial with roots r (real coefficients guaranteed by caller)
    c = [1.0 + 0im]
    for root in r
        c = [c; 0.0im]
        @inbounds for i in length(c):-1:2
            c[i] = c[i] - root * c[i - 1]
        end
    end
    return real.(c)
end

"""
    zp2sos(z, p, k) -> (sos, g)

Convert a real zpk description into a second-order-section (SOS) cascade,
matching MATLAB's `zp2sos` (default scaling 'none'). `sos` is an L×6 matrix
with rows `[b1 b2 b3 a1 a2 a3]` (a1 = 1).
"""
function zp2sos(z::Vector, p::Vector, k::Real)
    z = cplxpair(z)
    p = cplxpair(p)
    lz, lp = length(z), length(p)
    L = ceil(Int, lp / 2)
    if lz > lp
        error("zp2sos: the number of zeros cannot be greater than the number of poles")
    end

    # split into complex (conjugate) and real parts
    p_conj = p[abs.(imag.(p)) .> 0]
    p_real = real.(p[abs.(imag.(p)) .<= 0])
    z_conj = z[abs.(imag.(z)) .> 0]
    z_real = real.(z[abs.(imag.(z)) .<= 0])

    # order the poles: complex by distance to the unit circle, then reals
    p_conj = sort!(p_conj, by = q -> abs(q - exp(1im * angle(q))))
    p_real = sort!(p_real, by = q -> abs(q - sign(q)))
    new_p = vcat(p_conj, Complex{Float64}.(p_real))

    # order the zeros (pair with the nearest poles)
    new_z = Complex{Float64}[]
    for _ in 1:(length(z_conj) ÷ 2)
        if !isempty(p_conj)
            i1 = argmin(abs.(z_conj .- p_conj[1]))
            push!(new_z, z_conj[i1]); deleteat!(z_conj, i1)
            i2 = argmin(abs.(z_conj .- p_conj[2]))
            push!(new_z, z_conj[i2]); deleteat!(z_conj, i2)
            deleteat!(p_conj, 1:2)
        elseif !isempty(p_real)
            i = argmin(abs.(z_conj .- p_real[1]))
            push!(new_z, z_conj[i], z_conj[i + 1])
            deleteat!(z_conj, [i, i + 1])
            deleteat!(p_real, 1:min(2, length(p_real)))
        else
            append!(new_z, z_conj)
            empty!(z_conj)
            break
        end
    end
    for _ in 1:length(z_real)
        if !isempty(p_conj)
            i = argmin(abs.(z_real .- p_conj[1]))
            push!(new_z, z_real[i]); deleteat!(z_real, i)
            deleteat!(p_conj, 1)
        elseif !isempty(p_real)
            i = argmin(abs.(z_real .- p_real[1]))
            push!(new_z, z_real[i]); deleteat!(z_real, i)
            deleteat!(p_real, 1)
        else
            append!(new_z, Complex{Float64}.(z_real))
            empty!(z_real)
            break
        end
    end

    # build the sections (bottom-up, like MATLAB: each new section is prepended)
    function sec(zpair, ppair)
        num = _poly_complex(zpair)
        den = _poly_complex(ppair)
        num = [num; zeros(3 - length(num))]
        den = [den; zeros(3 - length(den))]
        return reshape([num...; den...], (1, 6))
    end
    function sec_p(ppair)
        num = [1.0, 0.0, 0.0]
        den = _poly_complex(ppair)
        den = [den; zeros(3 - length(den))]
        return reshape([num...; den...], (1, 6))
    end
    function sec_last(zr, pr)
        return reshape([1.0, -zr, 0.0, 1.0, -pr, 0.0], (1, 6))
    end
    function sec_first_pole(pr)
        return reshape([1.0, 0.0, 0.0, 1.0, -pr, 0.0], (1, 6))
    end

    sos = Matrix{Float64}(undef, 0, 6)
    if lz == 0
        if lp == 0
            sos = [1.0 0.0 0.0 1.0 0.0 0.0]
        elseif lp % 2 == 0
            for m in 1:2:lp
                sos = [sec_p(new_p[m:m+1]); sos]
            end
        else
            for m in 1:2:(lp-1)
                sos = [sec_p(new_p[m:m+1]); sos]
            end
            sos = [sec_first_pole(real(new_p[end])); sos]
        end
    elseif lz % 2 == 0
        for m in 1:2:lz
            sos = [sec(new_z[m:m+1], new_p[m:m+1]); sos]
        end
        if lp % 2 == 0
            for m in (lz+1):2:lp
                sos = [sec_p(new_p[m:m+1]); sos]
            end
        else
            for m in (lz+1):2:(lp-1)
                sos = [sec_p(new_p[m:m+1]); sos]
            end
            sos = [sec_first_pole(real(new_p[end])); sos]
        end
    else
        for m in 1:2:(lz-1)
            sos = [sec(new_z[m:m+1], new_p[m:m+1]); sos]
        end
        if lz == lp
            sos = [sec_last(real(new_z[lz]), real(new_p[lz])); sos]
        else
            row = sec([Complex{Float64}(new_z[lz])], new_p[lz:lz+1])
            sos = [row; sos]
            if lp % 2 == 0
                for m in (lz+2):2:lp
                    sos = [sec_p(new_p[m:m+1]); sos]
                end
            else
                for m in (lz+2):2:(lp-1)
                    sos = [sec_p(new_p[m:m+1]); sos]
                end
                sos = [sec_first_pole(real(new_p[end])); sos]
            end
        end
    end
    return sos, k
end

# ---------------------------------------------------------------------------
# IIR filtering: direct form II transposed (df2t), scalar and SOS cascades
# ---------------------------------------------------------------------------

"""
    df2t_filter(x, a, b; s0=nothing) -> y

Filter `x` with the 2nd-order section `b = [b0 b1 b2] / a = [a0 a1 a2]`
using the direct-form-II-transposed recursion (MATLAB `dfilt.df2t`).
Coefficients are normalized by `a0`. With `s0`, the filter starts from
the direct-form-II-transposed state vector `s0` (MATLAB
`filter(b, a, x, zi, 1)`); otherwise the initial state is zero.
"""
function df2t_filter(x::AbstractVector{T}, a::AbstractVector{S},
                     b::AbstractVector{U}; s0 = nothing) where {T, S<:Real, U<:Real}
    # Second-order sections (the common case — every filterbank in this
    # package cascades 2nd-order df2t sections) go through the unrolled
    # specialisation; anything else uses the general recursion below.
    if length(a) == 3 && length(b) == 3
        return _df2t2_filter(x, a, b; s0 = s0)
    end
    # General-order direct-form-II transposed recursion (MATLAB `filter`)
    a = a ./ a[1]
    b = b ./ a[1]
    N = length(x)
    Ns = max(length(a), length(b)) - 1
    na, nb = length(a), length(b)
    y = similar(x)
    s = s0 === nothing ? zeros(Ns) : copy(s0)
    @inbounds for n in 1:N
        xn = x[n]
        y[n] = b[1] * xn + (Ns > 0 ? s[1] : 0.0)
        for k in 1:Ns
            bk = k + 1 <= nb ? b[k + 1] : 0.0
            ak = k + 1 <= na ? a[k + 1] : 0.0
            s[k] = bk * xn - ak * y[n] + (k < Ns ? s[k + 1] : 0.0)
        end
    end
    return y
end

# 2nd-order specialisation of [`df2t_filter`](@ref): unrolled state update
# with scalar coefficients — bit-identical to the generic recursion (same
# operations in the same order, same association) but with no per-sample
# branches or coefficient-array indexing. The element types are carried as
# type parameters so the loop runs on concrete scalars (an untyped `a`, `b`
# would leave every coefficient an abstract `Real` and defeat codegen).
function _df2t2_filter(x::AbstractVector{T}, a::AbstractVector{S},
                       b::AbstractVector{U}; s0 = nothing) where {T, S<:Real, U<:Real}
    a1 = a[2] / a[1]
    a2 = a[3] / a[1]
    b0 = b[1] / a[1]
    b1 = b[2] / a[1]
    b2 = b[3] / a[1]
    N = length(x)
    y = similar(x)
    s1 = s0 === nothing ? 0.0 : s0[1]
    s2 = s0 === nothing ? 0.0 : s0[2]
    @inbounds for n in 1:N
        xn = x[n]
        yn = b0 * xn + s1
        s1 = b1 * xn - a1 * yn + s2
        s2 = b2 * xn - a2 * yn + 0.0
        y[n] = yn
    end
    return y
end

"""
    filtfilt_ziconst(b, a) -> s0

Direct-form-II-transposed initial-state vector (MATLAB R2026a `filtfilt`
's default "const" initial states).  With `B = b/a[1]`, `A = a/a[1]` (the
a1-normalised coefficients, `M = max(len(b),len(a))`, padded with zeros),
`am = A[2:M]` and `rhs[k] = B[k+1] - B[1]*am[k]`, `s0` is the unique
solution of the linear system that MATLAB builds as the sparse matrix
with first column `[1+am[1]; am[2]; am[3]; ...]`, unit sub-diagonal from
row 2, and `-1` super-diagonal:

    (1+am[1])*z[1] - z[2]              = rhs[1]
    am[k]*z[1] + z[k] - z[k+1]         = rhs[k]     (k = 2..M-2)
    am[M-1]*z[1] + z[M-1]              = rhs[M-1]

with the closed form `z[1] = sum(rhs)/(1+sum(am))`,
`z[k] = sum(rhs[k:M-1]) - sum(am[k:M-1])*z[1]`.

The filter is then started with `s0 * xpad(1)` on each pass (MATLAB
scales the initial states by the first sample of the padded — or, for
the backward pass, reversed — input).  Verified to machine precision
against MATLAB R2026a `filtfilt`.
"""
function filtfilt_ziconst(b::AbstractVector{<:Real}, a::AbstractVector{<:Real})
    # R2026a normalises both by den(1) only — NOT by num(1)
    b = b ./ a[1]
    a = a ./ a[1]
    M = max(length(b), length(a))
    M <= 1 && return Float64[]
    b = vcat(b, zeros(M - length(b)))
    a = vcat(a, zeros(M - length(a)))
    am = a[2:M]
    rhs = @. b[2:M] - b[1] * am
    # suffix sums: suf[k] = sum(rhs[k:M-1]), same for am
    Mm1 = M - 1
    suf_r = Vector{Float64}(undef, Mm1)
    suf_a = Vector{Float64}(undef, Mm1)
    @inbounds begin
        for k in Mm1:-1:1
            suf_r[k] = rhs[k] + (k < Mm1 ? suf_r[k + 1] : 0.0)
            suf_a[k] = am[k] + (k < Mm1 ? suf_a[k + 1] : 0.0)
        end
        z = Vector{Float64}(undef, Mm1)
        z[1] = suf_r[1] / (1 + suf_a[1])
        for k in 2:Mm1
            z[k] = suf_r[k] - suf_a[k] * z[1]
        end
    end
    return z
end

"""
    filtfilt(b, a, x) -> y

Zero-phase (forward–backward) filtering (MATLAB `filtfilt` with the
default "linear"/"longest" padding and "const" initial states, R2026a):
  * transient (padding) length `Lp = max(1, 3*order)` (the "filtord"
    policy), capped at `length(x) - 1` for short signals;
  * 'linear' edge extension `x[-k] = 2x[1] - x[1+k]` and
    `x[n+k] = 2x[n] - x[n-k]` (R2026a `ffPadData` 'linear', no edge
    duplication; note this differs from the pre-R2026 'longest' padding);
  * "const" initial states ([`filtfilt_ziconst`](@ref)) on each pass,
    scaled by the first sample of the padded input on the forward pass
    and by the first sample of the reversed forward output on the
    backward pass;
  * the central `length(x)` samples of the second pass are returned.

Verified to machine precision against MATLAB R2026a `filtfilt` defaults
(first-order IIR, 3rd-order Butterworth and 400-tap FIR probes, including
short signals).  First-order filters reduce to [`filtfilt1`](@ref).
"""
function filtfilt(b::AbstractVector{<:Real}, a::AbstractVector{<:Real},
                  x::AbstractVector{<:Real})
    # normalise by a[1] only — as MATLAB `filter`/`filtfilt` do (scaling `b`
    # by b[1] would change the filter!)
    b = Float64.(b ./ a[1])
    a = Float64.(a ./ a[1])
    n = length(x)
    n == 0 && return copy(x)
    M = max(length(b), length(a))
    Lp = min(max(1, 3 * (M - 1)), n - 1)        # 'filtord', short-signal guard
    Lpad = n + 2 * Lp
    # 'longest' edge extension (with Lp <= n - 1 one segment each side
    # is always sufficient, exactly like MATLAB's ffPadData 'linear')
    xp = Vector{Float64}(undef, Lpad)
    @inbounds begin
        for i in 1:n
            xp[Lp + i] = x[i]
        end
        for k in 1:Lp
            xp[Lp - k + 1] = 2 * xp[Lp + 1] - xp[Lp + k + 1]
            xp[Lp + n + k] = 2 * xp[Lp + n] - xp[Lp + n - k]
        end
    end
    # forward pass with const initial states
    s0 = filtfilt_ziconst(b, a)
    y = df2t_filter(xp, a, b; s0 = isempty(s0) ? nothing : s0 .* xp[1])
    # backward pass on the reversed signal
    reverse!(y)
    y = df2t_filter(y, a, b; s0 = isempty(s0) ? nothing : s0 .* y[1])
    reverse!(y)
    return y[Lp + 1:Lp + n]
end

"""
    df2tsos_filter(x, sos, g) -> y

Cascade of second-order df2t sections (`sos` rows `[b1 b2 b3 a1 a2 a3]`,
a1 = 1) with overall gain `g` (MATLAB `dfilt.df2tsos`). Sections are
applied top-to-bottom; the gain is applied to the final output.
"""
function df2tsos_filter(x::AbstractVector{T}, sos::AbstractMatrix{<:Real}, g::Real) where T
    y = copy(x)
    @inbounds for row in eachrow(sos)
        # concrete Float64 coefficient vectors (an abstract-`Real` literal
        # would keep the df2t recursion unoptimised)
        b = Float64.(row[1:3])
        a = [1.0, Float64(row[5]), Float64(row[6])]
        y = df2t_filter(y, a, b)
    end
    return g * y
end

"""
    sig_filterbank_iir(x, sr, cutoff; order=4, overlap=1, ch=0) -> y

Manual (IIR) filterbank — faithful port of MATLAB `sig.filterbank`'s
specif.m: per-channel elliptic lowpass / bandpass / highpass
(`ellip(order, 3, 40, ...)`), sectioned with `zp2sos` and filtered with a
df2tsos cascade (zero initial state, MATLAB `dfilt.df2tsos` semantics).

`cutoff` — vector of cutoff frequencies (Hz). Channel `j` covers
`[cutoff[j], cutoff[j+overlap]]`: a leading `-Inf` gives a lowpass,
a trailing `+Inf` a highpass, anything else a bandpass.
Returns `y` — `Matrix{Float64}` (nsamples × nchan).
"""
function sig_filterbank_iir(x::AbstractVector{<:Real}, sr::Real, cutoff;
                            order::Int = 4, overlap::Int = 1, ch::Int = 0)
    freqi = collect(Float64, cutoff)
    # MATLAB cleanup: drop non-Inf cutoffs above Nyquist (last one -> Inf)
    j = 1
    while j <= length(freqi)
        if !isinf(freqi[j]) && freqi[j] > sr / 2
            if j == length(freqi)
                freqi[j] = Inf
            else
                deleteat!(freqi, j)
                j -= 1
            end
        end
        j += 1
    end
    nchan = length(freqi) - overlap
    nchan < 1 && error("sig.filterbank: the 'Cutoff' parameter is not properly defined.")
    sos = Matrix{Float64}[]
    gains = Float64[]
    for j in 1:nchan
        if isinf(freqi[j])
            z, p, k = ellip(order, 3.0, 40.0, freqi[j + overlap] / sr * 2, 1)
        elseif isinf(freqi[j + overlap])
            z, p, k = ellip(order, 3.0, 40.0, freqi[j] / sr * 2, 2)
        else
            z, p, k = ellip(order, 3.0, 40.0, [freqi[j], freqi[j + overlap]] / sr * 2, 3)
        end
        s, g = zp2sos(z, p, k)
        push!(sos, s)
        push!(gains, g)
    end
    chs = ch == 0 ? (1:nchan) : ch
    y = zeros(length(x), length(chs))
    for (i, k) in enumerate(chs)
        y[:, i] = df2tsos_filter(x, sos[k], gains[k])
    end
    return y
end

"""
    filtfilt1(x, a2, b1; Lp=3) -> y

Zero-phase (forward–backward) filtering with the first-order IIR filter
`y[n] = b1*x[n] + a2*y[n-1]` — a port of the MATLAB R2026a call
`filtfilt(b1, [1 -a2], x)`:
  * `Lp = 3`-sample 'longest' edge extension, `x[-k] = 2x[1] - x[1+k]`
    (and symmetrically at the right end);
  * 'ziconst' initial conditions: each pass starts at the steady-state
    value `b1*first_sample/(1-a2)`.
Verified to machine precision against MATLAB R2026a on ramp / step /
short-signal probes, and on the MiningSuite tempo envelope pipeline.
"""
function filtfilt1(x::AbstractVector{T}, a2::S, b1::U; Lp = 3) where {T, S<:Real, U<:Real}
    n = length(x)
    Lp = min(Lp, n - 1)                      # short-signal guard
    N = n + 2 * Lp
    xp = Vector{Float64}(undef, N)
    y1 = Vector{Float64}(undef, N)
    y2 = Vector{Float64}(undef, N)
    @inbounds begin
        for i in 1:n
            xp[Lp + i] = x[i]
        end
        for k in 1:Lp                        # 'longest' edge extension
            xp[Lp + 1 - k] = 2 * x[1] - x[1 + k]
            xp[Lp + n + k] = 2 * x[n] - x[n - k]
        end
        y1[1] = b1 * xp[1] / (1 - a2)        # ziconst
        for k in 2:N
            y1[k] = b1 * xp[k] + a2 * y1[k - 1]
        end
        y2[N] = b1 * y1[N] / (1 - a2)        # ziconst (backward pass)
        for k in N - 1:-1:1
            y2[k] = b1 * y1[k] + a2 * y2[k + 1]
        end
    end
    return y2[Lp + 1:Lp + n]
end

"""
    filtfilt1_max0!(dst, x, a2, b1, buf; Lp=3) -> dst

`dst = max.(0.0, filtfilt1(x, a2, b1))` computed with a caller-supplied
scratch buffer (`buf`, length `>= length(x) + 2*min(Lp, length(x)-1)`)
so that a long sequence of envelopes reuses one allocation instead of
three per call. Bit-identical to `max.(filtfilt1(x, a2, b1), 0.0)`: the
same operations in the same order, with the forward pass overwriting the
edge-extended input in place and the backward pass overwriting the forward
output in place. `dst` and `x` may alias (e.g. both a column view of the
same matrix) — `x` is fully read into `buf` before `dst` is written.
"""
function filtfilt1_max0!(dst, x::AbstractVector{T}, a2::S, b1::U, buf; Lp = 3) where {T, S<:Real, U<:Real}
    n = length(x)
    Lp = min(Lp, n - 1)                      # short-signal guard
    N = n + 2 * Lp
    @inbounds begin
        for i in 1:n
            buf[Lp + i] = x[i]
        end
        for k in 1:Lp                        # 'longest' edge extension
            buf[Lp + 1 - k] = 2 * x[1] - x[1 + k]
            buf[Lp + n + k] = 2 * x[n] - x[n - k]
        end
        buf[1] = b1 * buf[1] / (1 - a2)      # ziconst
        for k in 2:N
            buf[k] = b1 * buf[k] + a2 * buf[k - 1]
        end
        buf[N] = b1 * buf[N] / (1 - a2)      # ziconst (backward pass)
        for k in N - 1:-1:1
            buf[k] = b1 * buf[k] + a2 * buf[k + 1]
        end
        for i in 1:n
            dst[i] = max(buf[Lp + i], 0.0)
        end
    end
    return dst
end

export landen, ellipk_agm, cde, sne, acde, asne, ellipdeg, ellipap2,
       cplxpair, ellip, butter_zpk, butter_ba, zp2sos, df2t_filter,
       df2tsos_filter, sig_filterbank_iir, filtfilt1, filtfilt,
       filtfilt_ziconst
