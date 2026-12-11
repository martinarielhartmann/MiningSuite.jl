# runtests.jl — validate the Julia port against the MATLAB R2026a reference.
#
# Reference outputs were produced by the original MiningSuite MATLAB code
# (see /home/gpu/miningsuite/ref_gen.m) and stored as HDF5 because the Julia
# package registry here does not ship MatIO. Each operator is compared
# numerically; tolerances account for the (tiny) WAV float-precision
# difference between MATLAB and WAV.jl (~3e-5 on the input).

# Package root: normally the parent of this test directory. When executed
# through DaemonMode (pi-julia `julia_run_file`), `@__DIR__` is the client's
# cwd, so the root is passed as the first argument instead.
function _ms_pkgroot()
    cands = String[!isempty(ARGS) ? ARGS[1] : "",
                   isfile(joinpath(@__DIR__, "..", "Project.toml")) ? dirname(@__DIR__) : ""]
    for c in cands
        c != "" && isfile(joinpath(c, "Project.toml")) && return c
    end
    error("runtests: cannot locate the package root (pass it as the first argument)")
end
const PKGDIR = _ms_pkgroot()
# `Pkg` is not loadable in the `Pkg.test()` sandbox (the sandbox Manifest
# pins the stdlib set); there Miningsuite and its test dependencies are
# already provided, so activation is simply skipped.
try
    using Pkg
    Pkg.activate(PKGDIR)
catch
end
using Test
using HDF5
using Random
using Miningsuite

const REFDIR = "/home/gpu/miningsuite/ref"
const WAVE   = "/home/gpu/miningsuite"

# Skip validation tests if reference files don't exist (e.g., on GitHub Actions CI)
const HAS_REFDATA = isdir(REFDIR) && isdir(WAVE)

function loadref(name)
    d = Dict()
    h5open(joinpath(REFDIR, name), "r") do f
        root = haskey(f, "R") ? f["R"] : f
        for k in keys(root)
            d[k] = collect(root[k])
        end
    end
    return d
end

# Shape-preserving variant of `loadref`: `loadref` flattens with
# `collect`, which loses the Nfreq×Nframe layout of the framed cases.
function loadref2d(name)
    d = Dict()
    h5open(joinpath(REFDIR, name), "r") do f
        root = haskey(f, "R") ? f["R"] : f
        for k in keys(root)
            ds = root[k]
            d[k] = ndims(ds) == 2 ? reshape(collect(ds), size(ds)) :
                    collect(ds)
        end
    end
    return d
end

# Relative max-difference between two equal-length vectors.
function rdiff(a, b)
    @assert length(a) == length(b) "length mismatch $(length(a)) vs $(length(b))"
    m = maximum(abs.(b))
    return m == 0 ? maximum(abs.(a .- b)) : maximum(abs.(a .- b)) / m
end

# ---------------------------------------------------------------------------
# Core spectral / temporal features (validated on both chord and ragtime)
# ---------------------------------------------------------------------------
function test_core_features!(x, ref, tag)
    @testset "$tag core" begin
        @test length(x) == Int(ref["ssize"][1])
        @test x.sr == Int(ref["sr"][1])

        # spectrum
        S, f = spectrum(x)
        @test length(S) == length(ref["spectrum"])
        @test rdiff(S, ref["spectrum"]) < 1e-4
        @test maximum(abs.(f .- ref["spectrum_x"])) < 1e-6

        # global features
        @test isapprox(centroid(x),  ref["centroid"][1];  rtol = 1e-5)
        @test isapprox(rolloff(x),   ref["rolloff"][1];   rtol = 1e-5)
        @test isapprox(spread(x),    ref["spread"][1];    rtol = 1e-5)
        @test isapprox(flatness(x),  ref["flatness"][1];  rtol = 1e-5)
        @test isapprox(rms(x),       ref["rms"][1];       rtol = 1e-4)

        # flux + onsets
        v, _ = flux(x)
        @test length(v) == length(ref["flux"])
        @test rdiff(v, ref["flux"]) < 1e-4
        on, r = onsets(x)
        @test length(on) == length(ref["onsets"])
        @test maximum(abs.(on .- ref["onsets"])) < 1e-6
        @test maximum(abs.(r.pos .- ref["onset_precise"])) < 1e-4

        # mfcc
        C = mfcc(x)
        @test size(C) == (13, 1)
        @test rdiff(C[:, 1], ref["mfcc"]) < 1e-4

        # chromagram
        ch, chabs = chromagram(x)
        @test rdiff(ch, ref["chroma"]) < 1e-5
        @test length(chabs) == length(ref["chroma_abs"])
        @test rdiff(chabs ./ (maximum(chabs) + 1e-6), ref["chroma_abs"]) < 1e-4

        # keystrength + key
        ks = keystrength(x)
        @test rdiff(ks, ref["keystrength"]) < 1e-4
        k, clarity, _ = key(x)
        @test k == Int(ref["key"][1])
        @test isapprox(clarity, ref["key_clarity"][1]; rtol = 1e-4)
        @info "$tag key" keyname(k) clarity
    end
end

# ---------------------------------------------------------------------------
# Extended operators
#   * keysom : faithful port -> validated exactly like the core features.
#   * tempo  : simplified (STFT energy + autocorrelation) -> loose check.
#   * pitch  : simplified (band-pass + generalised autocorrelation) -> loose
#              check that it runs and finds a pitch near a reference partial.
# ---------------------------------------------------------------------------
function test_extended_features!(x, ref, tag)
    @testset "$tag extended" begin
        # KeySOM: 24 x 36 Pearson-correlation activation matrix (exact match).
        z = keysom(x)
        @test size(z) == (24, 36)
        @test rdiff(vec(z), ref["keysom"]) < 1e-5

        # Tempo: best effort. A real tempo reference is a single BPM in a sane
        # range; the sustained chord gives a degenerate [0,1], so only require
        # the estimator to run in that case.
        (bpm, _, _) = tempo(x)
        @test isfinite(bpm)
        real_tempo = (length(ref["tempo"]) == 1) && (30 <= ref["tempo"][1] <= 250)
        if real_tempo
            @test abs(bpm - ref["tempo"][1]) / ref["tempo"][1] < 0.05
            @info "$tag tempo" round(bpm, digits=1) "BPM (ref " ref["tempo"][1] ")"
        else
            @info "$tag tempo" round(bpm, digits=1) "BPM (degenerate reference)"
        end

        # Pitch: best effort. Require it to run, to stay in range, and to find
        # at least one pitch within 20% of a reference partial.
        (pf, _) = pitch(x)
        @test !isempty(pf)
        @test all((pf .>= 75) .& (pf .<= 1000))
        rp = ref["pitch"]
        d  = minimum([minimum(abs.(pf .- f)) for f in rp])
        @test d / minimum(rp) < 0.2
        @info "$tag pitch" [round(p, digits=1) for p in sort(pf, rev = true)]
    end
end

# ---------------------------------------------------------------------------
# mus/aud theory operators (majorness / tonalcentroid / brightness)
# validated against ref/<tag>_mus.h5 (see ref_mus.m).
# ---------------------------------------------------------------------------
function test_mus_ops!(x, tag)
    ref = loadref(tag * "_mus.h5")
    @testset "$tag mus theory" begin
        @test isapprox(majorness(x), ref["majorness"][1]; rtol = 1e-4)
        tc = tonalcentroid(x); rtc = ref["tonalcentroid"]
        n = min(length(tc), length(rtc))
        @test n == 6
        @test rdiff(tc[1:n], rtc[1:n]) < 1e-6
        @test isapprox(brightness(x), ref["brightness"][1]; rtol = 1e-4)
    end
end

# ---------------------------------------------------------------------------
# mus.tempo / aud.tempo (R2026a) validated against ref/<tag>_mtempo.h5
# (generated by ref_mus_tempo.m): the default options, the option variants
# (Min/Max, Resonance, Enhanced, Threshold, Contrast, vanNoorden), the full
# resonance-weighted autocorrelation curves + lag axes, and the
# aud.tempo == mus.tempo(Resonance=0) identity.
# ---------------------------------------------------------------------------
function test_mus_tempo!(x, tag)
    ref = loadref(tag * "_mtempo.h5")
    @testset "$tag mus.tempo (R2026a)" begin
        # tempo (BPM) vs reference; `_n == 0` means MATLAB returned an empty
        # tempo signal -> the Julia port must return NaN
        function checktempo(j, key)
            n = Float64(ref[key * "_n"][1])
            if n == 0
                @test isnan(j)
                return
            end
            @test isapprox(j, ref[key][1]; atol = 1e-9)
        end
        # autocorrelation curve + lag axis vs reference
        function checkcurve(jc, jx, key, xkey)
            rc, rx = vec(ref[key]), vec(ref[xkey])
            @test length(jc) == length(rc)
            @test rdiff(jc, rc) < 1e-9
            @test length(jx) == length(rx)
            @test maximum(abs.(jx .- rx)) < 1e-9
        end

        # default (ToiviainenSnyder resonance)
        bpm, c, lags = mus.tempo(x)
        checktempo(bpm, "tempo")
        checkcurve(c, lags, "ac", "ac_x")
        if isfinite(bpm)
            @info "$tag mus.tempo default" round(bpm, digits = 4) "BPM"
        else
            @info "$tag mus.tempo default: no tempo (empty in MATLAB)"
        end

        # Min/Max range
        bpm, c, lags = mus.tempo(x, Min = 50, Max = 180)
        checktempo(bpm, "tempo_50_180")
        checkcurve(c, lags, "ac_50_180", "ac_x_50_180")

        # Resonance = 0 (== aud.tempo)
        bpm, c, lags = mus.tempo(x, Resonance = 0)
        checktempo(bpm, "tempo_noreso")
        checkcurve(c, lags, "ac_noreso", "ac_x_noreso")

        # Enhanced = 0
        bpm, c, lags = mus.tempo(x, Enhanced = 0)
        checktempo(bpm, "tempo_noenh")
        checkcurve(c, lags, "ac_noenh", "ac_x_noenh")

        # Threshold / Contrast (peak selection)
        bpm, _, _ = mus.tempo(x, Threshold = 0.5)
        checktempo(bpm, "tempo_thr05")
        bpm, _, _ = mus.tempo(x, Contrast = 0.2)
        checktempo(bpm, "tempo_cth02")

        # vanNoorden resonance, wider range
        bpm, c, lags = mus.tempo(x, Min = 30, Max = 300,
                                 Resonance = "vanNoorden")
        checktempo(bpm, "tempo_van")
        checkcurve(c, lags, "ac_van", "ac_x_van")

        # aud.tempo: same pipeline without resonance
        abpm, ac, alags = aud.tempo(x)
        checktempo(abpm, "aud_tempo")
        checkcurve(ac, alags, "ac_noreso", "ac_x_noreso")
    end
end

# ---------------------------------------------------------------------------
# aud.roughness (Sethares) validated against ref/<tag>_rough.h5 (Frame 0).
# ---------------------------------------------------------------------------
function test_roughness!(x, tag)
    ref = loadref(tag * "_rough.h5")
    @testset "$tag roughness" begin
        r = roughness(x)
        @test isapprox(r, ref["roughness"][1, 1]; rtol = 0.05)
        @info "$tag roughness" round(r, digits = 1) "(ref " ref["roughness"][1, 1] ")"
    end
end

# ---------------------------------------------------------------------------
# aud.pulseclarity / mus.pulseclarity validated against ref/<tag>_pulse.h5
# (see /home/gpu/miningsuite/ref_pulse.m). The public API returns the clarity
# value (pc); the full autocorrelation curve + lag axis is checked through the
# faithful core `_pulseclarity_core` (which the public API is wired to). The
# Spectro novelty carries a ~1e-4 FFT/summation-order difference vs MATLAB
# (benign — feeding MATLAB's novelty back through the Julia autocorrelation
# pipeline reproduces MATLAB's curve to machine precision), so a 1e-3
# tolerance is used; the Filter method agrees to ~1e-14.
# ---------------------------------------------------------------------------
function test_pulseclarity!(x, tag)
    ref = loadref(tag * "_pulse.h5")
    A, M = Miningsuite.aud, Miningsuite.mus
    core = getfield(Miningsuite, :_pulseclarity_core)
    @testset "$tag pulseclarity (R2026a)" begin
        # (refkey, public call, core kwargs for the ac-curve check or nothing)
        plan = [
            ("S_def",    () -> A.pulseclarity(x),
             Dict(:method => "Spectro")),
            ("S_enh",    () -> A.pulseclarity(x, Enhanced = 2:10),
             Dict(:method => "Spectro", :enh => 2:10)),
            ("S_50_180", () -> A.pulseclarity(x, Min = 50, Max = 180),
             Dict(:method => "Spectro", :mi => 50.0, :ma => 180.0)),
            ("M_def",    () -> M.pulseclarity(x),
             Dict(:method => "Spectro", :reso => "ToiviainenSnyder")),
            ("M_vn",     () -> M.pulseclarity(x, Resonance = "vanNoorden"),
             Dict(:method => "Spectro", :reso => "vanNoorden")),
            ("M_enh",    () -> M.pulseclarity(x, Enhanced = 2:10),
             Dict(:method => "Spectro", :enh => 2:10,
                  :reso => "ToiviainenSnyder")),
            ("M_50_180", () -> M.pulseclarity(x, Min = 50, Max = 180),
             Dict(:method => "Spectro", :mi => 50.0, :ma => 180.0,
                  :reso => "ToiviainenSnyder")),
            ("M_hwd",    () -> M.pulseclarity(x, HalfwaveDiff = 1),
             Dict(:method => "Spectro", :hwd => 1,
                  :reso => "ToiviainenSnyder")),
            ("M_sm",     () -> M.pulseclarity(x, Smooth = 30),
             Dict(:method => "Spectro", :smooth => 30,
                  :reso => "ToiviainenSnyder")),
            ("F_def",    () -> M.pulseclarity(x, Method = "Filter"), nothing),
            ("F_aud",    () -> A.pulseclarity(x, Method = "Filter"), nothing),
            ("F_enh",    () -> M.pulseclarity(x, Method = "Filter",
                                              Enhanced = 2:10), nothing),
        ]
        for (key, pcfn, ckw) in plan
            pc = pcfn()
            @test isapprox(pc, ref[key][1]; atol = 1e-3)
            @info "$tag pulseclarity $key" round(pc, digits = 5)
            if ckw !== nothing
                _, ac, lags = core(x; ckw...)
                @test rdiff(ac, vec(ref[key * "_ac"])) < 1e-3
                @test maximum(abs.(lags .- vec(ref[key * "_x"]))) < 1e-9
            end
        end
    end
end

# ---------------------------------------------------------------------------
# Simple sig operators (entropy / kurtosis / skewness / envelope / stats)
# validated against ref/<tag>_sig.h5 (see ref_sig.m).
# ---------------------------------------------------------------------------
function test_sig_ops!(x, tag)
    ref = loadref(tag * "_sig.h5")
    @testset "$tag sig operators" begin
        @test isapprox(spectralentropy(x),  ref["entropy"][1, 1];  rtol = 1e-6)
        @test isapprox(spectralkurtosis(x), ref["kurtosis"][1, 1]; rtol = 1e-5)
        @test isapprox(spectralskewness(x), ref["skewness"][1, 1]; rtol = 1e-5)
        e = envelope(x)
        re = ref["env"][:]
        n = min(length(e.ydata), length(re))
        @test n == length(re)
        @test rdiff(e.ydata[1:n], re[1:n]) < 5e-3
        # Hilbert envelope (regression: a Float64/ComplexF64 mix-up made
        # hilb=true throw an InexactError)
        eh = envelope(x; hilb = true)
        @test length(eh.ydata) == length(e.ydata)
        @test all(isfinite, eh.ydata)
        @test minimum(eh.ydata) >= 0.0
        # a stationary sine wave has a constant Hilbert envelope = its amp
        sr = 8000
        ts = (0:(sr-1)) / sr
        e1 = envelope(Signal(sin.(2 * π * 440 * ts), sr); hilb = true)
        seg = e1.ydata[50:end-49]
        @test isapprox(sum(seg) / length(seg), 1.0; atol = 0.05)
        # FilterType variants (HalfHann / Butter) vs ref/ref_envfilt.h5
        # (MATLAB sig.envelope with the same FilterType options)
        reff = loadref("ref_envfilt.h5")
        pfx = (tag == "chord") ? "f1" : "f2"
        @test rdiff(envelope(x; filter = :HalfHann).ydata,
                    vec(reff[pfx * "_hh"])) < 1e-9
        @test rdiff(envelope(x; filter = :Butter).ydata,
                    vec(reff[pfx * "_btr"])) < 1e-7
        @test rdiff(envelope(x; filter = :Butter, cutoff = 100.0).ydata,
                    vec(reff[pfx * "_btr100"])) < 1e-7
        # the IIR path is the exact MATLAB filtfilt: tighten the tolerance
        @test rdiff(e.ydata, re) < 1e-6
        # trivial statistics (sanity)
        @test isapprox(sigmean(x), sum(x.data) / length(x.data))
        @test isapprox(siglength(x), duration(x))
        @test siglength(x; unit = :sample) == length(x)
    end
end

# ---------------------------------------------------------------------------
# New self-contained sig operators (cepstrum / simmatrix / spectro envelope)
# validated against ref/<tag>_more.h5 and ref/<tag>_specenv.h5.
# ---------------------------------------------------------------------------
function test_more_ops!(x, tag)
    ref  = loadref(tag * "_more.h5")
    ref2 = loadref(tag * "_specenv.h5")
    @testset "$tag sig more operators" begin
        # cepstrum (real)
        rc = ref["cep"][:]
        c  = cepstrum(x)
        n  = min(length(c), length(rc))
        @test n == length(rc)
        @test rdiff(c[1:n], rc[1:n]) < 1e-6
        # simmatrix (cosine similarity, full matrix)
        sm = simmatrix(x)
        rs = reshape(ref["sm"][:], size(sm, 1), size(sm, 2))
        @test rdiff(sm, rs) < 1e-6
        # spectro envelope (per-frame onset curve)
        rp = ref2["pf"][:]
        curve, rate = spectro_envelope(x)
        m = min(length(curve), length(rp))
        @test m == length(rp)
        @test rdiff(curve[1:m], rp[1:m]) < 2e-3
        # events: onset curve + a finite number of detected events
        times, _, _ = events(x)
        @test times isa Vector{Float64}
        @test all(t -> 0 <= t <= duration(x), times)
        # chunklim round-trips
        @test chunklim(1_000_000) == 1_000_000
        # aud dynamics (sanity: sensible, non-negative, density consistent)
        ot, at, dt, curve, rate = aud_events(x)
        @test length(ot) == length(at) == length(dt)
        @test all(attacktime(x) .>= 0)
        @test all(decaytime(x) .>= 0)
        @test all(aud_duration(x) .>= 0)
        d = duration(x)
        @test isapprox(eventdensity(x), length(ot) / d; rtol = 1e-9)
        @test length(fluctuation(x)) >= 1
    end
end

# ---------------------------------------------------------------------------
# sig.simatrix option combinations validated against ref/simmatrix_<tag>.h5
# (MATLAB R2026a, generated by /home/gpu/miningsuite/ref_simmatrix.m):
# all eight distances, the similarity transforms, the NaN-padded TimeLag
# view, finite K (Width 7), re-application on a Simmatrix, the Simmatrix
# metadata, and the Hanning window of the banded Standard path.
# ---------------------------------------------------------------------------
function test_simmatrix_ref!(x, tag)
    @testset "simmatrix options (ref/simmatrix_$tag.h5)" begin
        R = loadref2d("simmatrix_$tag.h5")
        # NaN-aware max absolute difference (TimeLag views are NaN-padded)
        function mdiff(a, b)
            size(a) == size(b) || return Inf
            d = 0.0
            for i in eachindex(a)
                v, w = a[i], b[i]
                isnan(v) != isnan(w) && return Inf
                if !isnan(v)
                    t = abs(v - w)
                    t > d && (d = t)
                end
            end
            return d
        end
        # NaN-aware tolerance (TimeLag views are NaN-padded)
        function tol(A)
            fin = A[.!isnan.(A)]
            return 1e-9 * maximum(abs.(fin)) + 1e-12
        end

        # ---- Standard view ----
        @test size(simmatrix(x)) == size(R["def"])
        @test mdiff(simmatrix(x), R["def"]) < tol(R["def"])
        @test mdiff(simmatrix(x; simf = "exponential"), R["exp"]) < tol(R["exp"])
        @test mdiff(simmatrix(x; dissimilar = true), R["dissim"]) < tol(R["dissim"])
        @test mdiff(simmatrix(x; half = true), R["half"]) < tol(R["half"])
        @test mdiff(simmatrix(x; half = true, simf = "exponential"),
                    R["half_exp"]) < tol(R["half_exp"])

        # ---- TimeLag view (NaN-padded) ----
        @test mdiff(simmatrix(x; view = :timelag), R["tl"]) < tol(R["tl"])
        @test mdiff(simmatrix(x; view = :timelag, half = true),
                    R["tl_half"]) < tol(R["tl_half"])
        @test mdiff(simmatrix(x; view = :timelag, K = 7), R["tl_k7"]) < tol(R["tl_k7"])
        @test mdiff(simmatrix(x; view = :timelag, K = 7, half = true),
                    R["tl_k7_half"]) < tol(R["tl_k7_half"])
        @test mdiff(simmatrix(x; view = :timelag, K = 7, simf = "exponential"),
                    R["tl_k7_exp"]) < tol(R["tl_k7_exp"])

        # ---- Other distances ----
        # `eucl` is the similarity (oneminus) form; all others are stored
        # in the dissimilarity form.
        @test mdiff(simmatrix(x; distance = :euclidean), R["eucl"]) < tol(R["eucl"])
        @test mdiff(simmatrix(x; distance = :euclidean, dissimilar = true),
                    R["eucl_dissim"]) < tol(R["eucl_dissim"])
        for (key, dist) in [("city", :cityblock), ("corr", :correlation),
                            ("cheb", :chebychev), ("ham", :hamming),
                            ("jac", :jaccard), ("spk", :spearman)]
            D = simmatrix(x; distance = dist, dissimilar = true)
            @test mdiff(D, R[key]) < tol(R[key])
        end
        # hamming / jaccard are exactly reproducible (integer mismatch counts)
        @test mdiff(simmatrix(x; distance = :hamming, dissimilar = true),
                    R["ham"]) == 0.0
        @test mdiff(simmatrix(x; distance = :jaccard, dissimilar = true),
                    R["jac"]) == 0.0

        # ---- Re-application: simmatrix of a Simmatrix (columns = frames) ----
        S1 = simmatrix(x)
        @test mdiff(simmatrix(S1), R["re"]) < tol(R["re"])
        @test mdiff(simmatrix(S1; view = :timelag), R["re_tl"]) < tol(R["re_tl"])

        # ---- Simmatrix metadata (MATLAB stores `diagwidth = lK`; K=Inf
        #      gives lK = Inf, K=7 gives 7) ----
        h5s(a) = String(map(UInt8, vec(a)))
        h5v(a) = a[1]
        @test h5s(R["def_sim"]) == "oneminus"
        @test h5s(R["exp_sim"]) == "exponential"
        @test h5s(R["def_view"]) == "s"
        @test h5s(R["tl_view"]) == "l"
        @test h5s(R["filter_view"]) == "l"
        @test isinf(h5v(R["def_diagwidth"]))
        @test isinf(h5v(R["tl_diagwidth"]))
        @test h5v(R["tl_k7_diagwidth"]) == 7
        @test h5v(R["half_flag"]) == 1
        @test h5v(R["dissim_sim"]) == 0

        # ---- Hanning window of the banded Standard path (ref win5/7/9) ----
        # The reference file stores MATLAB's full `hanning(w)` windows; the
        # banded path applies its second half (from the centre), i.e.
        # `win(ceil(length(win)/2):end)`.
        Random.seed!(42)
        Vw = rand(4, 12)
        for w in (5, 7, 9)
            wr = vec(R["win$w"])
            hK = cld(w, 2)
            win = wr[hK:length(wr)]
            Db = simmatrix(Vw; K = w, dissimilar = true)
            Dr = zeros(12, 12)
            for i in 1:12
                j = min(i + hK - 1, 12)
                for k in 1:(j - i + 1)
                    ai = Vw[:, i]; aj = Vw[:, i + k - 1]
                    na = sqrt(sum(abs2, ai)); nb = sqrt(sum(abs2, aj))
                    dij = 1 - sum(ai .* aj) / (na * nb)
                    Dr[i, i + k - 1] = dij * win[k]
                    Dr[i + k - 1, i] = dij * win[k]
                end
            end
            @test mdiff(Db, Dr) < 1e-12
        end
    end
end

# ---------------------------------------------------------------------------
# sig.novelty validated against ref/novelty_chord.h5 (MATLAB R2026a probe:
# K=Inf and finite K=7, Normal on/off — Normal is a no-op in MATLAB).
# ---------------------------------------------------------------------------
function test_novelty_ref!(x)
    isfile(joinpath(REFDIR, "novelty_chord.h5")) || return
    @testset "novelty (ref/novelty_chord.h5)" begin
        R = loadref2d("novelty_chord.h5")
        function mdiff(a, b)
            length(a) == length(b) || return Inf
            d = 0.0
            for i in 1:length(a)
                v, w = a[i], b[i]
                isnan(v) != isnan(w) && return Inf
                if !isnan(v)
                    t = abs(v - w)
                    t > d && (d = t)
                end
            end
            return d
        end
        ninf = novelty(x)
        nk7 = novelty(x; K = 7)
        @test length(ninf) == 17 && length(nk7) == 17
        @test mdiff(ninf, vec(R["n_inf"])) < 1e-12
        @test mdiff(nk7, vec(R["n_k7"])) < 1e-12
        # `Normal` is a no-op (MATLAB's `after` routine is empty)
        @test mdiff(ninf, vec(R["n_norm"])) < 1e-12
        @test mdiff(nk7, vec(R["n_k7n"])) < 1e-12
        # finite K leaves NaNs at both ends
        @test isnan(nk7[1]) && isnan(nk7[2]) && isnan(nk7[17])
        @test all(isfinite, nk7[3:16])
    end
end

# ---------------------------------------------------------------------------
# Pattern / sequence operators (self-contained, sanity-validated).
# ---------------------------------------------------------------------------
function test_pattern_seq!()
    @testset "pattern / sequence" begin
        # a sequence with the 3-gram (1,2,3) recurring three times
        tokens = [1, 2, 3, 1, 2, 3, 4, 5, 1, 2, 3, 6, 7]
        mem = pat_creatememory(tokens)
        @test !isempty(mem)
        # the recurring 3-gram must be present
        @test any(m -> m.pattern == (1, 2, 3) && m.count == 3, mem)
        @test all(m -> m.count >= 2, mem)
        # pat_analyze is an alias
        @test length(pat_analyze(tokens)) == length(mem)
        # cyclic detection on a period-2 sequence
        cyc = [1, 2, 1, 2, 1, 2, 1, 2]
        @test pat_cyclic(cyc)[1] == (2, 1.0)
        # chord grouping
        chords = group_chords([0.0, 0.0, 0.3, 0.3, 0.6], [60, 64, 65, 67, 69])
        @test length(chords) == 3
        @test chords[1] == [60, 64]
        @test chords[2] == [65, 67]
        # sequence building
        s = mus_sequence([0.0, 0.3, 0.6], [60, 62, 64])
        @test nnotes(s) == 3
        @test isapprox(ioi(s)[1], 0.3)
        # modal analysis returns a valid tonic/mode
        m = mus_modal(repeat([0, 2, 4, 7, 9], inner = 3))
        @test 0 <= m.tonic <= 11
        @test m.mode in (:major, :minor)
        @test m.score > 0
    end
end

# ---------------------------------------------------------------------------
# MIDI (mus.midi2nmat / pianoroll) and mocap (phy.mcread) — validated against
# MATLAB references (song_nmat.h5, walk_mcr.h5).
# ---------------------------------------------------------------------------
function test_midi_mocap!()
    @testset "MIDI / mocap" begin
        # --- MIDI ---
        nmat, tempo = midi2nmat(joinpath(WAVE, "song.mid"))
        @test size(nmat, 1) == 23
        rn = nothing; rt = nothing
        h5open(joinpath(REFDIR, "song_nmat.h5"), "r") do f
            rn = f["nmat"][1:23, 1:7]
            rt = f["tempo"][1, 1]
        end
        @test size(nmat) == (23, 7)
        js = nmat[sortperm(nmat[:, 6]), :]
        rs = rn[sortperm(rn[:, 6]), :]
        @test maximum(abs.(js .- rs)) < 1e-9               # all 7 columns
        @test isapprox(tempo / 1e6, rt, rtol = 1e-9)       # tempo (s/beat)
        # pianoroll
        R = pianoroll(nmat[:, 6], Int.(nmat[:, 4]), nmat[:, 7]; fs = 50)
        @test size(R, 1) == 108 - 21 + 1
        @test 0 < sum(R) < size(R, 1) * size(R, 2)
        # --- mocap ---
        m = mcread(joinpath(WAVE, "walk.tsv"))
        @test m.frames == 351
        @test m.nmarkers == 28
        @test isapprox(m.freq, 60.0)
        rd = nothing
        h5open(joinpath(REFDIR, "walk_mcr.h5"), "r") do f
            rd = f["d"]["data"][1:351, 1:84]
        end
        both = isfinite.(m.data) .& isfinite.(rd)
        @test count(both) > 20000
        @test maximum(abs.(m.data[both] .- rd[both])) == 0.0
        @test all(isnan.(m.data) .== isnan.(rd))
    end
end

# ---------------------------------------------------------------------------
# seq option parser / paramstruct / score / pulseclarity (unit-validated).
# ---------------------------------------------------------------------------
function test_seq_utils!()
    @testset "seq utils / score / pulseclarity" begin
        # seq_options
        spec = Dict(:frame => Dict(:key => "Frame", :type => "Numeric", :default => 0.1),
                    :power => Dict(:key => "Power", :type => "Boolean", :default => 0),
                    :name  => Dict(:key => "Name", :type => "String", :default => "x"))
        o = seq_options(spec, ["Frame", 0.2, "Power", 1, "Name", "hello"])
        @test o[:frame] == 0.2
        @test o[:power] == 1
        @test o[:name] == "hello"
        # paramstruct
        @test aud_paramstruct()[:domain] == "audio"
        @test mus_paramstruct()[:fields] == ["onset", "offset"]
        # score
        mem = pat_creatememory([60, 62, 64, 60, 62, 64, 67, 69, 71, 67, 69, 71])
        @test score([60, 62, 64, 60, 62, 64], mem) > 0.2
        @test score([60, 62, 64, 60, 62, 64],
                    pat_creatememory([1, 2, 3, 4, 5, 6, 7, 8])) == 0.0
        # pulseclarity: a clear 2 Hz pulse scores higher than white noise
        Random.seed!(1)
        sr = 44100
        xnoise = Signal(randn(sr) * 0.1, sr)
        t = (0:(sr - 1)) / sr
        amp = 1 .+ 0.9 * sin.(2pi * (2 * t))
        tone = sin.(2pi * (440 * t))
        xpulse = Signal(0.5 * amp .* tone, sr)
        @test pulseclarity(xpulse) > pulseclarity(xnoise)
    end
end

# ---------------------------------------------------------------------------
# Newly added operators: mus.autocor resonance, mus.play, mus.output,
# midi2hz, and the sig.Signal waveform methods.
# ---------------------------------------------------------------------------
function test_new_ops!()
    @testset "new operators" begin
        # midi2hz
        @test isapprox(midi2hz(69), 440.0; atol = 1e-9)
        @test isapprox(midi2hz(60), 261.6255653005986; rtol = 1e-12)
        @test length(midi2hz([48, 60, 72])) == 3

        # mus_autocor: resonance weighting is multiplicative
        Random.seed!(1)
        x = Signal(randn(8192) * 0.1, 8192)
        c, lags = mus_autocor(x)
        @test c[1] == 1.0
        @test length(c) == length(lags)
        # the ToiviainenSnyder curve is centred on a 0.5 s lag
        @test isapprox(resonance_weights([0.5], "ToiviainenSnyder")[1], 1.0;
                       atol = 1e-12)
        @test isapprox(resonance_weights([0.25], "ToiviainenSnyder")[1], 0.75;
                       atol = 1e-12)
        @test all(resonance_weights(lags, "ToiviainenSnyder") .== 0.0)
        # with a wider lag range the weighting is multiplicative
        cu, lu = mus_autocor(x, tmax = 1.0)
        cw, _ = mus_autocor(x, tmax = 1.0, reso = "ToiviainenSnyder")
        @test isapprox(cw, cu .* resonance_weights(lu, "ToiviainenSnyder");
                       rtol = 1e-12)
        # vanNoorden peaks near the 2.193 Hz resonance (lag ~ 0.456 s)
        @test resonance_weights([1 / 2.193], "vanNoorden")[1] > 0
        c0, _ = mus_autocor(x, reso = "no")
        @test isapprox(c0, c; rtol = 1e-14)

        # sig.Signal waveform methods
        y = Signal([0.0, 1.0, 2.0, 1.0, 0.0, -1.0, -2.0, -1.0], 8)
        @test isapprox(sum(sig_center(y).data), 0.0; atol = 1e-14)
        tone = Signal(sin.(2pi * (1.0 * (0:7) / 8)), 8)   # pure 1 Hz tone
        @test maximum(abs.(sig_detrend(tone, thr = 2.0).data)) < 1e-10
        @test all(sig_halfwave(y).data .>= 0)
        @test all(sig_fwr(y).data .>= 0)
        @test isapprox(sig_median(y, order = 3, offset = 1.0).data[2], 0.0;
                       atol = 1e-14)
        @test sig_sindex(y, 0.25) == 2
        @test length(sig_resample(y, 4)) >= 3   # causal FIR loses edge samples
        # trim: 120 samples of silence followed by a tone
        z = Signal(vcat(zeros(120),
                        sin.(2pi * 440 * (0:179) / 8192)), 8192)
        zt, st = sig_trim(z)
        @test st > 1
        @test length(zt) < length(z)
        ye = sig_extract(y, 0.25, 0.75)
        @test ye.data == y.data[3:7]

        # mus_score + mus_play + mus_output on a repetitive 24-note motif
        motif = [60, 62, 64, 65, 67, 72]
        notes = [Dict(:chro => motif[(i - 1) % 6 + 1], :ons => 0.2 * (i - 1),
                      :dur => 0.2, :chan => 0) for i in 1:24]
        sq = mus_score(notes)
        @test length(sq.content) == 24
        snd = mus_play(sq)
        @test isapprox(duration(snd), 4.8; atol = 0.05)
        td = mktempdir()
        try
            fname = joinpath(td, "out.txt")
            npat = mus_output(sq, fname)
            lines = readlines(fname)
            @test npat > 0
            @test count(l -> startswith(l, "pattern"), lines) == npat
            @test count(l -> startswith(l, "occurrence"), lines) > 0
            # note table: 24 lines of "chro, onset, offset"
            notelines = filter(l -> l[1] != '#' && !startswith(l, "pattern") &&
                                    !startswith(l, "occurrence"), lines)
            @test length(notelines) == 24
        finally
            rm(td, force = true, recursive = true)
        end
    end
end

# ---------------------------------------------------------------------------
# Operators validated against /home/gpu/miningsuite/ref/ref_new.h5
# (generated by the original MATLAB code: ref_new.m)
# ---------------------------------------------------------------------------
function test_ref_new!()
    @testset "ref_new operators" begin
        R = loadref("ref_new.h5")

        # mus_pitch on a scored MIDI sequence
        sq = mus_score(joinpath(WAVE, "song.mid"))
        d = mus_pitch(sq)
        ref = vec(R["pitch_seq"]); reft = vec(R["pitch_seq_t"])
        @test length(d.ydata) == length(ref)
        @test length(d.xdata) == length(reft)
        @test maximum(abs.(d.ydata .- ref)) < 1e-10
        @test maximum(abs.(d.xdata .- reft)) < 1e-9
        di = mus_pitch(sq, inter = true)
        refi = vec(R["pitch_inter"])
        @test maximum(abs.(di.ydata .- refi)) < 1e-10
        @test maximum(abs.(di.xdata .- reft[1:end-1])) < 1e-9

        # mus_tempo (Pattern semantics: one tempo per gap)
        s2 = sequence(0.5 * (0:7), 60 .+ (0:7))
        dt2 = mus_tempo(s2)
        reft2 = vec(R["tempo_pattern"])
        @test length(dt2.ydata) == length(reft2)
        @test maximum(abs.(dt2.ydata .- reft2)) < 1e-12

        # mus_spectrum: Hz / Cent / Collapsed (chord + ragtime)
        for tag in ("chord", "ragtime")
            x = loadwav(joinpath(WAVE, tag * ".wav"))
            dhz = mus_spectrum(x, min = 100, max = 5000, reso = "no")
            refh = vec(R[tag * "_spec_hz"]); refhx = vec(R[tag * "_spec_hz_x"])
            @test length(dhz.ydata) == length(refh)
            @test rdiff(dhz.ydata, refh) < 1e-8
            @test maximum(abs.(dhz.xdata .- refhx)) < 1e-6
            dce = mus_spectrum(x, min = 100, max = 5000, cent = true, reso = "no")
            refc = vec(R[tag * "_spec_cent"])
            refo = Float64(R[tag * "_spec_cent_origin"][1])
            @test length(dce.ydata) == length(refc)
            @test rdiff(dce.ydata, refc) < 1e-8
            @test dce.origin == refo
            dco = mus_spectrum(x, min = 100, max = 5000, cent = true,
                               collapsed = true, reso = "no")
            refco = vec(R[tag * "_spec_collapsed"])
            @test length(dco.ydata) == length(refco)
            @test rdiff(dco.ydata, refco) < 1e-8

            # on the MATLAB flux curve (default resonance is a no-op there)
            flrate = Float64(R[tag * "_flux_rate"][1])
            fl = Signal(vec(R[tag * "_flux"]), Int(round(flrate)))
            df = mus_spectrum(fl)
            reff = vec(R[tag * "_spec_flux"]); reffx = vec(R[tag * "_spec_flux_x"])
            @test length(df.ydata) == length(reff)
            @test rdiff(df.ydata, reff) < 1e-8
            @test maximum(abs.(df.xdata .- reffx)) < 1e-6

            # peaks with Reso / First on the same curve. The x-axis must use
            # MATLAB's on-the-fly formula x(k) = (k + Sstart·Srate)·(1/Srate)
            # element by element; the addition-based Sstart + k/Srate differs
            # by 1 ulp at ~30% of points and can flip the `< reso` test.
            flx0 = Float64(vec(R[tag * "_flux_sstart"])[1])
            s0 = flx0 * flrate
            invr = 1 / flrate
            tx = Vector{Float64}(undef, length(fl.data))
            for k in 0:length(fl.data) - 1
                tx[k + 1] = (k + s0) * invr
            end
            r1 = peaks(fl.data; xaxis = tx, reso = 0.2)
            ref1 = vec(R[tag * "_peaks_reso"]); ref1p = vec(R[tag * "_peaks_reso_pp"])
            r2 = peaks(fl.data; xaxis = tx, reso = 0.2, resofirst = true)
            ref2 = vec(R[tag * "_peaks_resofirst"])
            @test length(r1.exact_pos) == length(ref1)
            @test length(r2.exact_pos) == length(ref2)
            if !isempty(ref1)
                @test maximum(abs.(r1.exact_pos .- ref1)) < 1e-9
                @test maximum(abs.(r1.pos .- ref1p)) < 1e-9
            end
            if !isempty(ref2)
                @test maximum(abs.(r2.exact_pos .- ref2)) < 1e-9
            end
        end

        # point_diff on the walk mocap (velocity + acceleration)
        mcr = mcread(joinpath(WAVE, "walk.tsv"))
        @test mcr.freq == Float64(R["point_rate"][1])
        p = point(mcr)
        F, M, _ = size(p.data)
        dv = point_diff(p, 1)
        refv = reshape(R["point_vel"], (F, M, 3))
        @test size(dv.data) == size(refv)
        good = trues(F, M, 3); good[:, 2, :] .= false; good[:, 6, :] .= false
        @test maximum(abs.(dv.data[good] .- refv[good])) < 1e-8
        da = point_diff(p, 2)
        refa = reshape(R["point_acc"], (F, M, 3))
        @test size(da.data) == size(refa)
        @test maximum(abs.(da.data[good] .- refa[good])) < 1e-6

        # PCHIP fill (point_fill) vs the MATLAB pchip reference
        xg = Int.(vec(R["pchip_x"])); yg = vec(R["pchip_y"])
        gap = Int.(vec(R["pchip_gap"]))
        dd = zeros(length(xg), 1, 3)
        dd[:, 1, 1] = yg
        dd[gap, 1, 1] .= NaN
        pf = point_fill(point(dd))
        refp = vec(R["pchip_ref"])
        @test !any(isnan, pf.data)
        @test maximum(abs.(pf.data[gap, 1, 1] .- refp)) < 1e-10
    end
end

# ---------------------------------------------------------------------------
# Signal & reference validation tests (require reference data files)
# ---------------------------------------------------------------------------
if HAS_REFDATA

@testset "chord.wav" begin
    ref = loadref("chord_ref.h5")
    x   = loadwav(joinpath(WAVE, "chord.wav"))
    test_core_features!(x, ref, "chord")
    test_extended_features!(x, ref, "chord")
    test_sig_ops!(x, "chord")
    test_mus_ops!(x, "chord")
    test_mus_tempo!(x, "chord")
    test_pulseclarity!(x, "chord")
    test_roughness!(x, "chord")
    test_more_ops!(x, "chord")
    test_simmatrix_ref!(x, "chord")
    test_novelty_ref!(x)
end

@testset "ragtime.wav" begin
    ref = loadref("ragtime_ref.h5")
    x   = loadwav(joinpath(WAVE, "ragtime.wav"))
    test_core_features!(x, ref, "ragtime")
    test_extended_features!(x, ref, "ragtime")
    test_sig_ops!(x, "ragtime")
    test_mus_ops!(x, "ragtime")
    test_mus_tempo!(x, "ragtime")
    test_pulseclarity!(x, "ragtime")
    test_roughness!(x, "ragtime")
    test_more_ops!(x, "ragtime")
    test_simmatrix_ref!(x, "ragtime")
end

# self-contained pattern / sequence operators (no reference data needed)
test_pattern_seq!()

# MATLAB-compatible namespace modules (sig/aud/mus/seq/pat/phy/vid/abst)
include(joinpath(PKGDIR, "test", "test_api_namespaces.jl"))
_api_wav = joinpath(WAVE, "chord.wav")
test_api_namespaces!(loadwav(_api_wav), _api_wav)

# MIDI / mocap I-O (validated against MATLAB references)
test_midi_mocap!()

# seq option parser / paramstruct / score / pulseclarity
test_seq_utils!()

# self-contained unit tests for the core source files
# (SigFramework.jl / SigMore.jl / Flux.jl / SeqModel.jl)
include(joinpath(PKGDIR, "test", "test_units.jl"))
test_sigframework_units!()
include(joinpath(PKGDIR, "test", "test_sigframework.jl"))
test_sigframework_full!()
test_sigmore_units!()
test_flux_units!()
test_seqmodel_units!()
include(joinpath(PKGDIR, "test", "test_seqmodel.jl"))
test_seqmodel!()

# newly added operators (autocor resonance, play/output, midi2hz, sig methods)
test_new_ops!()

# operators validated against the ref_new.h5 MATLAB reference
test_ref_new!()

# mirfeatures battery (self-contained, synthetic AM tone)
include(joinpath(PKGDIR, "test", "test_mirfeatures.jl"))
test_mirfeatures!()

# emotion prediction (miremotionPT port, MATLAB R2026a ground truth)
include(joinpath(PKGDIR, "test", "test_emotionpt.jl"))
test_emotionpt!()

# ---------------------------------------------------------------------------
# sig.flux / aud.flux options (Median, Halfwave, Dist, Inc) validated against
# the ref/ref_flux.h5 MATLAB R2026a reference (see /home/gpu/miningsuite/
# ref_flux.m). This also pins the flux time axis (Sstart = fsize/2 + hop,
# Srate = frame rate), which the default-framing tests alone cannot catch.
# ---------------------------------------------------------------------------
function test_flux_options!()
    @testset "flux options (ref_flux.h5)" begin
        R = loadref("ref_flux.h5")
        for tag in ("chord", "ragtime")
            x = loadwav(joinpath(WAVE, tag * ".wav"))

            # ---- sig.flux: distance / one-sided / median / halfwave ----
            for (name, kw) in [
                ("def",      Dict()),
                ("inc",      Dict(:Inc => 1)),
                ("city",     Dict(:Dist => "City")),
                ("cityinc",  Dict(:Dist => "City", :Inc => 1)),
                ("med",      Dict(:Median => [0.2 1.3])),
                ("hw",       Dict(:Halfwave => 1)),
                ("medhw",    Dict(:Median => [0.2 1.3], :Halfwave => 1)),
                ("incmedhw", Dict(:Inc => 1, :Median => [0.2 1.3],
                                   :Halfwave => 1)),
                ("med05",    Dict(:Median => [0.05 0.5])),
                ]
                f = sig.flux(x; kw...)
                ref = vec(R[tag * "_" * name])
                @test length(f.ydata) == length(ref)
                @test rdiff(f.ydata, ref) < 1e-9
            end

            # time axis: first sample at fsize/2 + hop, spaced by one hop
            f = sig.flux(x)
            rate = Float64(R[tag * "_rate"][1])
            reft = Float64(R[tag * "_sstart"][1]) .+ (0:length(f.ydata)-1) / rate
            @test maximum(abs.(f.xdata .- reft)) < 1e-9

            # non-default framing (fsize=0.1, fhop=0.25) shifts Sstart
            f = sig.flux(x, FrameSize = 0.1, FrameHop = 0.25,
                         Median = [0.2 1.3])
            @test rdiff(f.ydata, vec(R[tag * "_f10med"])) < 1e-9
            r10 = Float64(R[tag * "_f10rate"][1])
            reft10 = Float64(R[tag * "_f10sstart"][1]) .+
                     (0:length(f.ydata)-1) / r10
            @test maximum(abs.(f.xdata .- reft10)) < 1e-9
            f = sig.flux(x, FrameSize = 0.1, FrameHop = 0.25,
                         Dist = "City", Inc = 1)
            @test rdiff(f.ydata, vec(R[tag * "_f10cityinc"])) < 1e-9

            # ---- aud.flux: per-subband distance / one-sided ------------
            for (name, nch, kw) in [
                ("audfb",     10, Dict()),
                ("audinc",    10, Dict(:Inc => 1)),
                ("audcity",   10, Dict(:Dist => "City")),
                ("audgam",    10, Dict(:SubBand => "Gammatone")),
                ("audgaminc", 10, Dict(:SubBand => "Gammatone", :Inc => 1)),
                ]
                m = aud.flux(x; kw...)
                ref = reshape(vec(R[tag * "_" * name]), (nch, :))'
                @test size(m) == size(ref)
                @test maximum(abs.(m .- ref)) / maximum(abs.(ref)) < 1e-9
            end
            # 2-channel bank: the bandpass itself has a pre-existing ~1e-4
            # relative precision gap vs MATLAB (see AUDIT.md), so allow more.
            m = aud.flux(x, SubBand = "2Channels", Inc = 1)
            ref = reshape(vec(R[tag * "_aud2inc"]), (2, :))'
            @test size(m) == size(ref)
            @test maximum(abs.(m .- ref)) / maximum(abs.(ref)) < 1e-3

            # ---- declared-but-not-applied options are rejected ---------
            @test_throws ArgumentError sig.flux(x, Complex = 1)
            @test_throws ArgumentError sig.flux(x, Gaps = 1)
            @test_throws ArgumentError sig.flux(x, BackSmooth = "x")
            @test_throws ArgumentError sig.flux(x, Median = [0.2])
            @test_throws ArgumentError sig.flux(x, Median = [-0.2 1.3])
            @test_throws ArgumentError aud.flux(x, Median = [0.2 1.3])
            @test_throws ArgumentError aud.flux(x, Halfwave = 1)
            @test_throws ArgumentError aud.flux(x, Dist = "Cosine")
        end
    end
end

test_flux_options!()

# ---------------------------------------------------------------------------
# sig.spectrum option coverage, validated against the MATLAB R2026a
# reference in ref/{chord,ragtime,short}_specopts.h5 (generated by
# /home/gpu/miningsuite/ref_specopts.m). The input waveform is read from
# the h5 (MATLAB's own decoded samples), so the comparison is limited to
# FFT implementation differences (FFTW vs MATLAB fft, ~1e-13 relative).
#
# Coverage: N-policy (MinRes/Res/Length/ZeroPad/WarningRes/OctaveRatio
# incl. the Min=0 octave quirk), Min/Max cropping, Normal (always L2),
# NormalLength, Power, Prod/Sum harmonics, log/dB (incl. dB cropping),
# TimeSmooth / Smooth / Gauss (head normalisation + axis orientation),
# Phase (suppression + uncropped-length quirk + framed per-frame matrix),
# Spectrum-input early return, windows, and the Constant-Q branch
# (band centres, Q = 1/(r-1), framed CQT).
# ---------------------------------------------------------------------------
const SPEC_OPTS_CASES = [
    # --- linear, unframed: N policy / cropping / axis ---
    ("min100",      Dict(:Min => 100)),
    ("max2000",     Dict(:Max => 2000)),
    ("minmax",      Dict(:Min => 100, :Max => 1000)),
    ("minres05",    Dict(:MinRes => 0.5)),
    ("minres2",     Dict(:MinRes => 2)),
    ("minres5",     Dict(:MinRes => 5)),
    ("wr1",         Dict(:MinRes => 5, :WarningRes => 1)),
    ("res10",       Dict(:Res => 10)),
    ("res30",       Dict(:Res => 30)),
    ("len4096",     Dict(:Length => 4096)),
    ("len131072",   Dict(:Length => 131072)),
    ("zeropad2",    Dict(:ZeroPad => 2)),
    # --- linear, unframed: post-processing ---
    ("norm",        Dict(:Normal => 1)),
    ("norm3",       Dict(:Normal => 3)),
    ("norml",       Dict(:NormalLength => 1)),
    ("normboth",    Dict(:Normal => 1, :NormalLength => 1)),
    ("power",       Dict(:Power => 1)),
    ("powerdb",     Dict(:Power => 1, :dB => 1)),
    ("db",          Dict(:dB => 1)),
    ("db80",        Dict(:dB => 80)),
    ("log",         Dict(:log => 1)),
    ("oct1",        Dict(:OctaveRatio => 1, :MinRes => 6)),
    ("oct100",      Dict(:OctaveRatio => 1, :MinRes => 6, :Min => 100)),
    ("oct4",        Dict(:OctaveRatio => 4, :MinRes => 12, :Min => 100)),
    ("prod2",       Dict(:Prod => 2)),
    ("prod24",      Dict(:Prod => [2 4])),
    ("sum2",        Dict(:Sum => 2)),
    ("hann",        Dict(:Window => "hann")),
    ("rect",        Dict(:Window => "rect")),
    ("phase",       Dict(:Phase => true)),
    ("phase_min",   Dict(:Phase => true, :Min => 100)),
    # --- spectrum input (main.m early return, after stages only) ---
    ("specin_min",  Dict(:Min => 100)),
    ("specin_ts",   Dict(:TimeSmooth => 10)),
    # --- framed ---
    ("frame",       Dict(:Frame => true)),
    ("frame_minmax",Dict(:Frame => true, :Min => 100, :Max => 2000)),
    ("frame_res",   Dict(:Frame => true, :Res => 30)),
    ("frame_len",   Dict(:Frame => true, :Length => 1024)),
    ("frame_minres",Dict(:Frame => true, :MinRes => 10)),
    ("frame_zeropad",Dict(:Frame => true, :ZeroPad => 2)),
    ("frame_norm",  Dict(:Frame => true, :Normal => 1)),
    ("frame_norml", Dict(:Frame => true, :NormalLength => 1)),
    ("frame_ts10",  Dict(:Frame => true, :TimeSmooth => 10)),
    ("frame_ts20",  Dict(:Frame => true, :TimeSmooth => 20)),
    ("frame_smooth",Dict(:Frame => true, :Smooth => 10)),
    ("frame_gauss", Dict(:Frame => true, :Gauss => 10)),
    ("frame_g5ts5", Dict(:Frame => true, :Gauss => 5, :TimeSmooth => 5)),
    ("frame_phase", Dict(:Frame => true, :Phase => true)),
    ("frame_tspn",  Dict(:Frame => true, :TimeSmooth => 10,
                         :Power => 1, :Normal => 1)),
    ("frame_db80",  Dict(:Frame => true, :dB => 80)),
    ("frame_hann",  Dict(:Frame => true, :Window => "hann")),
    # --- constant-Q ---
    ("cqt1",        Dict(:ConstantQ => 1, :Min => 100, :Max => 4000)),
    ("cqt12",       Dict(:ConstantQ => 12, :Min => 100, :Max => 4000)),
    ("cqt_min0",    Dict(:ConstantQ => 1, :Max => 8000)),
    ("cqt_frame",   Dict(:ConstantQ => 1, :Min => 100, :Max => 2000,
                         :Frame => true)),
    ("cqt_ts",      Dict(:ConstantQ => 1, :Min => 100, :Max => 2000,
                         :Frame => true, :TimeSmooth => 10)),
]

function test_spectrum_options!()
    @testset "spectrum options (ref_*_specopts.h5)" begin
        for base in ("chord", "ragtime", "short")
            path = joinpath(REFDIR, base * "_specopts.h5")
            isfile(path) || continue
            R = loadref2d(base * "_specopts.h5")
            x = Signal(vec(R["waveform"]), Int(Float64(R["sr"][1])))

            for (name, kw) in SPEC_OPTS_CASES
                Y = R["Y_" * name]
                # Hdf5.jl squeezes MATLAB's N×1 column vectors to Vectors
                Y = Y isa AbstractVector ? reshape(Y, :, 1) : Y
                fx = vec(R["x_" * name])
                if name == "specin_min"
                    r = sig.spectrum(sig.spectrum(x); kw...)
                elseif name == "specin_ts"
                    r = sig.spectrum(sig.spectrum(x, Frame = true); kw...)
                else
                    r = sig.spectrum(x; kw...)
                end
                S = r.S
                S_ = S isa AbstractVector ? reshape(S, :, 1) : S
                @test size(S_) == size(Y)
                @test maximum(abs.(S_ .- Y)) <
                      1e-9 * maximum(abs.(Y)) + 1e-9
                @test length(r.f) == length(fx)
                @test maximum(abs.(r.f .- fx)) < 1e-6 * maximum(abs.(fx))

                if haskey(R, "ph_" * name)
                    @test r.phase !== nothing
                    # MATLAB stores phase as real angles (`out.apply(@angle)`)
                    phj = r.phase
                    phj_ = phj isa AbstractVector ? reshape(phj, :, 1) : phj
                    phr = R["ph_" * name]
                    phr = phr isa AbstractVector ? reshape(phr, :, 1) : Matrix(phr)
                    @test size(phj_) == size(phr)
                    if size(phj_) == size(Y)
                        mask = Y .> 1e-8 * maximum(abs.(Y))
                        if any(mask)
                            dph = abs.(angle.(exp.(1im * (phj_[mask] .- phr[mask]))))
                            @test maximum(dph) < 1e-6
                        end
                    else
                        # Phase is not cropped by Min/Max (MATLAB quirk):
                        # compare the full-length arrays element-wise.
                        dph = abs.(angle.(exp.(1im * (phj_ .- phr))))
                        @test maximum(dph) < 1e-5
                    end
                else
                    @test r.phase === nothing
                end
            end

            # Normal is an on/off switch: Normal=1 and Normal=3 must be
            # identical (MATLAB always divides by apply(@norm))
            @test rdiff(vec(R["Y_norm"]), vec(R["Y_norm3"])) < 1e-15

            # declared-but-unused options are rejected (MATLAB errors too)
            @test_throws ArgumentError sig.spectrum(x, AlongBands = 1)
            @test_throws ArgumentError sig.spectrum(x, Collapsed = 1)
            @test_throws ArgumentError sig.spectrum(x, Rapid = 1)
            @test_throws ArgumentError sig.spectrum(x, Enhanced = 1)
        end
    end
end

test_spectrum_options!()


# ---------------------------------------------------------------------------
# General zero-phase filtfilt (arbitrary order) validated against the MATLAB
# R2026a filtfilt defaults in ref/ref_filtfilt.h5 (see ref_filtfilt.m).
# ---------------------------------------------------------------------------
function test_filtfilt!()
    @testset "filtfilt (MATLAB R2026a defaults)" begin
        R = loadref("ref_filtfilt.h5")
        x  = vec(R["x"])
        b  = vec(R["b"])
        a2 = Float64(R["a2"][1])
        bw = vec(R["bw"]) ; aw = vec(R["aw"]) ; bh = vec(R["bh"])
        a1 = [1.0, -a2]

        # first-order IIR — bit-exact
        @test filtfilt(b, a1, x) == vec(R["y1"])
        # 3rd-order Butterworth lowpass
        @test rdiff(filtfilt(bw, aw, x), vec(R["y2"])) < 1e-9
        # 400-tap FIR (half-Hann); M=400 -> Lp = 1197 > n/… full padding path
        @test rdiff(filtfilt(bh, [1.0], x), vec(R["y3"])) < 1e-7
        # short signal: Lp capped by n-1 (n = 30 < 3*M)
        xs = collect(Float64, 1:30)
        @test rdiff(filtfilt(bw, aw, xs), vec(R["y4"])) < 1e-9
        @test filtfilt(b, a1, xs) == vec(R["y5"])
        # filtfilt1 (specialised first-order path) is identical to filtfilt
        @test filtfilt1(x, a2, b[1]) == filtfilt(b, a1, x)
        @test filtfilt1(xs, a2, b[1]) == filtfilt(b, a1, xs)
        # constant input: the padded signal is constant, so the output is the
        # DC gain everywhere (zero-phase, steady-state initial conditions)
        dc = sum(bw) / sum(aw)
        yc = filtfilt(bw, aw, ones(512))
        @test maximum(abs.(yc .- dc)) < 1e-12 * abs(dc)
        # a1 normalisation is honoured (b/a scaled by the same constant)
        @test filtfilt(2bw, 2aw, x) ≈ filtfilt(bw, aw, x)
    end
end

test_filtfilt!()

# full `aud` chain validated against the MATLAB binary references
# (filterbank / spectrum / mfcc / flux / ellip). Skipped when the reference
# dumps (or chord.wav) are not present on this machine.
const _AUDREF_DIR = get(ENV, "AUDREF_DIR", "/home/gpu/miningsuite/ref/audref")
const _CHORD_WAV  = get(ENV, "CHORD_WAV", "/home/gpu/miningsuite/chord.wav")
if isdir(_AUDREF_DIR) && isfile(_CHORD_WAV)
    using WAV
    include(joinpath(PKGDIR, "test", "audref_lib.jl"))
    _d, _sr, _bits, _ch = WAV.wavread(_CHORD_WAV; format = "int")
    _x = Signal(vec(Float64.(_d) / Float64(2) ^ (Int(_bits) - 1)), Int(_sr))
    run_audref_tests!(_x, Float64(_sr))
else
    @info "audref references not found; skipping aud-chain reference tests."
end

# ---------------------------------------------------------------------------
# MP3 input (mpg123_jll; mirrors the MATLAB `sig.read` mp3read fallback)
# ---------------------------------------------------------------------------
const _BEETHOVEN_MP3 = get(ENV, "BEETHOVEN_MP3",
                           joinpath(WAVE, "beethoven.mp3"))
if isfile(_BEETHOVEN_MP3)
    @testset "MP3 (mpg123)" begin
        # full decode: samples × channels at the native rate
        d, sr = loadaudio_raw(_BEETHOVEN_MP3; delay = 0)
        @test sr == 44100
        @test size(d, 2) == 2
        @test size(d, 1) == 6742656
        @test !any(isnan, d)
        @test maximum(abs.(d)) <= 1
        # default: MATLAB mp3read drops its 2257-sample warm-up delay
        d2, sr2 = loadaudio_raw(_BEETHOVEN_MP3)
        @test sr2 == sr
        @test size(d2, 1) == size(d, 1) - 2257
        @test d2 == d[2258:end, :]
        # sig.signal: mono mix by default, channels selectable
        x = sig.signal(_BEETHOVEN_MP3)
        @test x.sr == 44100
        @test length(x) == size(d2, 1)
        @test x.data == vec(sum(d2; dims = 2)) / 2
        xm = sig.signal(_BEETHOVEN_MP3; Mix = false)
        @test length(xm) == 2
        @test xm[1].data == d2[:, 1]
        @test xm[2].data == d2[:, 2]
        @test sig.signal(_BEETHOVEN_MP3; Channel = 2).data == d2[:, 2]
        # loadwav / sig.read agree with the mix above
        @test loadwav(_BEETHOVEN_MP3).data == x.data
        @test sig.read(_BEETHOVEN_MP3).data == x.data
        # deterministic decode
        d3, _ = loadaudio_raw(_BEETHOVEN_MP3; delay = 0)
        @test d3 == d
        # edge cases: mono and shorter than the 2257-sample delay
        mp = joinpath(WAVE, "beethoven_mono.mp3")
        mt = joinpath(WAVE, "beethoven_tiny.mp3")
        if isfile(mp)
            dm, _ = loadaudio_raw(mp; delay = 0)
            @test size(dm, 2) == 1
            dm2, _ = loadaudio_raw(mp)
            @test size(dm2, 1) == size(dm, 1) - 2257
        end
        if isfile(mt)
            dt, _ = loadaudio_raw(mt)
            @test size(dt, 1) == 882   # delay guard: shorter than 2257 -> keep all
        end
        # libsndfile path (AIFF / FLAC): values must match the MP3 decode up to
        # the file format's quantisation (16-bit AIFF, 24-bit FLAC)
        for (tag, tol) in [("beethoven_flac.flac", 1e-6),
                           ("beethoven_aiff.aiff", 3e-5)]
            p = joinpath(WAVE, tag)
            if isfile(p)
                dl, srl = loadaudio_raw(p)
                @test srl == 44100
                @test size(dl) == (88200, 2)
                @test maximum(abs.(dl - d[1:88200, :])) < tol
            end
        end
    end
else
    @info "beethoven.mp3 not found; skipping MP3 tests."
end

else
    @info "Reference data files not found (REFDIR=$REFDIR); skipping validation tests. These are required for full testing but validation is designed for local development. CI/CD can run with this configuration."
end

# ---------------------------------------------------------------------------
# Visualization layer (Makie / CairoMakie, headless figures + PNG export)
# ---------------------------------------------------------------------------
if HAS_REFDATA
    include(joinpath(PKGDIR, "test", "test_plot.jl"))
    xviz = loadwav(joinpath(WAVE, "chord.wav"))
    test_visualization!(xviz)
end

println("\nALL TESTS COMPLETE")
