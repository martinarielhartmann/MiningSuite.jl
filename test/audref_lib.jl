# audref_lib.jl — shared validation of the Julia `aud` chain against the
# MATLAB R2026a binary references. Used by test/test_audref.jl (standalone)
# and test/runtests.jl (guarded). Pure test logic; no top-level execution.

using Test
using Printf
using Miningsuite

const AUDREF_DIR = get(ENV, "AUDREF_DIR", "/home/gpu/miningsuite/ref/audref")
const CHORD_WAV  = get(ENV, "CHORD_WAV", "/home/gpu/miningsuite/chord.wav")

function loadbin_from(dir, name)
    hdr = strip(read(joinpath(dir, name * ".hdr"), String))
    d = parse.(Int, filter(!isempty, split(hdr, r"[ ,\[\]]")))
    x = reinterpret(Float64, read(joinpath(dir, name * ".bin")))
    return reshape(x, Tuple(d))
end

loadbin(name) = loadbin_from(AUDREF_DIR, name)

# Remove all size-1 dimensions (refs store (n,1,chan); Julia uses (n,chan)).
function squeeze_all(A)
    for d in reverse(1:ndims(A))
        if size(A, d) == 1
            A = dropdims(A, dims = d)
        end
    end
    return A
end

# max abs diff after squeezing singleton dims; empty refs match empty results.
function mdiff(mine, ref)
    mine = squeeze_all(mine)
    ref = squeeze_all(ref)
    if any(size(ref).== 0) || any(size(mine).== 0)
        return (any(size(ref).== 0) && any(size(mine).== 0)) ? 0.0 : Inf
    end
    size(mine) == size(ref) || return Inf
    return maximum(abs.(mine .- ref))
end

"""Run the full aud-chain validation. `x` is a Signal, `sr` its rate (Float64)."""
function run_audref_tests!(x, sr)
    @testset "aud chain vs MATLAB reference" begin
        # ---- filterbank (elliptic / gammatone / 2-channel) ----------------
        @test mdiff(sig_filterbank_iir(x.data, sr, vcat(-Inf, 50.0 * 2.0 .^ (0:1:8), Inf); order = 2),
                  loadbin("manual9")) < 1e-9
        @test mdiff(gammatone_filter(x.data, sr, 10), loadbin("gammatone10")) < 1e-9
        @test mdiff(gammatone_filter(x.data, sr, 3), loadbin("gammatone3")) < 1e-9
        @test mdiff(gammatone_filter(x.data, sr, 10; lowF = 100), loadbin("gammatone10_low100")) < 1e-9

        # ---- aud.spectrum (all variants) ----------------------------------
        @test mdiff(aud_spectrum(x; band = :Mel), loadbin("audspec_mel")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Bark), loadbin("audspec_bark")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Freq, fmin = 100, fmax = 5000), loadbin("audspec_freq")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Freq, fmin = 0, fmax = 10000, db = Inf), loadbin("audspec_db")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Freq, fmin = 0, fmax = 10000, log = 1, db = 120), loadbin("audspec_logdb")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Mel, mask = 1), loadbin("audspec_mel_mask")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Mel, terhardt = 1), loadbin("audspec_mel_terhardt")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Freq, fmin = 0, fmax = 2000, power = 1), loadbin("audspec_pow")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Mel, frame = 1), loadbin("audspec_melf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Bark, frame = 1), loadbin("audspec_barkf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Freq, fmin = 100, fmax = 5000, frame = 1), loadbin("audspec_freqf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Freq, fmin = 0, fmax = 10000, db = Inf, frame = 1), loadbin("audspec_dbf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Freq, fmin = 0, fmax = 10000, log = 1, db = 120, frame = 1), loadbin("audspec_logdbf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Mel, mask = 1, frame = 1), loadbin("audspec_mel_maskf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Mel, terhardt = 1, frame = 1), loadbin("audspec_mel_terhardtf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Freq, fmin = 0, fmax = 2000, power = 1, frame = 1), loadbin("audspec_powf")) < 1e-9

        # ---- aud.spectrum (expanded coverage: combination features) ---------
        @test mdiff(aud_spectrum(x; band = :Mel, mask = 1, terhardt = 1), loadbin("audspec_mel_mask_terhardt")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Mel, mask = 1, terhardt = 1, frame = 1), loadbin("audspec_mel_mask_terhardtf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Mel, power = 1, frame = 1), loadbin("audspec_mel_powerf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Mel, power = 1, mask = 1, frame = 1), loadbin("audspec_mel_power_maskf")) < 1e-9
        @test mdiff(aud_spectrum(x; band = :Mel, power = 1, terhardt = 1, frame = 1), loadbin("audspec_mel_power_terhardtf")) < 1e-9

        # ---- aud.mfcc (with Delta) ----------------------------------------
        @test mdiff(mfcc(x), loadbin("mfcc")) < 1e-9
        @test mdiff(mfcc(x; delta = 1), loadbin("mfcc_delta")) < 1e-9
        @test mdiff(mfcc(x; delta = 2), loadbin("mfcc_delta2")) < 1e-9
        @test mdiff(mfcc(x; nbbands = 30, rank = 1:8), loadbin("mfcc30")) < 1e-9
        @test mdiff(mfcc(x; frame = 1), loadbin("mfccf")) < 1e-9
        @test mdiff(mfcc(x; frame = 1, delta = 1), loadbin("mfcc_deltaf")) < 1e-9
        @test mdiff(mfcc(x; frame = 1, delta = 2), loadbin("mfcc_delta2f")) < 1e-9
        @test mdiff(mfcc(x; frame = 1, nbbands = 30, rank = 1:8), loadbin("mfcc30f")) < 1e-9

        # ---- aud.flux ------------------------------------------------------
        @test mdiff(aud_flux(x)', loadbin("audflux9")) < 1e-7

        # ---- ellip (sos + filtered output) spot cases ----------------------
        xtest = vec(loadbin("xtest"))
        for case in [1, 10, 14, 19]
            d = joinpath(AUDREF_DIR, @sprintf("ellip%02d", case))
            spec = loadbin_from(d, "spec")          # [n rp rs w1 w2 form]
            n, rp, rs, w1, w2, form = spec[1], spec[2], spec[3], spec[4], spec[5], spec[6]
            sosref = loadbin_from(d, "sos")
            gref = loadbin_from(d, "g")[1]
            yref = vec(loadbin_from(d, "y"))

            Wn = form == 3 ? [w1, w2] : w1
            z, p, k = ellip(Int(n), rp, rs, Wn, Int(form))
            sos, g = zp2sos(z, p, k)
            @test mdiff(sos, sosref) < 1e-9
            @test abs(g - gref) < 1e-9
            @test mdiff(df2tsos_filter(xtest, sosref, gref), yref) < 1e-6
        end
    end
    return nothing
end
