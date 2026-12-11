# test_mirfeatures.jl — self-contained unit tests for the `mirfeatures`
# feature battery (`features`), the MATLAB `mirfeatures` port.
#
# A synthetic 440 Hz tone with |sin(2*pi*4*t)| amplitude modulation (8 Hz
# modulation rate) has known properties the battery should recover:
#   * rhythm tempo near 160 BPM (8 onsets/s x 20), onsets every ~0.125 s
#   * spectral centroid near 440 Hz, brightness near 0.44
#   * timbre zero-crossing rate near 440 Hz
#   * chroma peak on pitch class A (10), key A minor (22)
#   * with `Stat = true` the dynamics rms curve has period ~8 Hz
# All tests are self-contained (no reference data).

using Test
using Statistics

const MF = Miningsuite

# recursive NaN/Inf check over the feature tree
function _mf_finite!(node)
    if node isa Dict
        for (_, v) in node
            _mf_finite!(v)
        end
    elseif node isa AbstractArray
        @test all(isfinite.(node))
    end
    return nothing
end

# number of leaves (non-dict values) in the tree
function _mf_nleaves(node)
    if node isa Dict
        n = 0
        for (_, v) in node
            n += _mf_nleaves(v)
        end
        return n
    end
    return 1
end

function _mf_signal()
    sr = 22050
    t = (0:sr-1) ./ sr
    amp = 0.4 .+ 0.6 .* abs.(sin.(2pi * 4 * t))
    y = 0.5 * sin.(2pi * 440 * t) .* amp
    return MF.Signal(y ./ sqrt(mean(y .^ 2)), sr)
end

function test_mirfeatures!()
    x = _mf_signal()

    @testset "mirfeatures battery" begin
        r = MF.features(x)

        # structure: the six MIRtoolbox groups
        for g in ("dynamics", "fluctuation", "rhythm", "spectral",
                  "timbre", "tonal")
            @test haskey(r, g)
            @test r[g] isa Dict
        end
        _mf_finite!(r)
        @test _mf_nleaves(r) >= 20

        # --- dynamics ------------------------------------------------
        rms = r["dynamics"]["rms"]
        @test Base.length(rms) == 39
        @test all(rms .> 0)

        # --- fluctuation ---------------------------------------------
        @test 0 < r["fluctuation"]["peak"] <= 10
        @test 0 < r["fluctuation"]["centroid"] <= 10
        # 1025 samples: mirspectrum zero-pads the band time curves to
        # 2^nextpow2(rate/minres) = 8192 (the 'Power2' default), so the
        # fluctuation axis is 0:(rate/8192):10 Hz including the 10 Hz
        # bin — verified against MATLAB R2026a `mirfluctuation` on this
        # exact signal (curve length 1025; axis lives in the tmap).
        @test Base.length(r["fluctuation"]["tmp"]["f"]) == 1025

        # --- rhythm ---------------------------------------------------
        @test 100 < r["rhythm"]["tempo"] < 300
        onsets = r["rhythm"]["tmp"]["onsets"]
        @test Base.length(onsets) > 50
        at = r["rhythm"]["attack"]
        @test Base.length(at["time"]) == Base.length(at["slope"])
        @test Base.length(at["time"]) >= 1
        @test all(at["time"] .>= 0)
        @test all(at["time"] .<= 0.5)

        # --- spectral -------------------------------------------------
        sp = r["spectral"]
        for k in ("centroid", "brightness", "spread", "skewness",
                  "kurtosis", "rolloff95", "rolloff85", "spectentropy",
                  "flatness", "roughness", "irregularity")
            @test haskey(sp, k)
        end
        @test all(300 .< sp["centroid"] .< 600)
        @test all(0 .< sp["brightness"] .< 1)
        @test size(sp["mfcc"]) == (13, 39)
        @test size(sp["dmfcc"]) == (13, 31)
        @test size(sp["ddmfcc"]) == (13, 23)
        @test size(sp["tmp"]["s"]) == (1025, 39)

        # --- timbre ---------------------------------------------------
        tm = r["timbre"]
        @test all(350 .< tm["zerocross"] .< 500)
        @test all(0 .< tm["lowenergy"] .< 1)
        @test Base.length(tm["spectralflux"]) == 38
        @test all(tm["spectralflux"] .>= 0)

        # --- tonal ----------------------------------------------------
        to = r["tonal"]
        @test to["chromagram"]["peak"] == 10          # A
        @test to["key"] == 22                         # A minor
        @test 0 < to["keyclarity"] <= 1
        @test to["mode"] in ("major", "minor")
        @test Base.length(to["tmp"]["chromagram"]) == 12
        @test Base.length(to["hcdf"]) >= 1
    end

    @testset "mirfeatures Stat option" begin
        rs = MF.features(x; Stat = true)
        statkeys = ("Mean", "Std", "Slope", "PeriodFreq", "PeriodAmp",
                    "PeriodEntropy")

        # curve leaf -> dict of the six statistics
        rstat = rs["dynamics"]["rms"]
        @test rstat isa Dict
        for k in statkeys
            @test haskey(rstat, k)
        end
        @test isfinite(rstat["Mean"])
        @test rstat["Mean"] > 0
        # |sin(4 Hz)| AM -> 8 Hz modulation, 1 s signal -> 1 Hz bins
        @test 7 < rstat["PeriodFreq"] < 9

        # matrix leaf -> per-row stats (one column per statistic)
        mfcc = rs["spectral"]["mfcc"]
        @test mfcc isa Dict
        for k in statkeys
            @test mfcc[k] isa AbstractVector
            @test Base.length(mfcc[k]) == 13
        end

        # scalar leaves unchanged
        @test rs["tonal"]["key"] == 22
        @test rs["rhythm"]["tempo"] > 0
    end

    @testset "mirfeatures Segment option" begin
        rseg = MF.features(x; Segment = [0.25, 0.75])
        @test rseg isa Vector
        @test Base.length(rseg) == 3
        for (i, seg) in enumerate(rseg)
            @test haskey(seg, "dynamics")
            @test Base.length(seg["dynamics"]["rms"]) >= 3
            @test Base.length(seg["tonal"]["tmp"]["chromagram"]) == 12
        end
        # the middle (0.5 s) segment is longer than the 0.25 s ones
        @test Base.length(rseg[2]["dynamics"]["rms"]) >
              Base.length(rseg[1]["dynamics"]["rms"])
        # Stat + Segment compose
        rs2 = MF.features(x; Stat = true, Segment = [0.5])
        @test Base.length(rs2) == 2
        @test rs2[1]["dynamics"]["rms"] isa Dict
    end
end
