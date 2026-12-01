using Pkg
# Package root: parent of this test directory, or the first argument when run
# through DaemonMode (where @__DIR__ is the client's cwd).
function _ms_pkgroot()
    cands = String[!isempty(ARGS) ? ARGS[1] : "",
                   isfile(joinpath(@__DIR__, "..", "Project.toml")) ? dirname(@__DIR__) : ""]
    for c in cands
        c != "" && isfile(joinpath(c, "Project.toml")) && return c
    end
    error("test_core: cannot locate the package root (pass it as the first argument)")
end
const PKGDIR = _ms_pkgroot()
Pkg.activate(PKGDIR)
using Test
using HDF5
using Miningsuite

const REFDIR = "/home/gpu/miningsuite/ref"
const WAVE   = "/home/gpu/miningsuite"

function loadref(name)
    d = Dict()
    h5open(joinpath(REFDIR, name), "r") do f
        R = f["R"]
        for k in keys(R)
            d[k] = collect(R[k])
        end
    end
    return d
end

function relerr(a, b)
    d = maximum(abs.(a .- b))
    s = maximum(abs.(b))
    return d, (s == 0 ? d : d / s)
end

let
    ref = loadref("chord_ref.h5")
    x   = loadwav(joinpath(WAVE, "chord.wav"))

    @testset "chord.wav" begin

        @test length(x) == Int(ref["ssize"][1])
        @test x.sr == Int(ref["sr"][1])

        # --- spectrum ---
        S, f = spectrum(x)
        @test length(S) == length(ref["spectrum"])
        da, dr = relerr(S, ref["spectrum"])
        @show da dr
        @test dr < 1e-4

        # --- spectral features ---
        @test isapprox(centroid(x),  ref["centroid"][1];  rtol=1e-5)
        @test isapprox(rolloff(x),   ref["rolloff"][1];   rtol=1e-5)
        @test isapprox(spread(x),    ref["spread"][1];    rtol=1e-5)
        @test isapprox(flatness(x),  ref["flatness"][1];  rtol=1e-5)
        @test isapprox(rms(x),       ref["rms"][1];       rtol=1e-4)
        @show centroid(x) ref["centroid"][1]
        @show rolloff(x)   ref["rolloff"][1]
        @show spread(x)    ref["spread"][1]
        @show flatness(x)  ref["flatness"][1]
        @show rms(x)       ref["rms"][1]

        # --- flux ---
        v, t = flux(x)
        @test length(v) == length(ref["flux"])
        da, dr = relerr(v, ref["flux"])
        @show da dr
        @test dr < 1e-4

        # --- onsets ---
        on, r = onsets(x)
        @test length(on) == length(ref["onsets"])
        @test maximum(abs.(on .- ref["onsets"])) < 1e-6
        @test maximum(abs.(r.pos .- ref["onset_precise"])) < 1e-4
        @show on ref["onsets"]
        @show r.pos ref["onset_precise"]

        # --- mfcc ---
        C = mfcc(x)
        @test size(C) == (13, 1)
        da, dr = relerr(C[:,1], ref["mfcc"])
        @show da dr
        @test dr < 1e-4
        @show C[:,1] ref["mfcc"]

        # --- chromagram ---
        ch, chabs = chromagram(x)
        @test length(ch) == 12
        da, dr = relerr(ch, ref["chroma"])
        @show da dr
        @test dr < 1e-5
        @show ch ref["chroma"]
        @test length(chabs) == length(ref["chroma_abs"])
        da, dr = relerr(chabs ./ (maximum(chabs)+1e-6), ref["chroma_abs"])
        @show da dr
        @test dr < 1e-4

        # --- keystrength + key ---
        ks = keystrength(x)
        @test length(ks) == 24
        da, dr = relerr(ks, ref["keystrength"])
        @show da dr
        @test dr < 1e-4
        k, clarity, _ = key(x)
        @test k == Int(ref["key"][1])
        @test isapprox(clarity, ref["key_clarity"][1]; rtol=1e-5)
        @show k ref["key"][1] keyname(k)
        @show clarity ref["key_clarity"][1]
        @show ks ref["keystrength"]
    end
end

println("\nALL CHORD TESTS DONE")
