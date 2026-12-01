using Pkg
# Package root: parent of this test directory, or the first argument when run
# through DaemonMode (where @__DIR__ is the client's cwd).
function _ms_pkgroot()
    cands = String[!isempty(ARGS) ? ARGS[1] : "",
                   isfile(joinpath(@__DIR__, "..", "Project.toml")) ? dirname(@__DIR__) : ""]
    for c in cands
        c != "" && isfile(joinpath(c, "Project.toml")) && return c
    end
    error("check_mus: cannot locate the package root (pass it as the first argument)")
end
const PKGDIR = _ms_pkgroot()
Pkg.activate(PKGDIR)
using Printf, HDF5, Miningsuite

function loadref(p)
    d = Dict()
    h5open(p, "r") do f
        R = f["R"]
        for k in ["majorness", "tonalcentroid", "brightness"]
            d[k] = collect(R[k])[:]
        end
    end
    return d
end

for name in ["chord", "ragtime"]
    x = loadwav("/home/gpu/miningsuite/$name.wav")
    ref = loadref("/home/gpu/miningsuite/ref/$(name)_mus.h5")
    println("== $name ==")
    mj = majorness(x)
    @printf "  majorness  julia=%.6f  ref=%.6f  diff=%.2e\n" mj ref["majorness"][1] abs(mj - ref["majorness"][1])
    tc = tonalcentroid(x)
    rtc = ref["tonalcentroid"]
    n = min(length(tc), length(rtc))
    rel = maximum(abs.(tc[1:n] .- rtc[1:n])) / maximum(abs.(rtc[1:n]))
    @printf "  tonalcent  julia=[%s]  maxrel=%.2e\n" join([round(v, digits=4) for v in tc], ", ") rel
    @printf "  tonalcent  ref  =[%s]\n" join([round(v, digits=4) for v in rtc[1:n]], ", ")
    br = brightness(x)
    @printf "  brightness julia=%.6f  ref=%.6f  diff=%.2e\n" br ref["brightness"][1] abs(br - ref["brightness"][1])
end
