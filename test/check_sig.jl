using Pkg
# Package root: parent of this test directory, or the first argument when run
# through DaemonMode (where @__DIR__ is the client's cwd).
function _ms_pkgroot()
    cands = String[!isempty(ARGS) ? ARGS[1] : "",
                   isfile(joinpath(@__DIR__, "..", "Project.toml")) ? dirname(@__DIR__) : ""]
    for c in cands
        c != "" && isfile(joinpath(c, "Project.toml")) && return c
    end
    error("check_sig: cannot locate the package root (pass it as the first argument)")
end
const PKGDIR = _ms_pkgroot()
Pkg.activate(PKGDIR)
using Printf, HDF5, Miningsuite

function loadref(p)
    d = Dict()
    h5open(p, "r") do f
        R = f["R"]
        for k in ["entropy", "kurtosis", "skewness"]
            d[k] = R[k][1, 1]
        end
        d["env"] = collect(R["env"])[:]
        d["env_x"] = collect(R["env_x"])[:]
    end
    return d
end

for name in ["chord", "ragtime"]
    x = loadwav("/home/gpu/miningsuite/$name.wav")
    ref = loadref("/home/gpu/miningsuite/ref/$(name)_sig.h5")
    println("== $name ==")
    @printf "  entropy  julia=%.6f  ref=%.6f  diff=%.2e\n" spectralentropy(x) ref["entropy"] abs(spectralentropy(x) - ref["entropy"])
    @printf "  kurtosis julia=%.6f  ref=%.6f  diff=%.2e\n" spectralkurtosis(x) ref["kurtosis"] abs(spectralkurtosis(x) - ref["kurtosis"])
    @printf "  skewness julia=%.6f  ref=%.6f  diff=%.2e\n" spectralskewness(x) ref["skewness"] abs(spectralskewness(x) - ref["skewness"])
    e = envelope(x)
    ev = e.ydata; re = ref["env"]
    n = min(length(ev), length(re))
    rel = maximum(abs.(ev[1:n] .- re[1:n])) / maximum(abs.(re[1:n]))
    @printf "  envelope len julia=%d ref=%d  maxrel=%.2e  peak julia=%.5f ref=%.5f\n" length(ev) length(re) rel maximum(ev) maximum(re)
end
