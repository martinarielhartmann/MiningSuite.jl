using Pkg
# Package root: parent of this test directory, or the first argument when run
# through DaemonMode (where @__DIR__ is the client's cwd).
function _ms_pkgroot()
    cands = String[!isempty(ARGS) ? ARGS[1] : "",
                   isfile(joinpath(@__DIR__, "..", "Project.toml")) ? dirname(@__DIR__) : ""]
    for c in cands
        c != "" && isfile(joinpath(c, "Project.toml")) && return c
    end
    error("check_more: cannot locate the package root (pass it as the first argument)")
end
const PKGDIR = _ms_pkgroot()
Pkg.activate(PKGDIR)
using HDF5, Printf
using Miningsuite

for tag in ["chord", "ragtime"]
    x = loadwav("/home/gpu/miningsuite/$tag.wav")
    f = h5open("/home/gpu/miningsuite/ref/" * tag * "_more.h5", "r")

    # --- cepstrum ---
    cep_ref = vec(collect(f["cep"]))
    cep = cepstrum(x)
    n = min(length(cep), length(cep_ref))
    rel = maximum(abs.(cep[1:n] .- cep_ref[1:n]) ./ (abs.(cep_ref[1:n]) .+ 1e-12))
    println("[$tag] cepstrum: julia_len=$(length(cep)) ref_len=$(length(cep_ref)) maxrel=$rel")

    # --- simmatrix (cosine distance) ---
    sm_ref = vec(collect(f["sm"]))
    sm = simmatrix(x)
    n = length(sm_ref)
    if n == size(sm, 1) * size(sm, 2)
        sm_ref = reshape(sm_ref, size(sm, 1), size(sm, 2))
        d = maximum(abs.(sm .- sm_ref))
        println("[$tag] simmatrix: size=$(size(sm)) maxabsdiff=$d")
    else
        println("[$tag] simmatrix: SIZE MISMATCH julia=$(size(sm)) ref=$(n) elems")
    end
    close(f)

    # --- Spectro envelope (per-frame onset curve) ---
    f2 = h5open("/home/gpu/miningsuite/ref/" * tag * "_specenv.h5", "r")
    rp = vec(collect(f2["pf"])); close(f2)
    curve, rate = spectro_envelope(x)
    n = min(length(curve), length(rp))
    rel = maximum(abs.(curve[1:n] .- rp[1:n]) ./ (abs.(rp[1:n]) .+ 1e-12))
    println("[$tag] spectro_envelope: julia=$(length(curve)) ref=$(length(rp)) maxrel=$rel")
end
println("CHECK DONE")
