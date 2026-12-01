# test_audref.jl — validate the Julia `aud` chain against the MATLAB R2026a
# reference outputs (binary dumps). Standalone entry point; the shared logic
# lives in audref_lib.jl (also used by runtests.jl).
#
#     julia --startup-file=no test/test_audref.jl
#
# Exits 0 on success (or when refs are absent), 1 on failure.

using Pkg
# Package root: parent of this test directory, or the first argument when run
# through DaemonMode (where @__DIR__ is the client's cwd).
function _ms_pkgroot()
    cands = String[!isempty(ARGS) ? ARGS[1] : "",
                   isfile(joinpath(@__DIR__, "..", "Project.toml")) ? dirname(@__DIR__) : ""]
    for c in cands
        c != "" && isfile(joinpath(c, "Project.toml")) && return c
    end
    error("test_audref: cannot locate the package root (pass it as the first argument)")
end
const PKGDIR = _ms_pkgroot()
Pkg.activate(PKGDIR)
using WAV

include(joinpath(PKGDIR, "test", "audref_lib.jl"))

if !isdir(AUDREF_DIR) || !isfile(CHORD_WAV)
    @info "audref references or chord.wav not found; skipping aud-ref tests."
    exit(0)
end

data, sr, bits, chunks = WAV.wavread(CHORD_WAV; format = "int")
x = Signal(vec(Float64.(data) / Float64(2) ^ (Int(bits) - 1)), Int(sr))

run_audref_tests!(x, Float64(sr))
println("AUDREF TESTS COMPLETE")
