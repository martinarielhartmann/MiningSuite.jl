#!/usr/bin/env julia
# CI test suite - runs quick validation without full audio processing
# This is used by GitHub Actions CI for fast feedback (< 5 minutes)

using Test

# Test 1: Can we import the module?
@testset "Module Import" begin
    using Miningsuite
    @test Miningsuite !== nothing
    println("✅ Module imported successfully")
end

# Test 2: Namespaces exist
@testset "Namespaces" begin
    using Miningsuite
    @test typeof(sig) <: Module
    @test typeof(aud) <: Module
    @test typeof(mus) <: Module
    @test typeof(seq) <: Module
    @test typeof(pat) <: Module
    @test typeof(phy) <: Module
    @test typeof(vid) <: Module
    @test typeof(abst) <: Module
    println("✅ All 8 namespaces available")
end

# Test 3: Create simple test signals
@testset "Signal Creation" begin
    using Miningsuite
    
    # Create a test signal
    sr = 44100
    duration = 0.5  # 0.5 second
    t = range(0, duration, length=Int(sr*duration))
    signal = sin.(2π .* 440 .* t)  # 440 Hz sine wave
    x = Signal(signal, sr)
    
    @test length(x.data) >= sr/2
    @test x.sr == sr
    println("✅ Signal creation works")
end

# Test 4: Basic spectrum computation
@testset "Basic Operators" begin
    using Miningsuite
    
    # Create a test signal
    sr = 44100
    duration = 0.1  # 100ms (short for speed)
    t = range(0, duration, length=Int(sr*duration))
    signal = sin.(2π .* 440 .* t)
    x = Signal(signal, sr)
    
    # Test operators
    S, f = spectrum(x)
    @test length(S) > 0
    @test length(f) > 0
    
    c = centroid(x)
    @test !isnan(c)
    
    r = rms(x)
    @test r > 0
    
    println("✅ Basic operators work: spectrum, centroid, rms")
end

# Test 5: Audio I/O module availability
@testset "Audio I/O" begin
    using Miningsuite
    @test isdefined(Miningsuite, :loadwav)
    @test isdefined(Miningsuite, :loadaudio)
    println("✅ Audio I/O functions available")
end

println("\n" * "="^60)
println("✅ CI TEST SUITE COMPLETE (all quick checks passed)")
println("="^60)
println("📌 Note: Full validation tests with reference data require local setup")
println("   Run 'julia --project test/runtests.jl' locally for full validation")
println("="^60)
