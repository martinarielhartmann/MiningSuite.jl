#!/usr/bin/env julia
# CI test suite - minimal version for GitHub Actions
# Tests only basic module loading and namespace availability

using Test

println("Starting CI tests...")

try
    @testset "Quick Smoke Tests" begin
        # Test 1: Module import
        @test begin
            try
                using Miningsuite
                true
            catch e
                println("ERROR: Failed to import Miningsuite: $e")
                false
            end
        end
        println("✅ Miningsuite imported")
        
        # Test 2: Namespaces exist
        @test typeof(sig) <: Module
        @test typeof(aud) <: Module
        @test typeof(mus) <: Module
        println("✅ Core namespaces available")
        
        # Test 3: Can create a signal
        @test begin
            try
                x = Signal(randn(1000), 44100)
                x.sr == 44100
            catch e
                println("ERROR: Failed to create signal: $e")
                false
            end
        end
        println("✅ Signal creation works")
        
        # Test 4: Can compute spectrum
        @test begin
            try
                x = Signal(randn(1000), 44100)
                S, f = spectrum(x)
                length(S) > 0
            catch e
                println("ERROR: Failed to compute spectrum: $e")
                false
            end
        end
        println("✅ Spectrum computation works")
    end
    
    println("\n" * "="^60)
    println("✅ CI SMOKE TESTS PASSED")
    println("="^60)
    exit(0)
    
catch e
    println("\n" * "="^60)
    println("❌ CI TESTS FAILED")
    println("="^60)
    println("Error: $e")
    println(stacktrace(catch_backtrace()))
    exit(1)
end
