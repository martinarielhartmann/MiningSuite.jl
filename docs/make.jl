# Documenter build for Miningsuite.jl (offline: makedocs only, no deploy).
using Documenter
using Miningsuite

makedocs(
    modules = [Miningsuite],
    # keep the build independent of the caller's working directory
    root = @__DIR__,
    sitename = "Miningsuite.jl",
    authors = "Miningsuite Julia contributors",
    # concrete GitHub remote: enables the repo link in the navbar and
    # source links on docstring pages
    repo = Documenter.Remotes.GitHub("martinarielhartmann", "MiningSuite.jl"),
    checkdocs = :nowarn,
    format = Documenter.HTML(;
        prettyurls = false,
        canonical = nothing,
        collapselevel = 2,
        disable_git = true,
        # the API reference documents all eight MATLAB-compatible namespaces
        # on one page, larger than Documenter's default limit
        size_threshold = 40_000_000,
    ),
    pages = [
        "Home"            => "index.md",
        "Getting started" => "getting-started.md",
        "Framework"       => "framework.md",
        "Visualization"   => "visualization.md",
        "Coverage"        => "coverage.md",
        "Validation"      => "validation.md",
        "Benchmarks"      => "benchmarks.md",
        "Demo results"    => "demo_results.md",
        "API reference"   => "api.md",
    ],
)
