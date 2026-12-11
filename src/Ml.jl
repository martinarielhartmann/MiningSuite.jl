# Ml.jl — Machine learning operators ported from MIRtoolbox:
#   mirdist (dist_matrix), mircluster (cluster_fit / kmeans_fit),
#   mirclassify (classify_fit), mirquery (query), EMD (earth mover's
#   distance via the transportation simplex), GMM EM (gmm_fit / gmm_init).
#
# The implementations follow the algorithms used by MIRtoolbox:
#   * `kmeans_fit` follows `netlabkmeans` (random re-seeded runs,
#     full-covariance re-estimation, best run selected by log-likelihood);
#   * `gmm_fit` / `gmm_init` follow `netlabgmm` / `netlabgmminit`
#     ('full', 'diag', 'spherical' covariance types);
#   * `dist_matrix` follows `mirdist` (cosine, euclidean, mahalanobis, emd);
#   * `classify_fit` follows `mirclassify` (per-class GMM or k-nearest
#     neighbour, with per-class cross-validation);
#   * `query` follows `mirquery` (ranking of a database by distance to a
#     query vector).

using LinearAlgebra
using Random
using Statistics

# ===========================================================================
# Types
# ===========================================================================

"""
    KMeans

Result of [`kmeans_fit`](@ref) (MIRtoolbox `mircluster`). Fields:

* `k` — number of clusters;
* `centres` — `k×d` cluster centres;
* `weight` — cluster weights (relative sizes, sum to 1);
* `covar` — per-cluster full covariance matrices;
* `assignment` — per-point cluster index;
* `ll` — log-likelihood of the data under the mixture of full Gaussians.
"""
struct KMeans
    k::Int
    centres::Matrix{Float64}
    weight::Vector{Float64}
    covar::Vector{Matrix{Float64}}
    assignment::Vector{Int}
    ll::Float64
end

"""
    Gmm

Result of [`gmm_fit`](@ref) / [`gmm_init`](@ref) (MIRtoolbox `netlabgmm` /
`netlabgmminit`). Fields:

* `k` — number of components;
* `priors` — mixing weights (sum to 1);
* `centres` — `k×d` means;
* `covars` — per-component covariance (full matrix, diagonal vector or
  scalar, depending on `kind`);
* `kind` — `:full`, `:diag`, `:spherical` or `:indep`;
* `iters` — number of EM iterations actually run.
"""
struct Gmm
    k::Int
    priors::Vector{Float64}
    centres::Matrix{Float64}
    covars::Vector{Any}
    kind::Symbol
    iters::Int
end

"""
    Classify

Result of [`classify_fit`](@ref) (MIRtoolbox `mirclassify`). Fields:

* `classes` — class names;
* `models` — per-class model (`Gmm` for `kind == :gmm`, training indices
  otherwise);
* `kind` — `:nn` (k-nearest neighbour) or `:gmm`;
* `k`, `ng`, `covar` — model parameters;
* `acc` — per-class cross-validation accuracy;
* `acc_total` — overall cross-validation accuracy.
"""
struct Classify
    classes::Vector{String}
    models::Vector{Any}
    kind::Symbol
    k::Int
    ng::Int
    covar::Symbol
    acc::Vector{Float64}
    acc_total::Float64
end

# ===========================================================================
# Gaussian helpers
# ===========================================================================

function _gmm_logpdf_full(x, mu, C)
    d = length(x)
    D = x .- mu
    try
        Ch = Cholesky(C, check = false)
        detl = 2 * sum(log(diag(Ch.U)))
        sol = Ch \ D
        mahal = dot(sol, sol)
    catch
        Cj = C + 1e-6I
        detl = logdet(Cj)
        mahal = dot(D, Cj \ D)
    end
    return -0.5 * (d * log(2π) + detl + mahal)
end

function _gmm_logpdf_diag(x, mu, sd)
    d = length(x)
    D = x .- mu
    lp = -0.5 * d * log(2π)
    for j in 1:d
        lp -= log(sd[j]) + D[j]^2 / (2 * sd[j]^2)
    end
    return lp
end

function _gmm_logpdf_sph(x, mu, s2)
    d = length(x)
    D = x .- mu
    return -0.5 * (d * log(2π) + d * log(s2) + dot(D, D) / s2)
end

# log-pdf of a single component (used by the E-step)
function _gmm_component_logpdf(g::Gmm, x, j)
    mu = @views g.centres[j, :]
    if g.kind == :full
        _gmm_logpdf_full(x, mu, g.covars[j])
    elseif g.kind in (:diag, :indep)
        _gmm_logpdf_diag(x, mu, g.covars[j])
    else
        _gmm_logpdf_sph(x, mu, g.covars[j])
    end
end

# ===========================================================================
# k-means (netlabkmeans)
# ===========================================================================

"""
    kmeanspp_init(X, k, rng)

k-means++ seeding: pick the first centre at random, then each next centre
with probability proportional to the squared distance to the closest
already-picked centre. Returns the row indices of the `k` centres.
"""
function kmeanspp_init(X::AbstractMatrix{<:Real}, k::Int, rng::AbstractRNG)
    n, _ = size(X)
    k = min(k, n)
    Xf = Float64.(X)
    c = Vector{Int}(undef, k)
    c[1] = rand(rng, 1:n)
    closest = copy(Xf[:, c[1]])
    for j in 2:k
        d2 = sum(@. (Xf - Xf[c[j-1], :])^2, dims = 1)[:]
        closest .= min.(closest, d2)
        tot = sum(closest)
        if tot <= 0
            c[j] = rand(rng, 1:n)
        else
            u = rand(rng) * tot
            c[j] = searchsortedfirst(cumsum(closest), u)
        end
    end
    return c
end

function _cov_cluster(X::Matrix{Float64}, assign::Vector{Int}, c::Int)
    idx = findall(==(c), assign)
    d = size(X, 2)
    if isempty(idx)
        return 1e-6I
    end
    m = mean(X[idx, :], dims = 1)[:]
    S = zeros(d, d)
    for i in idx
        D = X[i, :] .- m
        S += outer(D, D)
    end
    return S / max(length(idx) - 1, 1) + 1e-6I
end

# n×k matrix of squared euclidean distances
function _sq_dists(X::Matrix{Float64}, C::Matrix{Float64})
    xx = sum(X .^ 2, dims = 2)[:]
    cc = sum(C .^ 2, dims = 2)[:]
    D = xx[:, nothing] .+ cc[nothing, :] .- 2X * C'
    @. D = max(D, 0)
    return D
end

"""
    kmeans_fit(X; k=2, runs=5, seed=0, itermax=100)

Cluster the rows of `X` (n×d) into `k` clusters (MIRtoolbox
`mircluster` / `netlabkmeans`). Uses k-means++ seeding, full-covariance
re-estimation and selects the best of `runs` independent runs by
log-likelihood.

Returns a [`KMeans`](@ref) object.
"""
function kmeans_fit(X::AbstractMatrix{<:Real}; k::Int = 2, runs::Int = 5,
                    seed::Int = 0, itermax::Int = 100)
    X = Float64.(X)
    n, d = size(X)
    k = min(k, n)
    rng = MersenneTwister(seed)
    best = nothing
    for _ in 1:runs
        centres = X[kmeanspp_init(X, k, rng), :]
        assign = zeros(Int, n)
        for it in 1:itermax
            an = argmin.(_sq_dists(X, centres))
            if it > 1 && an == assign
                break
            end
            assign = an
            for c in 1:k
                idx = findall(==(c), assign)
                isempty(idx) && continue
                centres[c, :] = mean(X[idx, :], dims = 1)[:]
            end
        end
        w = [count(==(c), assign) for c in 1:k] ./ n
        w[w .<= 0] .= 1e-6
        covs = [_cov_cluster(X, assign, c) for c in 1:k]
        ll = 0.0
        for i in 1:n
            lp = 0.0
            for c in 1:k
                lp = logaddexp(lp, log(w[c]) +
                                 _gmm_logpdf_full(X[i, :], centres[c, :], covs[c]))
            end
            ll += lp
        end
        if best === nothing || ll > best[1]
            best = (ll, centres, w, covs, assign)
        end
    end
    return KMeans(k, best[2], best[3], best[4], best[5], best[1])
end

# ===========================================================================
# GMM (netlabgmm / netlabgmminit)
# ===========================================================================

"""
    gmm_init(X; k=1, covar=:full, seed=0)

Initialize a mixture of `k` Gaussians (MIRtoolbox `netlabgmminit`): centres
and priors from `kmeans_fit`, covariances of the requested `covar` type
(`:full`, `:diag`, `:spherical`). Returns a [`Gmm`](@ref) object (0
iterations).
"""
function gmm_init(X::AbstractMatrix{<:Real}; k::Int = 1, covar::Symbol = :full,
                  seed::Int = 0)
    X = Float64.(X)
    n, d = size(X)
    k = min(k, n)
    km = kmeans_fit(X; k = k, runs = 3, seed = seed)
    priors = copy(km.weight)
    centres = copy(km.centres)
    covars = Any[]
    for c in 1:k
        if covar in (:diag, :indep)
            push!(covars, sqrt.(diag(km.covar[c])) .+ 1e-6)
        elseif covar == :spherical
            push!(covars, max(mean(diag(km.covar[c])), 1e-6))
        else
            push!(covars, km.covar[c])
        end
    end
    return Gmm(k, priors, centres, covars, Symbol(covar), 0)
end

"""
    gmm_fit(X; k=1, covar=:full, iters=50, tol=1e-5, seed=0, init=nothing)

Fit a mixture of `k` Gaussians to the rows of `X` (n×d) by expectation
maximization (MIRtoolbox `netlabgmm`). `covar` selects the covariance type:
`:full`, `:diag`, `:spherical` (or `:indep`, treated as `:diag`). `init`
may be a [`Gmm`](@ref) from [`gmm_init`](@ref).

Returns the fitted [`Gmm`](@ref) object.
"""
function gmm_fit(X::AbstractMatrix{<:Real}; k::Int = 1, covar::Symbol = :full,
                 iters::Int = 50, tol::Real = 1e-5, seed::Int = 0,
                 init::Union{Nothing,Gmm} = nothing)
    X = Float64.(X)
    n, d = size(X)
    k = min(k, n)
    g = init !== nothing ? init : gmm_init(X; k = k, covar = covar, seed = seed)
    R = zeros(n, k)
    llprev = -Inf
    for it in 1:iters
        # --- E-step -------------------------------------------------------
        lp = Matrix{Float64}(undef, n, k)
        for j in 1:k
            for i in 1:n
                lp[i, j] = log(max(g.priors[j], 1e-300)) +
                           _gmm_component_logpdf(g, X[i, :], j)
            end
        end
        mx = maximum(lp, dims = 2)[:]
        w = exp.(lp .- mx[:, nothing])
        R = w ./ sum(w, dims = 2)[:]
        ll = sum(mx) + log.(sum(w, dims = 2)[:] .+ 1e-300)
        if it > 1 && abs(ll - llprev) < tol * max(1, abs(llprev))
            return Gmm(k, copy(g.priors), copy(g.centres), copy(g.covars),
                       g.kind, it)
        end
        llprev = ll
        # --- M-step --------------------------------------------------------
        Nk = sum(R, dims = 1)[:] .+ 1e-10
        g.priors = Nk / n
        g.centres = (R' * X) ./ Nk[nothing, :]
        newcovs = Vector{Any}(undef, k)
        for j in 1:k
            m = @views g.centres[j, :]
            S = zeros(d, d)
            for i in 1:n
                wi = R[i, j]
                wi <= 0 && continue
                D = X[i, :] .- m
                S += wi * outer(D, D)
            end
            if covar in (:diag, :indep)
                newcovs[j] = sqrt.(diag(S) ./ Nk[j] .+ 1e-8)
            elseif covar == :spherical
                newcovs[j] = max(tr(S) / (d * Nk[j]), 1e-8)
            else
                newcovs[j] = S / Nk[j]
            end
        end
        g.covars = newcovs
    end
    return Gmm(k, copy(g.priors), copy(g.centres), copy(g.covars), g.kind, iters)
end

# ===========================================================================
# mirdist — distance between feature vectors
# ===========================================================================

"""
    dist_matrix(A, B; metric="cosine", covar=nothing, cost=nothing)

Distance between the rows of `A` (n×d) and the rows of `B` (m×d)
(MIRtoolbox `mirdist`). Returns an n×m distance matrix.

* `metric` — `"cosine"` (default; 1 − cos), `"euclidean"` (2-norm),
  `"city"` (l1-norm, the MATLAB `pdist` 'City' metric), `"mahalanobis"`
  (requires the `covar` matrix) or `"emd"` (earth mover's distance between
  two distributions — `A`/`B` are 1-D mass vectors and `cost` is the
  transport cost matrix);
* `covar` — covariance matrix for `"mahalanobis"`;
* `cost` — transport cost matrix for `"emd"`.
"""
function dist_matrix(A::AbstractMatrix{<:Real}, B::AbstractMatrix{<:Real};
                     metric::AbstractString = "cosine",
                     covar::Union{Nothing,AbstractMatrix} = nothing,
                     cost::Union{Nothing,AbstractMatrix} = nothing)
    A = Float64.(A)
    B = Float64.(B)
    m = lowercase(String(metric))
    if m in ("cosine", "cos")
        An = A ./ max.(vec(sum(A .^ 2, dims = 2))[:, nothing], 1e-30)
        Bn = B ./ max.(vec(sum(B .^ 2, dims = 2))[:, nothing], 1e-30)
        S = clamp.(An * Bn', -1, 1)
        return 1 .- S
    elseif m == "euclidean"
        xx = sum(A .^ 2, dims = 2)[:]
        yy = sum(B .^ 2, dims = 2)[:]
        D = xx[:, nothing] .+ yy[nothing, :] .- 2A * B'
        @. D = max(D, 0)
        return sqrt.(D)
    elseif m == "city"
        D = Matrix{Float64}(undef, size(A, 1), size(B, 1))
        for i in 1:size(A, 1)
            for j in 1:size(B, 1)
                D[i, j] = sum(abs.(A[i, :] .- B[j, :]))
            end
        end
        return D
    elseif m == "mahalanobis"
        covar === nothing &&
            error("`covar` (the covariance matrix) is required for the Mahalanobis metric")
        C = Float64.(covar)
        try
            Ch = Cholesky(C, check = false)
        catch
            Ch = Cholesky(C + 1e-6I, check = false)
        end
        A2 = Ch \ A'
        B2 = Ch \ B'
        xx = sum(A2 .^ 2, dims = 1)[:]
        yy = sum(B2 .^ 2, dims = 1)[:]
        D = xx[nothing, :] .+ yy[:, nothing] .- 2A2' * B2
        @. D = max(D, 0)
        return sqrt.(D)
    elseif m in ("emd", "earthmover")
        a = Float64.(vec(A))
        b = Float64.(vec(B))
        cost === nothing &&
            error("`cost` (the transport cost matrix) is required for the EMD metric")
        return [emd(cost, a, b)]
    else
        error("Unknown metric: $metric (use 'cosine', 'euclidean', 'city', 'mahalanobis' or 'emd')")
    end
end

# ===========================================================================
# Earth mover's distance (transportation simplex)
# ===========================================================================

"""
    emd(cost, supply, demand)

Earth mover's distance between two distributions with masses `supply` (n)
and `demand` (m) (MIRtoolbox `mirdist` EMD option). `cost` is the n×m
transport cost matrix. The two mass vectors are normalized to the same
total mass (the smaller is scaled up to the larger), as done by
`mirdist` for the EMD metric.

Solved with the classical transportation simplex (north-west-corner basis,
potential-based optimality test, cycle pivots). Returns the minimal total
transport cost (a scalar).
"""
function emd(cost::AbstractMatrix{<:Real}, supply::AbstractVector{<:Real},
             demand::AbstractVector{<:Real})
    C = Float64.(cost)
    a = Float64.(vec(supply))
    b = Float64.(vec(demand))
    n, m = size(C)
    (length(a) == n) || error("supply length does not match cost rows")
    (length(b) == m) || error("demand length does not match cost cols")
    sa, sb = sum(a), sum(b)
    if sa <= 0 || sb <= 0
        return 0.0
    end
    sa >= sb ? (a = a * sb / sa) : (b = b * sa / sb)
    a = a ./ sum(a)
    b = b ./ sum(b)

    # --- basic feasible solution (north-west corner) ----------------------
    x = zeros(n, m)
    i, j = 1, 1
    ai, bj = a[1], b[1]
    while i <= n && j <= m
        t = min(ai, bj)
        x[i, j] = t
        ai -= t
        bj -= t
        ai <= 1e-12 && (i += 1; ai = i <= n ? a[i] : 0)
        bj <= 1e-12 && (j += 1; bj = j <= m ? b[j] : 0)
    end
    # basis: positive cells (a connected NW-corner staircase) plus
    # zero-flow basics added adjacently to reach n+m-1 cells
    basic = Set{Tuple{Int,Int}}()
    for (ii, jj) in eachindex(x)
        x[ii, jj] > 0 && push!(basic, (ii, jj))
    end
    while length(basic) < n + m - 1
        added = false
        for ii in 1:n, jj in 1:m
            (ii, jj) in basic && continue
            adjacent = any((ii, q) in basic for q in 1:m) ||
                       any((p, jj) in basic for p in 1:n)
            if adjacent
                push!(basic, (ii, jj))
                added = true
                break
            end
        end
        added || break
    end

    # --- simplex iterations ------------------------------------------------
    for _ in 1:10_000
        # potentials u (rows), v (cols): u_i + v_j = C_ij on basic cells.
        # BFS over the row/column graph (nodes 1..n rows, n+1..n+m cols).
        u = fill(NaN, n)
        v = fill(NaN, m)
        u[1] = 0.0
        seen = falses(n + m)
        seen[1] = true
        queue = Tuple{Int,Int}[(1, 1)]
        while !isempty(queue)
            (ii, jj) = popfirst!(queue)
            for jj2 in 1:m
                seen[n + jj2] && continue
                (ii, jj2) in basic || continue
                v[jj2] = C[ii, jj2] - u[ii]
                seen[n + jj2] = true
                push!(queue, (ii, jj2))
            end
            for ii2 in 1:n
                seen[ii2] && continue
                (ii2, jj) in basic || continue
                u[ii2] = C[ii2, jj] - v[jj]
                seen[ii2] = true
                push!(queue, (ii2, jj))
            end
        end
        # reduced costs of the non-basic cells
        rc_min = 0.0
        rc_ij = (0, 0)
        for ii in 1:n
            for jj in 1:m
                (ii, jj) in basic && continue
                isfinite(u[ii]) && isfinite(v[jj]) || continue
                rc = C[ii, jj] - u[ii] - v[jj]
                if rc < rc_min - 1e-12
                    rc_min = rc
                    rc_ij = (ii, jj)
                end
            end
        end
        rc_min >= -1e-12 && break   # optimal
        # entering cell: find the unique cycle in the basic tree.
        # Tree path between row node ii and column node jj in the
        # row/column graph; the cycle cells alternate along that path.
        ii, jj = rc_ij
        # BFS parents from row node ii
        parent = Dict{Int,Int}()
        pnode = Dict{Int,Int}()   # node -> predecessor cell (as i*100+j)
        seen2 = falses(n + m)
        seen2[ii] = true
        queue = Int[ii]
        target = n + jj
        found = false
        while !isempty(queue) && !found
            nd = popfirst!(queue)
            if nd <= n     # a row node: basic cells on this row
                ii2 = nd
                for jj2 in 1:m
                    (ii2, jj2) in basic || continue
                    nd2 = n + jj2
                    seen2[nd2] && continue
                    seen2[nd2] = true
                    parent[nd2] = nd
                    pnode[nd2] = ii2 * 10000 + jj2
                    push!(queue, nd2)
                    nd2 == target && (found = true; break)
                end
            else           # a column node: basic cells on this column
                jj2 = nd - n
                for ii2 in 1:n
                    (ii2, jj2) in basic || continue
                    seen2[ii2] && continue
                    seen2[ii2] = true
                    parent[ii2] = nd
                    pnode[ii2] = ii2 * 10000 + jj2
                    push!(queue, ii2)
                end
            end
        end
        found || break
        # walk the path back from the target column to row ii. The cycle is
        # the entering cell (ii,jj) followed by the path cells in forward
        # order: (ii,jj'), (i1,jj'), ..., (iL,jj). `cells` holds the path
        # in reverse order, so signs alternate as (-1)^(L+1-t) in array
        # index t, with +theta at the entering cell.
        cells = Int[]
        nd = target
        while nd != ii
            c = pnode[nd]
            push!(cells, c)
            nd = parent[nd]
        end
        L = length(cells)
        signs = [isodd(L + 1 - t) ? -1 : 1 for t in 1:L]
        theta = Inf
        for (t, c) in enumerate(cells)
            signs[t] >= 0 && continue
            ci, cj = div(c, 10000), c % 10000
            theta = min(theta, x[ci, cj])
        end
        theta <= 0 && break  # degenerate pivot with no progress
        x[ii, jj] += theta
        leaving = nothing
        for (t, c) in enumerate(cells)
            ci, cj = div(c, 10000), c % 10000
            x[ci, cj] += signs[t] * theta
            if signs[t] < 0 && x[ci, cj] <= 1e-12
                leaving = (ci, cj)
            end
        end
        push!(basic, (ii, jj))
        leaving !== nothing && delete!(basic, leaving)
    end
    return sum(x .* C)
end

# ===========================================================================
# mircluster / mirclassify / mirquery
# ===========================================================================

"""
    cluster_fit(X; k=2, runs=5, seed=0)

Cluster the rows of `X` (MIRtoolbox `mircluster`); a thin wrapper around
[`kmeans_fit`](@ref). Returns a [`KMeans`](@ref) object.
"""
function cluster_fit(X; k::Int = 2, runs::Int = 5, seed::Int = 0)
    return kmeans_fit(X; k = k, runs = runs, seed = seed)
end

"""
    classify_fit(X, y; kind=:nn, k=1, ng=1, covar=:full, folds=0, seed=0,
                 iters=50)

Classify the rows of `X` (n×d) with labels `y` (n strings or integers)
(MIRtoolbox `mirclassify`).

* `kind` — `:nn` (k-nearest neighbour, default) or `:gmm` (per-class
  gaussian mixture with at most `ng` components and `covar` type);
* `k` — number of neighbours for `:nn` (default 1);
* `ng` — number of gaussians per class for `:gmm` (default 1);
* `folds` — number of cross-validation folds (default: the size of the
  smallest class — leave-one-out when classes are small); each fold holds
  out one file of every class, as in `mirclassify`;
* `seed` — RNG seed for the fold shuffling and the GMMs.

Returns a [`Classify`](@ref) object with the trained model and the
cross-validation accuracies (`acc` per class, `acc_total` overall).
"""
function classify_fit(X::AbstractMatrix{<:Real}, y; kind::Symbol = :nn,
                      k::Int = 1, ng::Int = 1, covar::Symbol = :full,
                      folds::Int = 0, seed::Int = 0, iters::Int = 50)
    X = Float64.(X)
    n = size(X, 1)
    ylab = string.(vec(y))
    classes = unique(ylab)
    rng = MersenneTwister(seed)
    idx = [findall(==(c), ylab) for c in classes]

    # ---- cross-validation -------------------------------------------------
    nfolds = folds > 0 ? folds : minimum(length.(idx))
    nfolds = max(1, min(nfolds, minimum(length.(idx))))
    shuf = [shuffle(rng, idx[c]) for c in 1:length(classes)]
    acc = zeros(length(classes))
    tot_ok, tot = 0, 0
    for h in 1:nfolds
        holdout = Tuple{Int}[]
        train = Int[]
        for c in 1:length(classes)
            s = shuf[c]
            push!(holdout, s[mod(h - 1, length(s)) + 1])
            for i2 in eachindex(s)
                mod(i2 - 1, length(s)) + 1 != mod(h - 1, length(s)) + 1 &&
                    push!(train, s[i2])
            end
        end
        trainylab = ylab[train]
        trainX = X[train, :]
        for hidx in holdout
            ytrue = ylab[hidx]
            if kind == :gmm
                bestc, bestd = 1, Inf
                for (ci, c) in enumerate(classes)
                    ciidx = findall(==(c), trainylab)
                    isempty(ciidx) && continue
                    g = gmm_fit(trainX[ciidx, :]; k = min(ng, length(ciidx)),
                                covar = covar, iters = iters, seed = seed)
                    dd = _gmm_class_dist(g, X[hidx, :])
                    if dd < bestd
                        bestd = dd
                        bestc = ci
                    end
                end
                yhat = classes[bestc]
            else
                D = sqrt.(_sq_dists(X[hidx, :][nothing, :], trainX))[:]
                votes = trainylab[sortperm(D)[1:k]]
                yhat = modes(votes)[1]
            end
            yhat == ytrue && (tot_ok += 1)
            tot += 1
            c = findfirst(==(ytrue), classes)
            acc[c] += yhat == ytrue ? 1 / nfolds : 0
        end
    end
    acc_total = tot > 0 ? tot_ok / tot : 0.0

    # ---- final model on the whole training set ----------------------------
    models = Any[]
    for c in classes
        ciidx = findall(==(c), ylab)
        if kind == :gmm
            push!(models, gmm_fit(X[ciidx, :]; k = min(ng, length(ciidx)),
                                  covar = covar, iters = iters, seed = seed))
        else
            push!(models, ciidx)
        end
    end
    return Classify(classes, models, kind, k, ng, covar, acc, acc_total)
end

# distance of a point to a class GMM (negative log-posterior — lower is
# closer)
function _gmm_class_dist(g::Gmm, x)
    lp = 0.0
    for j in 1:g.k
        lp = logaddexp(lp, log(max(g.priors[j], 1e-300)) +
                         _gmm_component_logpdf(g, x, j))
    end
    return -lp
end

"""
    predict(m::Classify, X)

Predict the class of each row of `X` with the trained [`Classify`](@ref)
model (MIRtoolbox `mirclassify` prediction). Returns a vector of class
names.
"""
function predict(m::Classify, X::AbstractMatrix{<:Real})
    X = Float64.(X)
    n = size(X, 1)
    out = Vector{String}(undef, n)
    if m.kind == :gmm
        for i in 1:n
            bestc, bestd = 1, Inf
            for (ci, g) in enumerate(m.models)
                dd = _gmm_class_dist(g, X[i, :])
                if dd < bestd
                    bestd = dd
                    bestc = ci
                end
            end
            out[i] = m.classes[bestc]
        end
    else
        trX = vcat([X[m.models[ci], :] for ci in 1:length(m.classes)]...)
        trY = vcat([fill(m.classes[ci], length(m.models[ci]))
                    for ci in 1:length(m.classes)]...)
        D = sqrt.(_sq_dists(X, trX))
        for i in 1:n
            votes = trY[sortperm(D[i, :])[1:m.k]]
            out[i] = modes(votes)[1]
        end
    end
    return out
end

"""
    query(q, D; best::Real=Inf, distance="cosine", names::Vector{String}=String[])

Rank the rows of the database `D` (m×d) by their distance to the query
vector `q` (MIRtoolbox `mirquery`). Returns `(dist, order)` — or
`(dist, order, onames)` when `names` is given — where `order` is the
permutation of the database rows in increasing distance and `dist` the
corresponding distances (at most `best` entries; NaN distances last).
"""
function query(q::AbstractVector{<:Real}, D::AbstractMatrix{<:Real};
               best::Real = Inf, distance::AbstractString = "cosine",
               names::Vector{String} = String[])
    D = Float64.(D)
    dvec = Float64.(vec(q))
    dist = dist_matrix(dvec[nothing, :], D, metric = distance)[:]
    order = sortperm(dist, na_last = true)
    nb = min(Int(best), length(order))
    if isempty(names)
        return dist[order[1:nb]], order[1:nb]
    end
    return dist[order[1:nb]], order[1:nb], names[order[1:nb]]
end
