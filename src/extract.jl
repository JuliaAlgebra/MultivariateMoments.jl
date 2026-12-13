using SemialgebraicSets
import NonNegLeastSquares

"""
    function compute_support!(ν::MomentMatrix, rank_check, solver) end

Computes the `support` field of `ν` wth `solver` using a low-rank decomposition
with the rank evaluated with `rank_check`.
"""
function compute_support! end

# Determines weight

"""
    struct MomentMatrixWeightSolver
        rtol::T
        atol::T
    end

Given a moment matrix `ν` and the atom centers,
determine the weights by solving a linear system over all the moments
of the moment matrix, keeping duplicates (e.g., entries corresponding to the same monomial).

If the moment values corresponding to the same monomials are known to be equal
prefer [`MomentVectorWeightSolver`](@ref) instead.
"""
struct MomentMatrixWeightSolver end

function solve_weight(
    ν::MomentMatrix{T},
    centers,
    ::MomentMatrixWeightSolver,
) where {T}
    if isempty(centers)
        # Failing for `BigFloat`
        return T[]
    end
    vars = MP.variables(ν)
    A = Matrix{T}(undef, length(ν.Q.Q), length(centers))
    vbasis = vectorized_basis(ν)
    for i in eachindex(centers)
        η = dirac(vbasis, vars => centers[i])
        A[:, i] = moment_matrix(η, ν.basis).Q.Q
    end
    return A \ ν.Q.Q
end

"""
    struct MomentVectorWeightSolver{T}
        rtol::T
        atol::T
    end

Given a moment matrix `ν` and the atom centers, first convert the moment matrix
to a vector of moments, using [`moment_vector(ν; rtol=rtol, atol=atol)`](@ref moment_vector)
and then determine the weights by solving a linear system over the monomials obtained.

If the moment values corresponding to the same monomials can have small differences,
[`moment_vector`](@ref) can throw an error if `rtol` and `atol` are not small enough.
Alternatively to tuning these tolerances [`MomentVectorWeightSolver`](@ref) can be used instead.
"""
struct MomentVectorWeightSolver{T}
    rtol::T
    atol::T
end
function MomentVectorWeightSolver{T}(;
    rtol = Base.rtoldefault(T),
    atol = zero(T),
) where {T}
    return MomentVectorWeightSolver{T}(rtol, atol)
end
function MomentVectorWeightSolver(; rtol = nothing, atol = nothing)
    if rtol === nothing && atol === nothing
        return MomentVectorWeightSolver{Float64}()
    elseif rtol !== nothing
        if atol === nothing
            return MomentVectorWeightSolver{typeof(rtol)}(; rtol = rtol)
        else
            return MomentVectorWeightSolver{typeof(rtol)}(;
                rtol = rtol,
                atol = atol,
            )
        end
    else
        return MomentVectorWeightSolver{typeof(atol)}(; atol = atol)
    end
end

function solve_weight(
    ν::MomentMatrix{T,<:MB.SubBasis{MB.Monomial}},
    centers,
    solver::MomentVectorWeightSolver,
) where {T}
    μ = moment_vector(ν; rtol = solver.rtol, atol = solver.atol)
    vars = MP.variables(μ)
    A = Matrix{T}(undef, length(μ.basis), length(centers))
    for i in eachindex(centers)
        A[:, i] =
            dirac(MB.keys_as_monomials(μ.basis), vars => centers[i]).values
    end
    return A \ μ.values
end

"""
    atomic_measure(ν::MomentMatrix, rank_check::RankCheck, [dec::LowRankLDLTAlgorithm], [solver::SemialgebraicSets.AbstractAlgebraicSolver])

Return an `AtomicMeasure` with the atoms of `ν` if it is atomic or `nothing` if
`ν` is not atomic. The `rank_check` and `dec` parameters are passed as is to the
[`low_rank_ldlt`](@ref) function. By default, `dec` is an instance of
[`SVDLDLT`](@ref). The extraction relies on the solution of a system of
algebraic equations. using `solver`. For instance, given a
[`MomentMatrix`](@ref), `μ`, the following extract atoms using a `rank_check` of
`1e-4` for the low-rank decomposition and homotopy continuation to solve the
obtained system of algebraic equations.
```julia
using HomotopyContinuation
solver = SemialgebraicSetsHCSolver(; compile = false)
atoms = atomic_measure(ν, 1e-4, solver)
```
If no solver is given, the default solver of SemialgebraicSets is used which
currently computes the Gröbner basis, then the multiplication matrices and
then the Schur decomposition of a random combination of these matrices.
For floating point arithmetics, homotopy continuation is recommended as it is
more numerically stable than Gröbner basis computation.
"""
function atomic_measure(
    ν::MomentMatrix,
    rank_check::RankCheck,
    args...;
    weight_solver = MomentMatrixWeightSolver(),
)
    compute_support!(ν, rank_check, args...)
    supp = ν.support
    if isnothing(supp)
        return
    end
    if !is_zero_dimensional(supp)
        return
    end
    centers = collect(supp)
    weights = solve_weight(ν, centers, weight_solver)
    isf = isfinite.(weights)
    weights = weights[isf]
    centers = centers[isf]
    if isempty(centers)
        nothing
    else
        AtomicMeasure(MP.variables(ν), WeightedDiracMeasure.(centers, weights))
    end
end

function atomic_measure(ν::AbstractMomentMatrix, ranktol::Real, args...; kws...)
    return atomic_measure(ν, LeadingRelativeRankTol(ranktol), args...; kws...)
end

"""
    atomic_measure(ν::BlockDiagonalMomentMatrix, rank_check[, solver]; rtol)

Extract a measure representing all the real moment blocks. Each vector in a
block's kernel gives a polynomial that vanishes on the support. Solve these
equations together, then fit nonnegative weights to the observed entries.
Several measures can represent the same blocks when cross moments are missing.

The rank check applies to the pooled singular values of the blocks. Return
`nothing` if the kernels do not determine finitely many candidate centers or
if the recovered weights do not reproduce the moments to relative tolerance
`rtol`. The algebraic system is solved, and by default `rtol` is set, to the
square root of the [`accuracy`](@ref) of the rank selection, as the kernels of
noisy blocks are only approximately consistent.
"""
function atomic_measure(
    ν::BlockDiagonalMomentMatrix{T},
    rank_check::RankCheck,
    solver::Union{Nothing,SS.AbstractAlgebraicSolver} = nothing;
    rtol = nothing,
) where {T<:Real}
    blocks = filter(b -> !isempty(b.basis), ν.blocks)
    if isempty(blocks)
        return nothing
    end
    polys = map(blocks) do block
        return [
            MB.convert_basis(MB.FullBasis{MB.Monomial}(MP.variables(p)), p)
            for p in block.basis
        ]
    end
    vars = MP.variables(reduce(vcat, polys))
    if isempty(vars)
        centers = [float(T)[]]
        tol = something(rtol, Base.rtoldefault(float(T)))
        return _fit_block_measure(blocks, polys, vars, centers, tol)
    end
    decompositions = [svd(value_matrix(b)) for b in blocks]
    modes = [
        (d.S[j], i, j) for (i, d) in enumerate(decompositions) for
        j in eachindex(d.S)
    ]
    sort!(modes; by = first, rev = true)
    σ = first.(modes)
    r = rank_from_singular_values(σ, rank_check)
    if iszero(r) || length(modes) - r < length(vars)
        return nothing
    end
    basis = MB.FullBasis{MB.Monomial}(vars)
    equations = map(view(modes, (r+1):length(modes))) do (_, i, j)
        coefficients = view(decompositions[i].U, :, j)
        p = sum(v * q for (v, q) in zip(coefficients, polys[i]))
        return first(SA.promote_bases(p, basis))
    end
    tol = √accuracy(σ, r, rank_check)
    V = algebraic_set(equations, SS.Buchberger(tol), _some_args(solver)...)
    if !is_zero_dimensional(V) || isempty(V)
        return nothing
    end
    return _fit_block_measure(
        blocks,
        polys,
        vars,
        collect(V),
        something(rtol, tol),
    )
end

function _fit_block_measure(blocks, polys, vars, centers, rtol)
    # Each column contains the observed moments of a unit mass at one center.
    A = stack(centers) do c
        evaluations = [[p(vars => c) for p in ps] for ps in polys]
        return [
            v[i] * v[j] for v in evaluations for j in eachindex(v) for i in 1:j
        ]
    end
    values =
        [b.Q[i, j] for b in blocks for j in eachindex(b.basis) for i in 1:j]
    # Missing cross moments can leave the weights underdetermined. Keep the
    # minimum-norm fit if it is positive, or find a nonnegative coupling.
    weights = pinv(A; rtol = rtol) * values
    if any(<(0), weights)
        weights =
            vec(NonNegLeastSquares.nonneg_lsq(A, float.(values); alg = :nnls))
    end
    # Discard numerical zero weights according to their contribution to the
    # moments. A tiny mass at a distant center may still be significant.
    atol = rtol * norm(values) / length(weights)
    keep = findall(eachindex(weights)) do i
        return weights[i] * norm(view(A, :, i)) > atol
    end
    if isempty(keep) ||
       !isapprox(view(A, :, keep) * weights[keep], values; rtol)
        return nothing
    end
    return AtomicMeasure(
        vars,
        WeightedDiracMeasure.(centers[keep], weights[keep]),
    )
end
