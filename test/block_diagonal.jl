include("setup.jl")

@testset "Block-diagonal atomic measures" begin
    Mod.@polyvar x y z
    function block(monos, atoms)
        return MomentMatrix{Float64}(monos) do i, j
            return sum(atoms) do atom
                return atom.weight *
                       (monos[i] * monos[j])([x, y, z] => atom.center)
            end
        end
    end

    # Overlapping variable cliques determine both the pairing and the masses.
    atoms = [
        WeightedDiracMeasure([1.0, -1.0, 2.0], 2.0),
        WeightedDiracMeasure([3.0, 1.0, 4.0], 1.0),
    ]
    M = monomial_type(x * y * z)
    xy = block(M[x^0, x, y, y^2], atoms)
    yz = block(M[z^0, z, y, y^2], atoms)
    for blocks in ([xy, yz], [yz, xy])
        η = atomic_measure(block_diagonal(blocks), 1e-8)
        @test collect(η.variables) == [x, y, z]
        @test η ≈ AtomicMeasure([x, y, z], atoms)
    end

    # Noise makes the kernels of the blocks slightly inconsistent.
    function perturb(b, noise)
        n = length(b.basis)
        E = [noise * sin(3i + 5j) for i in 1:n, j in 1:n]
        return MomentMatrix(value_matrix(b) + E + E', b.basis, 1:n)
    end
    for noise in (1e-8, 1e-6)
        noisy = block_diagonal([perturb(xy, noise), perturb(yz, noise)])
        η = atomic_measure(noisy, 1e-4)
        @test η ≈ AtomicMeasure([x, y, z], atoms) rtol = 1e-4
    end

    # A sign-symmetric split observes even powers of x and also the first
    # moment of x in a different block. The joint fit determines both weights.
    even = moment_matrix([3.0 3; 3 3], [x^0, x^2])
    odd = moment_matrix([3.0 1; 1 3], [x^0, x])
    η = atomic_measure(
        block_diagonal([even, odd]),
        LeadingRelativeRankTol(1e-8),
    )
    @test η ≈ AtomicMeasure(
        [x],
        [WeightedDiracMeasure([-1.0], 1.0), WeightedDiracMeasure([1.0], 2.0)],
    )

    # Incompatible copies of the mass cannot belong to one measure.
    inconsistent = moment_matrix([4.0 1; 1 3], [x^0, x])
    @test isnothing(atomic_measure(block_diagonal([even, inconsistent]), 1e-8))
    @test isnothing(atomic_measure(block_diagonal([odd]), 1e-8))
    @test isnothing(atomic_measure(block_diagonal(typeof(odd)[]), 1e-8))

    # A positive constant in zero variables is a mass at the empty tuple.
    unit = constant_monomial(monomial_type(x))
    if isempty(variables(unit))
        mass = moment_matrix(fill(3.0, 1, 1), [unit])
        η = atomic_measure(block_diagonal([mass]), 1e-8)
        @test only(η.atoms) ≈ WeightedDiracMeasure(Float64[], 3.0)
    end

    # A single kernel equation in two variables leaves an infinite support.
    line = moment_matrix(Diagonal([1.0, 0.0, 1.0]), [(x*y)^0, x, y])
    @test isnothing(atomic_measure(block_diagonal([line]), 1e-8))
    @test isnothing(atomic_measure(block_diagonal([line, line]), 1e-8))

    # Chebyshev blocks use T₂(x) = 2x² - 1 in the kernel and weight fit.
    cheb(ms) = MB.SubBasis{MB.Chebyshev}(ms)
    linear = MomentMatrix([1.0 2; 2 4], cheb([x^0, x]), 1:2)
    quadratic = MomentMatrix([1.0 7; 7 49], cheb([x^0, x^2]), 1:2)
    η = atomic_measure(block_diagonal([linear, quadratic]), 1e-8)
    @test η ≈ AtomicMeasure([x], [WeightedDiracMeasure([2.0], 1.0)])

    # Two skewed marginals admit several couplings. The minimum-norm weights
    # are signed, so verify a positive coupling against both marginals.
    atoms = [
        WeightedDiracMeasure([-1.0, -1.0, 0.0], 0.8),
        WeightedDiracMeasure([-1.0, 1.0, 0.0], 0.1),
        WeightedDiracMeasure([1.0, -1.0, 0.0], 0.1),
    ]
    M = monomial_type(x * y)
    bx = block(M[x^0, x, x^2], atoms)
    by = block(M[y^0, y, y^2], atoms)
    η = atomic_measure(block_diagonal([bx, by]), 1e-8)
    @test all(a -> a.weight > 0, η.atoms)
    for b in (bx, by)
        μ = moment_vector(η, unique(vectorized_basis(b)))
        @test value_matrix(moment_matrix(μ, b.basis)) ≈ value_matrix(b)
    end

    # The cross moment fixes the coupling and rules out the fourth center.
    bxy = block(M[x, y], atoms)
    η = atomic_measure(block_diagonal([bx, by, bxy]), 1e-8)
    @test η ≈ AtomicMeasure(
        [x, y],
        [WeightedDiracMeasure(a.center[1:2], a.weight) for a in atoms],
    )
end
