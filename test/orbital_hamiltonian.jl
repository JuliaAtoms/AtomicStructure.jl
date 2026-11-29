@testset "Orbital Hamiltonian" begin
    import AtomicStructure: OrbitalHamiltonian, coefficient
    import LazyArrays: materialize!, MulAdd

    # The action of an OrbitalHamiltonian is computed by accumulating
    # the actions of its terms, i.e. via five-argument mul! with
    # β = 1. This should yield the same result as applying the terms
    # one by one, independent of the order of the terms, for all
    # kinds of bases. (The five-argument mul! of ImplicitDerivative
    # used to apply M⁻¹ also to the previous contents of the output,
    # such that the result depended on the order of the terms, which
    # in turn depends on the iteration order of a Dict.)
    @testset "$(grid_type)" for grid_type in (:fd_uniform, :fd_staggered, :fd_loglin,
                                              :implicit_fd, :fedvr, :bsplines)
        nucleus = pc"Be"
        R = get_atom_grid(grid_type, 20.0, nucleus)
        atom = Atom(R, spin_configurations(ground_state(nucleus)),
                    nucleus, eltype(R), verbosity=0)
        fock = Fock(atom)
        P = atom.radial_orbitals.args[2]
        T = eltype(P)
        m = size(P, 1)

        for eq in fock.equations.equations
            H = eq.hamiltonian
            c = H.mix_coeffs
            @test length(H.terms) > 1

            x = applied(*, R, P[:, findfirst(isequal(H.orbital), atom.orbitals)])

            # Reference: apply each term separately and sum the results.
            ref = zeros(T, m)
            for term in H.terms
                tmp = applied(*, R, zeros(T, m))
                materialize!(MulAdd(coefficient(term, c), term.A, x, zero(T), tmp))
                ref .+= tmp.args[2]
            end

            for terms in (H.terms, reverse(H.terms))
                H′ = OrbitalHamiltonian(H.R, terms, H.mix_coeffs, H.projector, H.orbital)
                y = applied(*, R, fill(T(NaN), m))
                copyto!(y, applied(*, H′, x))
                @test y.args[2] ≈ ref
            end
        end
    end
end
