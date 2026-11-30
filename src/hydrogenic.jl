import AtomicLevels: spectroscopic_label

# * Plain hydrogenics

"""
    hydrogenic!(atom[; find_lowest=false, find_lowest_ℓmax=Inf, kwargs...])

Initialize the radial orbitals of `atom` to their unscreened
hydrogenic values. This is done via simple diagonalization of the
one-body Hamiltonian for each angular symmetry. If `find_lowest` is
`true`, only the orbital(s) with the lowest energy is kept (out of
those with `ℓ≤find_lowest_ℓmax`). The `kwargs` are passed on to
[`diagonalize_one_body`](@ref) and can be used to influence how the
diagonalization is performed.
"""
function hydrogenic!(atom::Atom{T,B,O,TC,C,P}; verbosity=0, find_lowest::Bool=false, find_lowest_ℓmax=Inf, kwargs...) where {T,B,O,TC,C,P}
    # This is only for non-relativistic atoms

    print_block() do io
        verbosity > 0 && println(io, "Hydrogenic initialization of the orbitals of $(atom)")

        R,Φ = atom.radial_orbitals.args
        Φ .= zero(T)

        # Orbitals are grouped by ℓ, since they have the same one-body
        # Hamiltonian. They should rather be grouped by
        # `symmetry(orb)`, where `symmetry` dispatches on the type of
        # the orbital. This would allow for pseudo-potentials that are
        # ℓ- and s-dependent.
        orbitals = Dict{Int,Vector{O}}()
        for orb in atom.orbitals
            orbitals[getℓ(orb)] = vcat(get(orbitals, getℓ(orb), O[]), orb)
        end

        Z = charge(atom.potential)
        Q = num_electrons(outsidecoremodel(first(atom.configurations), atom.potential)) +
            # Correction needed when dealing with cations
            max(0, (num_electrons(ground_state(atom.potential)) - num_electrons(first(atom.configurations))))

        # This is a heuristic to get energy shifts that work for both
        # point charge nuclei and pseudo-potentials; the latter screen
        # the bare charge but not fully, and thus we admix with a
        # little bit of the unscreened charge.
        hydrogen_like_eng = n -> -(0.3Z+0.7Q)^2/(2n^2)

        eng_fmt = FormatSpec("+10.7f")
        Δeng_fmt = FormatSpec("+10.3e")
        fmt_eng_vec(fspec, v) = "["*join(pyfmt.(Ref(fspec), v), ", ")*"]"

        λmin = Inf

        for ℓ in keys(orbitals)
            ℓ > find_lowest_ℓmax && continue
            verbosity > 1 && println(io)
            print_block(io) do io
                min_n,max_n,nev = if any(!isbound, orbitals[ℓ])
                    ℓ+1,0,1
                else
                    min_n = minimum(getn, orbitals[ℓ])
                    max_n = maximum(getn, orbitals[ℓ])

                    nev = max_n - (min_n-1)
                    nev ≥ 1 || throw(BoundsError("Trying to find $(nev) eigenvalues"))
                    min_n,max_n,nev
                end

                # For shift-and-invert type of diagonalization, we target an
                # eigenvalue slightly below the lowest energy in partial wave
                # ℓ of a hydrogen-like system with point charge Z.
                Iₚℓ = hydrogen_like_eng(min_n)
                σ = 2Iₚℓ

                verbosity > 1 &&
                    println(io, "Diagonalizing symmetry ℓ = $(spectroscopic_label(ℓ)), maximum n = $(max_n) => $(nev) eigenvalues required")
                verbosity > 2 &&
                    println(io, "Target eigenvalue: ≤ $(Iₚℓ) Ha")

                H = one_body_hamiltonian(atom, first(orbitals[ℓ]))
                λᴴ,Φᴴ = diagonalize_one_body(H, R, nev; σ=σ, io=io, verbosity=verbosity, kwargs...)
                if find_lowest
                    if first(λᴴ) < λmin
                        λmin = first(λᴴ)
                        Φ .= zero(T)
                        for orb in orbitals[ℓ]
                            j = findfirst(isequal(orb), atom.orbitals)
                            copyto!(view(Φ, :, j), view(Φᴴ, :, 1))
                        end
                    end
                else
                    for orb in orbitals[ℓ]
                        j = findfirst(isequal(orb), atom.orbitals)
                        copyto!(view(Φ, :, j), view(Φᴴ, :, nev > 1 ? getn(orb)-(min_n-1) : 1))
                    end
                end

                if verbosity > 2 && max_n > 0
                    println(io)
                    λᴴₐ = hydrogen_like_eng.(min_n:max_n)
                    iioo = IOContext(io, :color=>true)
                    pretty_table(iioo,
                                 hcat(λᴴ,λᴴₐ,λᴴ-λᴴₐ),
                                 column_labels=["Hydrogenic energies [Ha]", "Analytic energies [Ha]", "Δ [Ha]"],
                                 table_format=table_format(),
                                 formatters=[(v,i,j)->j∈1:2 ? pyfmt(eng_fmt,v) : v,
                                             (v,i,j)->j==3 ? pyfmt(Δeng_fmt,v) : v])
                end
            end
        end

        norms = zeros(length(atom.orbitals), 2)
        for j in eachindex(atom.orbitals)
            ϕ = view(atom.radial_orbitals.args[2], :, j)
            n₀ = √(dot(ϕ, atom.S, ϕ))
            iszero(n₀) || norm_rot!(atom, ϕ)
            norms[j,1] = n₀
            norms[j,2] = √(dot(ϕ, atom.S, ϕ))
        end
        if verbosity > 2
            print_block(io) do io
                println(io, "Norms")
                iioo = IOContext(io, :color=>true)
                pretty_table(iioo,
                             hcat(atom.orbitals, norms[:,1], 1 .- norms[:,2]),
                             column_labels=["Orbital", "Initial n", "1-n"],
                             table_format=table_format(data_columns=[1]),
                             formatters=[fmt__printf("%1.3e", [3])])

                if verbosity > 3
                    println(io)
                    norms = norm.(Ref(atom), eachindex(atom.configurations))
                    pretty_table(iioo,
                                 hcat(atom.configurations, norms, norms .- 1),
                                 column_labels=["Cfg", "Norm", "Norm-1"],
                                 table_format=table_format(data_columns=[1]),
                                 formatters=[fmt__printf("%1.3e", [3])])
                end
            end
        end
    end

    atom
end

# * Screened hydrogenics

"""
    screened_hydrogenic!(atom[; kwargs...])

Initialize the radial orbitals of `atom` to their screened hydrogenic
values. This is done via simple diagonalization of the one-body
Hamiltonian for each orbital with screening computed from all the
other orbitals of the first configuration of `atom`. The `kwargs` are
passed on to [`diagonalize_one_body`](@ref) and can be used to
influence how the diagonalization is performed.
"""
function screened_hydrogenic!(atom::Atom{T,B,O,TC,C,P}; verbosity=0, kwargs...) where {T,B,O,TC,C,P}
    # This is only for non-relativistic atoms

    print_block() do io
        verbosity > 0 && println(io, "Hydrogenic initialization of the orbitals of $(atom)")

        R,Φ = atom.radial_orbitals.args
        Φ .= zero(T)

        cfg = first(atom.configurations)

        Z = charge(atom.potential)
        Q = num_electrons(outsidecoremodel(cfg, atom.potential))
        # This is a heuristic to get energy shifts that work for both
        # point charge nuclei and pseudo-potentials; the latter screen
        # the bare charge but not fully, and thus we admix with a
        # little bit of the unscreened charge.
        hydrogen_like_eng = σ -> -(0.3Z+0.7Q-σ)^2/2

        eng_fmt = FormatSpec("+10.7f")
        Δeng_fmt = FormatSpec("+10.3e")

        for (i,o) in enumerate(atom.orbitals)
            isbound(o) || continue
            print_block(io) do io
                # For shift-and-invert type of diagonalization, we
                # target an eigenvalue slightly below the lowest
                # energy of a hydrogen-like system with point charge
                # Z - sc.
                sc = screening(getspatialorb(o), cfg)
                Vsc = operator(potential_matrix(r -> sc/r, R), R)
                Iₚ = hydrogen_like_eng(0)
                σ = 2Iₚ
                nev = getn(o)-getℓ(o)

                verbosity > 1 &&
                    println(io, "Diagonalizing orbital $o with screening $sc")
                verbosity > 2 &&
                    println(io, "Target eigenvalue: ≤ $(Iₚ) Ha")

                H = one_body_hamiltonian(atom, o) + Vsc
                λᴴ,Φᴴ = diagonalize_one_body(H, R, nev; σ=σ, io=io, verbosity=verbosity, kwargs...)
                copyto!(view(Φ, :, i), view(Φᴴ, :, nev))

                if verbosity > 2
                    println(io, "Hydrogenic energy $(pyfmt(eng_fmt, λᴴ[1])) Ha")
                    println(io, "Target energy     $(pyfmt(eng_fmt, Iₚ)) Ha")
                    println(io, "Δ                 $(pyfmt(Δeng_fmt, λᴴ[1]-Iₚ)) Ha")
                end
            end
        end
    end

    atom
end

# ** Screening

@doc raw"""
    screening(i, j)

Compute the amount of screening of orbital `i` due to orbital `j`,
according to the formula

```math
\sigma_{ij} = \left\{
1 + \left[
\frac{3n_j^2 - \ell_j(\ell_j+1)}{3n_i^2 - \ell_i(\ell_i+1)}
\right]^2
\right\}^{-3/2}
```

taken from Eq. (10) of

    Bessis, N., & Bessis, G. (1981). Analytic Atomic Shielding
    Parameters. The Journal of Chemical Physics, 74(6),
    3628–3630. http://dx.doi.org/10.1063/1.441475
"""
function screening(i::AbstractOrbital, j::AbstractOrbital)
    r = (3j.n^2 - j.ℓ*(j.ℓ+1))/(3i.n^2 - i.ℓ*(i.ℓ+1))
    (1 + r^2)^(-3/2)
end

@doc raw"""
    screening(i, c)

Compute the screening of orbital `i` due to all _other_ orbitals of
configuration `c`:

```math
\sigma_i = \sum_j (w_j-\delta_{ij})\sigma_{ij}
```

where ``w_j`` is the occupancy of orbital `j`.

# Examples

```jldoctest
julia> AtomicStructure.screening(o"1s", c"1s2 2s2")
0.3820869935387247
```

The `1s` orbital is only slightly screened by the other `1s` electron
and the 2 `2s` electrons, whereas

```jldoctest
julia> AtomicStructure.screening(o"2s", c"1s2 2s2")
2.179703979102134
```

shows that the `2s` electron is screened by both the `1s` electrons
and a little bit of the the other `2s` electron.
"""
function screening(i::AbstractOrbital, c::Configuration)
    σᵢ = 0.0
    for (j,wⱼ,_) in c
        σᵢ += (wⱼ - (i==j))*screening(i, getspatialorb(j))
    end
    σᵢ
end

export hydrogenic!
