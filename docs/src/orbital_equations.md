# Orbital equations

```@meta
CurrentModule = AtomicStructure
DocTestSetup = quote
    using AtomicStructure
end
```

## Hamiltonian

```@docs
OrbitalHamiltonianTerm
coefficient
OrbitalHamiltonian
Projector
projectout!
SCF.energy_matrix!(H::HM, hamiltonian::OrbitalHamiltonian{aO,bO,O,T}, ϕ::RadialOrbital{T}) where {HM<:AbstractMatrix,aO,bO,O,T}
Base.filter(fun::Function, H::OrbitalHamiltonian)
Base.copyto!(dest::M, hamiltonian::OrbitalHamiltonian) where {T,M<:AbstractMatrix{T}}
Base.:(+)(h::OrbitalHamiltonian{O,T,B,OV,Proj}, λ::UniformScaling) where {O,T,B,OV,Proj}
Base.:(-)(h::OrbitalHamiltonian, λ::UniformScaling)
```

## Orbital integrals and terms

```@docs
OrbitalIntegral
OrbitalOverlapIntegral
AtomicStructure.OperatorMatrixElement
SCF.update!(oo::OrbitalOverlapIntegral; kwargs...)
HFPotential
DirectPotential
SCF.update!(p::DirectPotential{O,T,B,OV,RO,P}; kwargs...) where {O,T,B,OV,RO,P}
LazyArrays.materialize!(ma::MulAdd{<:Any, <:Any, <:Any, <:Any, <:DirectPotential, <:Any, <:Any})
ExchangePotential
LazyArrays.materialize!(ma::MulAdd{<:Any, <:Any, <:Any, <:Any, <:ExchangePotential, <:Any, <:Any})
SourceTerm
ShiftTerm
```

## Orbital equations

```@docs
AtomicOrbitalEquation
SCF.energy(hfeq::AtomicOrbitalEquation, which::Symbol=:total)
```

```@meta
CurrentModule = nothing
DocTestSetup = nothing
```
