# Observables

```@meta
CurrentModule = AtomicStructure
DocTestSetup = quote
    using AtomicStructure
end
```

```@docs
Observable
Observable(operator::QuantumOperator, atom::Atom{T}, overlaps::Vector{<:OrbitalOverlap}, integrals::Vector, integral_map::Dict{Any,Int}, symmetries::Dict; kwargs...) where T
observe!
```

```@meta
CurrentModule = nothing
DocTestSetup = nothing
```
