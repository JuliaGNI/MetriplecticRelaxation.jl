using ExplicitImports
using MetriplecticRelaxation
using Test

@testset "$(rpad("Explicit Imports", 80))" begin
    # `MetriplecticRelaxation` relies on implicit imports from CairoMakie, FFTW,
    # GeometricBrackets, LinearAlgebra, Printf, and SparseArrays.
    test_explicit_imports(MetriplecticRelaxation;
        no_implicit_imports = false)
end
