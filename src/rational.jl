# Rational approximation of a tidal response over forcing frequency, for the frequency tables of `response.jl`.
#
# AAA algorithm (Nakatsukasa, Sète & Trefethen 2018, SIAM J. Sci. Comput. 40, A1494): the approximant is kept in
# barycentric form r(t) = sum_j w_j f_j / (t - z_j) / sum_j w_j / (t - z_j); support points z_j are added greedily
# where the current approximant misses the data most, and the weights are the right singular vector of the Loewner
# matrix belonging to its smallest singular value. A damped resonance of the response is a pole of k(σ) close to the
# real axis, which a rational function represents exactly, while a polynomial needs many samples across it.
#
# The abscissa is t = σ / scale (scale: the largest sampled σ), so that the support points are of order one.

module rational

    using LinearAlgebra

    export RationalFit, aaa, poles_residues

    """
    Rational approximant in barycentric form on t = σ / `scale`: support points `z`, values `f`, weights `w`.
    Call it as `r(σ)`.
    """
    struct RationalFit
        z::Vector{Float64}
        f::Vector{ComplexF64}
        w::Vector{ComplexF64}
        scale::Float64
    end

    # value at σ: barycentric quotient num / den on the scaled abscissa
    function (r::RationalFit)(σ::Real)
        t = σ / r.scale
        num = zero(ComplexF64); den = zero(ComplexF64)
        @inbounds for j in eachindex(r.z)
            d = t - r.z[j]
            d == 0 && return r.f[j]                     # on a support point: its value (interpolatory)
            c = r.w[j] / d
            num += c * r.f[j]; den += c
        end
        return num / den
    end

    """
        aaa(σ, F; tol=1e-13, mmax=150) -> RationalFit

    AAA approximation of the values `F` at the distinct positive abscissae `σ`, stopped when the approximant matches
    every sample to `tol` times the largest |F| or after `mmax` support points (at most `length(σ) - 1`).
    """
    function aaa(σ::AbstractVector{<:Real}, F::AbstractVector{<:Number}; tol::Float64 = 1e-13, mmax::Int = 150)
        M = length(σ)
        M == length(F) || throw(DimensionMismatch("aaa: $(M) abscissae and $(length(F)) values"))
        M >= 1 || throw(ArgumentError("aaa: no samples"))
        allunique(σ) || throw(ArgumentError("aaa: the abscissae must be distinct"))
        scale = maximum(abs, σ)
        scale > 0 || throw(ArgumentError("aaa: the abscissae must not all be zero"))

        Z = Float64.(σ) ./ scale                        # abscissae of order one
        Fv = ComplexF64.(F)
        M == 1 && return RationalFit(Z, Fv, ComplexF64[1.0], scale)   # one sample: a constant

        J = collect(1:M)                                # samples not (yet) support points
        zs = Float64[]; fs = ComplexF64[]; w = ComplexF64[1.0]
        R = fill(sum(Fv) / M, M)                        # current approximant at the samples (start: the mean)
        tolF = tol * maximum(abs, Fv)
        C = zeros(ComplexF64, M, 0)                     # Cauchy matrix 1 / (Z_i - z_j)
        for _ in 1:min(mmax, M - 1)
            # new support point: the sample with the largest error
            j = J[argmax(abs.(Fv[J] .- R[J]))]
            push!(zs, Z[j]); push!(fs, Fv[j]); deleteat!(J, findfirst(==(j), J))
            col = zeros(ComplexF64, M)
            for i in J
                col[i] = 1 / (Z[i] - Z[j])
            end
            C = hcat(C, col)
            # weights: right singular vector of the Loewner matrix for its smallest singular value
            A = Fv[J] .* C[J, :] .- C[J, :] .* transpose(fs)
            w = svd(A; full = true).V[:, end]
            # approximant at the other samples; exact at the support points
            N = C[J, :] * (w .* fs); D = C[J, :] * w
            R = copy(Fv); R[J] = N ./ D
            maximum(abs.(Fv .- R)) <= tolF && break
        end
        return RationalFit(zs, fs, w, scale)
    end

    """
        poles_residues(r) -> (poles, residues)

    Poles of the approximant in σ (finite eigenvalues of the barycentric pencil) and the residues of r(σ) there.
    """
    function poles_residues(r::RationalFit)
        m = length(r.z)
        m <= 1 && return (ComplexF64[], ComplexF64[])  # a constant has no poles
        # poles: zeros of the denominator, the finite eigenvalues of the arrowhead pencil (E, B)
        E = zeros(ComplexF64, m + 1, m + 1)
        E[1, 2:end] .= r.w
        E[2:end, 1] .= 1
        for j in 1:m
            E[j+1, j+1] = r.z[j]
        end
        B = Matrix{ComplexF64}(I, m + 1, m + 1)
        B[1, 1] = 0
        ev = eigvals(E, B)
        pt = ComplexF64[p for p in ev if isfinite(p) && abs(p) < 1e8]   # drop the infinite eigenvalues
        res = similar(pt)
        # residue: numerator over the derivative of the denominator at the pole
        for (i, p) in enumerate(pt)
            num = sum(r.w .* r.f ./ (p .- r.z))
            dden = -sum(r.w ./ (p .- r.z) .^ 2)
            res[i] = num / dden * r.scale                   # residue in σ: r ~ res / (σ - σ_p)
        end
        return pt .* r.scale, res
    end

end
