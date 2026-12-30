

module solid1d_mush
    
    include("../constants.jl")
    include("../common.jl")
    using .constants
    using .common

    using LinearAlgebra
    using DoubleFloats
    using StaticArrays


    """
        convert_params_to_prec(r, ρ, g, μ, κs, ω, ρl, κl, κd, α, ηl, ϕ, k)

    Convert input parameters into the required precision.
    
    # Arguments
    - `r::Array{Float64,2}`               : 2D array of layer boundaries.
    - `ρ::Array{Float64,1}`               : 1D array of layer densities. 
    - `g::Array{Float64,2}`               : 2D array of gravity values at the layer boundaries. 
    - `μ::Array{Float64,1}`               : 1D array of layer shear moduli.
    - `κs::Array{Float64,1}`              : 1D array of layer bulk moduli. 
    - `ω::Float64`                        : Forcing frequency.
    - `ρl::Array{Float64,1}`              : 1D array of layer liquid densities.
    - `κl::Array{Float64,1}`              : 1D array of layer liquid bulk moduli.
    - `κd::Array{Float64,1}`              : 1D array of layer drained bulk moduli.
    - `α::Array{Float64,1}`               : 1D array of layer Biot coefficients.
    - `ηl::Array{Float64,1}`              : 1D array of layer liquid viscosities.
    - `ϕ::Array{Float64,1}`               : 1D array of layer porosities.
    - `k::Array{Float64,1}`               : 1D array of layer permeabilities.

    # Returns
    Tuple of converted parameters in the required precision.
    """
    function convert_params_to_prec(r, ρ, g, μ, κs, ω, ρl, κl, κd, α, ηl, ϕ, k)
        r_prec = convert(Array{prec}, r)
        ρ_prec = convert(Array{prec}, ρ)
        g_prec = convert(Array{prec}, g)
        μ_prec = convert(Array{precc}, μ)
        κs_prec = convert(Array{precc}, κs)
        ρl_prec = convert(Array{prec}, ρl)
        κl_prec = convert(Array{prec}, κl)
        κd_prec = convert(Array{precc}, κd)
        α_prec = convert(Array{precc}, α)
        ηl_prec = convert(Array{prec}, ηl)
        ϕ_prec = convert(Array{prec}, ϕ)
        k_prec = convert(Array{prec}, k)
        ω_prec = convert(prec, ω)

        return (r_prec,  ρ_prec, g_prec, μ_prec, κs_prec, ω_prec, ρl_prec, κl_prec, κd_prec, α_prec, ηl_prec, ϕ_prec, k_prec)
    end

    
    """
        get_B(ω, r1, r2, g1, g2, ρ, μ, K, n; G0=1, inertial_terms=false)

    Compute the 6x6 numerical integrator matrix, which integrates dy/dr from `r1` to `r2` for the solid-body problem.

    # Arguments
    - `ω::prec`                          : Forcing frequency.
    - `r1::prec`                         : Starting radius for integration.
    - `r2::prec`                         : Ending radius for integration.
    - `g1::prec`                         : Gravity at radius r1.
    - `g2::prec`                         : Gravity at radius r2.
    - `ρ::prec`                          : Density at radius r.
    - `μ::precc`                         : Shear modulus at radius r.
    - `K::precc`                         : Bulk modulus at radius r.
    - `n::Int`                           : Tidal degree.

    Keyword Arguments
    - `G0=1`                             : Gravitational constant used for non-dimensional scaling.
    - `inertial_terms::Bool=false`       : Whether to include inertial terms in the motion matrix. This is not recommended for the shooting method, as it can break numerical stability.

    # Returns
    - `B::Array{precc,2}`               : 6x6 numerical integrator matrix for integrating dy/dr from r1 to r2 for the solid-body problem.

    # Notes
    See 'get_B!' for definition.
    """ 
    function get_B(ω::prec, r1::prec, r2::prec, g1::prec, g2::prec, ρ::prec, μ::precc, K::precc, n::Int; G0=one(prec), inertial_terms::Bool=false)
        B = zeros(precc, 6, 6)
        get_B!(B, ω, r1, r2, g1, g2, ρ, μ, K, n; G0=G0, inertial_terms=inertial_terms)
        return B
    end


    """
        get_B!(B, ω, r1, r2, g1, g2, ρ, μ, K, n; G0=1, inertial_terms=false)

    Compute the 6x6 numerical integrator matrix, which integrates dy/dr from `r1` to `r2` for the solid-body problem.
    `B` here represnts the RK4 integrator, given by Eq. S5.5 in Hay et al., (2025).

    # Arguments
    - `B::Array{precc,2}`                : 6x6 numerical integrator matrix for integrating dy/dr from r1 to r2 for the solid-body problem.
    - `ω::prec`                          : Forcing frequency.
    - `r1::prec`                         : Starting radius for integration.
    - `r2::prec`                         : Ending radius for integration.
    - `g1::prec`                         : Gravity at radius r1.
    - `g2::prec`                         : Gravity at radius r2.
    - `ρ::prec`                          : Density at radius r.
    - `μ::precc`                         : Shear modulus at radius r.
    - `K::precc`                         : Bulk modulus at radius r.
    - `n::Int`                           : Tidal degree.

    Keyword Arguments
    - `G0=1`                             : Gravitational constant used for non-dimensional scaling.
    - `inertial_terms::Bool=false`       : Whether to include inertial terms in the motion matrix. This is not recommended for the shooting method, as it can break numerical stability.

    # Notes
    See also [`get_B`](@ref)
    """
    function get_B!(B::Array{precc,2}, ω::prec, r1::prec, r2::prec, g1::prec, g2::prec, ρ::prec, μ::precc, K::precc, n::Int; G0=one(prec), inertial_terms::Bool=false)
        dr = r2 - r1
        rhalf = r1 + 0.5dr
        
        ghalf = g1 + 0.5*(g2 - g1)

        A1 = get_A(ω, r1, ρ, g1, μ, K, n; G0=G0, inertial_terms=inertial_terms)
        Ahalf = get_A(ω, rhalf, ρ, ghalf, μ, K, n; G0=G0, inertial_terms=inertial_terms)
        A2 = get_A(ω, r2, ρ, g2, μ, K, n; G0=G0, inertial_terms=inertial_terms)

        k16 = zeros(precc, 6, 6)
        k26 = zeros(precc, 6, 6)
        k36 = zeros(precc, 6, 6)
        k46 = zeros(precc, 6, 6)

        k16 .= dr * A1 
        k26 .= dr * Ahalf * (I + 0.5k16)
        k36 .= dr * Ahalf * (I + 0.5k26)
        k46 .= dr * A2 * (I + k36) 

        # Only compute over the first six indices
        B[1:6,1:6] .= (I + 1.0/6.0 * (k16 + 2k26 + 2k36 + k46))
    end


    """
        get_B(ω, r1, r2, g1, g2, ρ, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n; G0=1, inertial_terms=false)

    Compute the 8x8 numerical integrator matrix, which integrates dy/dr from `r1` to `r2` for the two-phase problem.

    # Arguments
    - `ω::prec`                          : Forcing frequency.
    - `r1::prec`                         : Starting radius for integration.
    - `r2::prec`                         : Ending radius for integration.
    - `g1::prec`                         : Gravity at radius r1.
    - `g2::prec`                         : Gravity at radius r2.
    - `ρ::prec`                          : Density at radius r.
    - `μ::precc`                         : Shear modulus at radius r.
    - `K::precc`                         : Bulk modulus at radius r.
    - `ρₗ::prec`                          : Liquid density at radius r.
    - `Kl::prec`                         : Liquid bulk modulus at radius r.
    - `Kd::precc`                        : Drained bulk modulus at radius r.
    - `α::precc`                         : Biot coefficient at radius r.
    - `ηₗ::prec`                          : Liquid viscosity at radius r.
    - `ϕ::prec`                          : Porosity at radius r.
    - `k::prec`                          : Permeability at radius r.
    - `n::Int`                           : Tidal degree.

    Keyword Arguments
    - `G0=1`                             : Gravitational constant used for non-dimensional scaling.
    - `inertial_terms::Bool=false`       : Whether to include inertial terms in the motion matrix. This is not recommended for the shooting method, as it can break numerical stability.

    # Returns
    - `B::Array{precc,2}`               : 8x8 numerical integrator matrix for integrating dy/dr from r1 to r2 for the two-phase problem.

    # Notes
    See 'get_B!' for definition.
    """ 
    function get_B(ω::prec, r1::prec, r2::prec, g1::prec, g2::prec, ρ::prec, μ::precc, K::precc, ρₗ::prec, Kl::prec, Kd::precc, α::precc, ηₗ::prec, ϕ::prec, k::prec, n::Int; G0=one(prec), inertial_terms::Bool=false)
        B = zeros(precc, 8, 8)
        get_B!(B, ω, r1, r2, g1, g2, ρ, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n; G0=G0, inertial_terms=inertial_terms)

        return B
    end


    """
        get_B!(B, ω, r1, r2, g1, g2, ρ, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n; G0=1, inertial_terms=false)

    Compute the 8x8 numerical integrator matrix, which integrates dy/dr from `r1` to `r2` for the two-phase problem.
    `B` here represnts the RK4 integrator, given by Eq. S5.5 in Hay et al., (2025).

    # Arguments
    - `B::Array{precc,2}`                : 8x8 numerical integrator matrix for integrating dy/dr from r1 to r2 for the two-phase problem.
    - `ω::prec`                          : Forcing frequency.
    - `r1::prec`                         : Starting radius for integration.
    - `r2::prec`                         : Ending radius for integration.
    - `g1::prec`                         : Gravity at radius r1.
    - `g2::prec`                         : Gravity at radius r2.
    - `ρ::prec`                          : Density at radius r.
    - `μ::precc`                         : Shear modulus at radius r.
    - `K::precc`                         : Bulk modulus at radius r.
    - `ρₗ::prec`                          : Liquid density at radius r.
    - `Kl::prec`                         : Liquid bulk modulus at radius r.
    - `Kd::precc`                        : Drained bulk modulus at radius r.
    - `α::precc`                         : Biot coefficient at radius r.
    - `ηₗ::prec`                          : Liquid viscosity at radius r.
    - `ϕ::prec`                          : Porosity at radius r.
    - `k::prec`                          : Permeability at radius r.
    - `n::Int`                           : Tidal degree.

    Keyword Arguments
    - `G0=1`                             : Gravitational constant used for non-dimensional scaling.
    - `inertial_terms::Bool=false`       : Whether to include inertial terms in the motion matrix. This is not recommended for the shooting method, as it can break numerical stability.

    # Notes
    See also [`get_B`](@ref)
    """
    function get_B!(B::Array{precc,2}, ω::prec, r1::prec, r2::prec, g1::prec, g2::prec, ρ::prec, μ::precc, K::precc, ρₗ::prec, Kl::prec, Kd::precc, α::precc, ηₗ::prec, ϕ::prec, k::prec, n::Int; G0=one(prec), inertial_terms::Bool=false)
        dr = r2 - r1
        rhalf = r1 + 0.5dr
        
        ghalf = g1 + 0.5*(g2 - g1)

        Abot_p = zeros(precc, 8, 8)
        Amid_p = zeros(precc, 8, 8)
        Atop_p = zeros(precc, 8, 8)

        get_A!(Abot_p, ω, r1, ρ, g1, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n; G0=G0, inertial_terms=inertial_terms)
        get_A!(Amid_p, ω, rhalf, ρ, ghalf, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n; G0=G0, inertial_terms=inertial_terms)
        get_A!(Atop_p, ω, r2, ρ, g2, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n; G0=G0, inertial_terms=inertial_terms)

        k18 = zeros(precc, 8, 8)
        k28 = zeros(precc, 8, 8)
        k38 = zeros(precc, 8, 8)
        k48 = zeros(precc, 8, 8)

        k18 .= dr * Abot_p 
        k28 .= dr *  (Amid_p .+ 0.5Amid_p *k18) 
        k38 .= dr *  (Amid_p .+ 0.5*Amid_p *k28)
        k48 .= dr *  (Atop_p .+ Atop_p*k38) 

        I8 = SMatrix{8,8,precc}(I)

        B .= (I8 + 1.0/6.0 .* (k18 .+ 2*(k28 .+ k38) .+ k48))
    end


    """
        get_B_product!(Bprod2, ω, r, ρ, g, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n; G0=1, inertial_terms=false)

    Compute the product of the 8x8 B matrices within a primary layer. This is used to propgate the
    y solution across a single two-phase primary layer. Bprod is denoted by D in Eq. S5.14 in 
    Hay et al., (2025).

    # Arguments
    - `Bprod2::Array{precc}`             : 8x8x(nr-1)x(nlayers-1) array to store the B products across each secondary layer within each primary layer. 
    - `ω::prec`                          : Forcing frequency.
    - `r::SubArray{prec}`                : 1D array of layer boundaries.
    - `ρ::prec`                          : 1D array of layer densities. 
    - `g::SubArray{prec}`                : 1D array of gravity values at the layer boundaries. 
    - `μ::precc`                         : 1D array of layer shear moduli.
    - `K::precc`                         : 1D array of layer bulk moduli.
    - `ρₗ::prec`                          : 1D array of liquid densities at layer boundaries.
    - `Kl::prec`                         : 1D array of liquid bulk moduli at layer boundaries.
    - `Kd::precc`                        : 1D array of drained bulk moduli at layer boundaries.
    - `α::precc`                         : 1D array of Biot coefficients at layer boundaries.
    - `ηₗ::prec`                          : 1D array of liquid viscosities at layer boundaries.
    - `ϕ::prec`                          : 1D array of porosities at layer boundaries.
    - `k::prec`                          : 1D array of permeabilities at layer boundaries.
    - `n::Int`                           : Tidal degree.    

    Keyword Arguments
    - `G0=1`                             : Gravitational constant used for non-dimensional scaling.
    - `inertial_terms::Bool=false`       : Whether to include inertial terms in the motion matrix. This is not recommended for the shooting method, as it can break numerical stability.
    """
    function get_B_product!(Bprod2::Array{precc}, ω::prec, r::SubArray{prec}, ρ::prec, g::SubArray{prec}, μ::precc, K::precc, ρₗ::prec, Kl::prec, Kd::precc, α::precc, ηₗ::prec, ϕ::prec, k::prec, n::Int; G0=one(prec), inertial_terms::Bool=false)
        # Check dimensions of Bprod2

        nr = size(r)[1]

        Bstart = zeros(precc, 8, 8)
        B = zeros(precc, 8, 8)

        for i in 1:6
            Bstart[i,i] = 1
        end

        # if layer is porous, 
        # don't filter out y7 and y8 components
        if ϕ>0
            Bstart[7,7] = 1
            Bstart[8,8] = 1  
        end

        r1 = r[1]
        g1 = g[1]
        for j in 1:nr-1
            r2 = r[j+1]
            g2 = g[j+1]

            if ϕ>0 
                get_B!(B, ω, r1, r2, g1, g2, ρ, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n; G0=G0, inertial_terms=inertial_terms)
            else
                get_B!(B, ω, r1, r2, g1, g2, ρ, μ, K, n; G0=G0, inertial_terms=inertial_terms)
            end

            Bprod2[:,:,j] .= B * (j==1 ? Bstart : @view(Bprod2[:,:,j-1])) 

            r1 = r2
            g1 = g2 
        end
    end


    """
        compute_M(ω, r, ρ, g, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n, ρ_core, μ_core, κ_core, scales; core="liquid", inertial_terms=false)

    Compute the 4x4 M matrix, which relates the solution at the surface and porous layer interface to the core solution.
     
    # Arguments
    - `ω::prec`                          : Forcing frequency.
    - `r::Array{prec,2}`                 : 2D array of layer boundaries.
    - `ρ::Array{prec,1}`                 : 1D array of layer densities. 
    - `g::Array{prec,2}`                 : 2D array of gravity values at the layer boundaries. 
    - `μ::Array{precc,1}`                : 1D array of layer shear moduli.
    - `K::Array{precc,1}`                : 1D array of layer bulk moduli.
    - `ρₗ::Array{prec,1}`                 : 1D array of liquid densities at layer boundaries.
    - `Kl::Array{prec,1}`                : 1D array of liquid bulk moduli at layer boundaries.
    - `Kd::Array{precc,1}`               : 1D array of drained bulk moduli at layer boundaries.
    - `α::Array{precc,1}`                : 1D array of Biot coefficients at layer boundaries.
    - `ηₗ::Array{prec,1}`                 : 1D array of liquid viscosities at layer boundaries.
    - `ϕ::Array{prec,1}`                 : 1D array of porosities at layer boundaries.
    - `k::Array{prec,1}`                 : 1D array of permeabilities at layer boundaries.
    - `n::Int`                           : Tidal degree.
    - `ρ_core::prec`                     : Density of the core.
    - `μ_core::precc`                    : Shear modulus of the core.
    - `κ_core::precc`                    : Bulk modulus of the core.
    - `scales::Vector{prec}`             : Vector of scaling parameters for non-dimensionalization.

    # Keyword Arguments
    - `core::String="liquid"`            : Type of core, either "liquid" or "solid". This is used to compute the starting vector for the numerical integration across the interior.
    - `inertial_terms::Bool=false`       : Whether to include inertial terms in the motion matrix. This is not recommended for the shooting method, as it can break numerical stability.

    # Returns
    - `M::Array{precc,2}`                : 4x4 M matrix, which is used to propagate the solution across the entire interior. 
    - `y1_4::Array{precc,4}`             : 4D array of the y solutions across each layer, which is used in the `compute_y` function to compute the solution vector across the interior.
    - `S::Vector{Matrix{precc}}`         : Vector of 8x8 matrices representing the normalization.
    - `scale::Vector{prec}`              : Vector of scaling parameters for non-dimensionalization.
    """
    function compute_M(ω::prec, r::Array{prec,2}, ρ::Array{prec,1}, g::Array{prec,2}, μ::Array{precc,1}, K::Array{precc,1}, ρₗ::Array{prec,1}, Kl::Array{prec,1}, Kd::Array{precc,1}, α::Array{precc,1}, ηₗ::Array{prec,1}, ϕ::Array{prec,1}, k::Array{prec,1}, n::Int, ρ_core::prec, μ_core::precc, κ_core::precc, scales::Vector{prec}; core::String="liquid", inertial_terms::Bool=false)
        porous_layer = ϕ .> 0.0

        ## Convert parameters to the precision of precc:
        r, ρ, g, μ, K, ω, ρₗ, Kl, Kd, α, ηₗ, ϕ, k = convert_params_to_prec(r, ρ, g, μ, K, ω, ρₗ, Kl, Kd, α, ηₗ, ϕ, k)

        sum(porous_layer) > 1.0 && error("Can only handle one porous layer for now!")

        nlayers = size(r)[2]
        nsublayers = size(r)[1]

        # non-dimensional scaling
        R0, M0, ω0, ρ0, G0, g0, μ0, S, Sinv = get_scales(scales[1], scales[2], scales[3]; Y=[1,2,3,4,5,6,7,8])

        scale = [R0, M0, ω0, ρ0, G0, g0, μ0]

        # Scale physical profiles to be dimensionless
        rs = r ./ R0
        ρs = ρ ./ ρ0
        gs = g ./ g0
        μs = μ ./ μ0
        Ks = K ./ μ0
        ωs = ω / ω0 
        ρₗs = ρₗ./ρ0
        Kls = Kl./μ0
        Kds = Kd./μ0
        ηₗs = ηₗ./(μ0/ω0)
        ks = k./R0^2

        # Define starting vector as the core solution matrix, Y_r_C (Eq. S5.15)
        # Core basis must be evaluated at the core-mantle boundary itself (rs[1,1])
        if porous_layer[1]
            y_start = get_Ic(ωs, rs[1,1], ρ_core/ρ0, gs[1,1], μ_core/μ0, κ_core/μ0, core, n; G0=G0, Y=[1,2,3,4,5,6,7,8])
        else
            y_start = zeros(precc, 8, 4)
            y_start[1:6, 1:3] .= get_Ic(ωs, rs[1,1], ρ_core/ρ0, gs[1,1], μ_core/μ0, κ_core/μ0, core, n; G0=G0, Y=[1,2,3,4,5,6])
        end

        y1_4 = zeros(precc, 8,   4, nsublayers-1, nlayers)  # Four linearly independent y solutions
        
        for i in 1:nlayers
            Bprod = zeros(precc, 8, 8, nsublayers-1) # D matrix from Eq. S5.13
            @views get_B_product!(Bprod, ωs, rs[:,i], ρs[i], gs[:,i], μs[i], Ks[i], ρₗs[i], Kls[i], Kds[i], α[i], ηₗs[i], ϕ[i], ks[i], n; G0=G0, inertial_terms=inertial_terms)

            # Modify starting vector if the layer is porous
            # If a new porous layer (i.e., sitting on a non-porous layer)
            # reset the pore pressure and darcy flux
            if porous_layer[i] && (i > 1 && !porous_layer[i-1])
                y_start[7,4] = 1.0          # Non-zero pore pressure
                y_start[8,4] = 0.0          # Zero radial melt flux W
            elseif !porous_layer[i]
                y_start[7:8, :] .= 0.0      # Pore pressure and flux undefined
            end

            for j in 1:nsublayers-1
                y1_4[:,:,j,i] = @view(Bprod[:,:,j]) * y_start 
            end

            y_start[:,:] .= @view(y1_4[:,:,end,i])
        end

        # Get solution at the surface and porous layer interface (Eq. S5.20)
        M = zeros(precc, 4,4)
        
        M[1, :] .= y1_4[3,:,end,end] # Row 1 - Radial Stress
        M[2, :] .= y1_4[4,:,end,end] # Row 2 - Tangential Stress
        M[3, :] .= y1_4[6,:,end,end] # Row 3 - Potential Stress
        
        has_porous = false
        for i in 1:nlayers
            if porous_layer[i]
                M[4, :] .= y1_4[8, :, end, i] # Row 4 - radial melt flux W
                has_porous = true
            end
        end

        # If no porous layer present, set an isolated dummy identity condition
        if !has_porous
            M[4, :] .= 0.0
            M[4, 4] = 1.0  # Decouples C[4] from the 3x3 system
        end
        
        return M, y1_4, S, scale
    end


    """
        compute_y(r, g, M, y1_4, n; load=false)

    Compute the 8x1 solution vector at the surface and porous layer interface, which is used to compute the strain, 
    Darcy flux, and pore pressure at a particular radial level. This is given by Eq. S5.20 in Hay et al., (2025).

    # Arguments
    - `r::Array{prec,2}`                 : 2D array of layer boundaries.
    - `g::Array{prec,2}`                 : 2D array of gravity values at the layer boundaries. 
    - `M::Array{precc,2}`                : 4x4 M matrix, which is used to propagate the solution across the entire interior. 
    - `y1_4::Array{precc,4}`             : 4D array of the y solutions across each layer, which is used in the `compute_y` function to compute the solution vector across the interior.
    - `n::Int`                           : Tidal degree.
    - `S::Matrix{prec}`                  : 8x8 matrix representing the normalization.
    - `scale::Array{prec,1}`             : Vector of scaling parameters for non-dimensionalization.

    # Keyword Arguments
    - `load::Bool=false`                 : If true, compute the solution for a loaded problem.
    
    # Returns
    - `y::Array{ComplexF64,4}`           : 4D array of the solution vector y across the interior.
    """
    function compute_y(r::Array{prec,2}, g::Array{prec,2}, M::Array{precc,2}, y1_4::Array{precc,4}, n::Int, S::Matrix{prec}, scale::Array{prec,1}; load::Bool=false)

        tau = 0
        P = 0
        U_prime = 0
        U = 0
        if load
            U_prime = 1
        elseif !load
            U = 1
        end

        nlayers = size(r)[2]
        nsublayers = size(r)[1]

        # Compute the boundary conditions at the surface
        _, b = get_surface_bc!(r[end,end]/scale[1], g[end,end]/scale[6], n, U, U_prime, tau, P; G0=scale[5], Y=[1,2,3,4,5,6,7,8])
        
        # Compute the weights of integration for the four linearly independent solutions
        C = M \ b[collect((3, 4, 6, 8))]

        # Compute the modal solution vector y across the interior
        y = zeros(ComplexF64, 8, nsublayers-1, nlayers)

        for i in 1:nlayers
            for j in 1:nsublayers-1
                # modal solution = dimensional scaling * elementary solutions * weights of integration
                y[:,j,i] = S*@view(y1_4[:,:,j,i])*C
            end
        end

        return y
    end


    """
        get_heating_profile(y, r, g, μ, Ks, ω, ρl, Kd, α, ηl, ϕ, k, n)

    Tidal heating of every layer, per unit forcing, for a single degree `n`: the exact angular integrals (`shear_integral`)
    of the solution at the outer face of each sublayer, averaged over the layer with `shell_average`.

    # Arguments
    - `y::Array{<:Complex,3}`            : Solution vector y (8 x sublayer x layer), returned by `compute_y`.
    - `r::Matrix`                        : Faces of the sublayers [m], 1 column per layer. `y[:, i, j]` is at `r[i+1, j]`.
    - `g::Matrix`                        : Gravity at the faces `r` [m s^-2].
    - `μ, Ks, Kd`                        : Complex shear, grain bulk and drained bulk modulus of each layer [Pa].
    - `ω::Real`                          : Forcing frequency [rad s^-1].
    - `ρl, ηl`                           : Density [kg m^-3] and viscosity [Pa s] of the melt in each layer.
    - `α, ϕ, k`                          : Biot coefficient, porosity and permeability [m^2] of each layer.
    - `n::Int`                           : Tidal degree.

    # Returns
    - `Eμ_tot, Eκ_tot, El_tot`           : Shear, compaction and Darcy heating of each layer (W/m³ per unit forcing).
    """
    function get_heating_profile(y::Array{<:Complex,3}, r::Matrix, g::Matrix, μ::AbstractVector, Ks::AbstractVector, ω::Real, ρl::AbstractVector, Kd::AbstractVector, α::AbstractVector, ηl::AbstractVector, ϕ::AbstractVector, k::AbstractVector, n::Int)
        r = Float64.(r); g = Float64.(g); ω = Float64(ω)
        L = n * (n + 1)
        heating = map(axes(r, 2)) do j
            μj, Kj, αj, ϕj, kj, ηj, ρj = ComplexF64(μ[j]), ComplexF64(Kd[j]), ComplexF64(α[j]), Float64.((ϕ[j], k[j], ηl[j], ρl[j]))...
            density = map(axes(y, 2)) do i
                yi, ri = @view(y[:, i, j]), r[i+1, j]
                e, s, a, b = strain_amplitudes(yi, ri, n, μj, Kj, αj * yi[7])
                shear = ω * imag(μj) * shear_integral(e, s, a, b, L)
                bulk = ω / 2 * imag(Kj) * abs2(e + 2a)
                ϕj > 0 || return shear, bulk, 0.0
                w9 = darcy_w9(kj, ω, ϕj, ηj, ri, ρj, g[i+1, j], yi[1], yi[5], yi[7], yi[8])
                return shear, bulk + ω / 2 * imag(Kj) * abs2(yi[7] / ComplexF64(Ks[j])), ω^2 / 2 * ηj / kj * (abs2(yi[8]) + L * abs2(w9))
            end
            return [shell_average(getindex.(density, c), r[:, j]) for c in 1:3]
        end
        return Tuple(getindex.(heating, c) for c in 1:3)
    end

end
