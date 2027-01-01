# Output of run_tides (included in module Obliqua): the heating profile and total power from the Love numbers and
# heating of the segments, the angular maps integrated where they are not kept, and the netCDF file.

"""
Check net power (W) and shell heating (W/m³) after forcing and loading. Shell volumes are in m³. With a gas piece
(`gas`) the interior takes a share of the tidal work only: its heating is then at most the work, not equal to it.
"""
function check_tidal_power(bulk, profile, enforce_ec, heating, dv; gas::Bool = false)
    isfinite(bulk) && bulk >= 0 || throw(DomainError(bulk, "Invalid bulk tidal power"))
    isfinite(profile) && profile >= 0 || throw(DomainError(profile, "Invalid integrated tidal heating"))
    minimum(heating) >= -1e-10 * (profile / sum(dv)) ||
        throw(DomainError(minimum(heating), "Negative net tidal heating in a shell (W/m³)"))
    if enforce_ec && !gas && abs(profile - bulk) > 1e-10 * bulk
        throw(DomainError(profile, "Integrated tidal heating differs from the tidal work of $bulk W"))
    end
    if enforce_ec && gas && profile > (1 + 1e-10) * bulk
        throw(DomainError(profile, "Integrated interior heating above the tidal work of $bulk W"))
    end
end


"""
    integrate_maps(maps...) -> Tuple

Area-weighted integral of heating maps over colatitude and longitude (dims 2 and 3), on the grid of `constants.jl`.
"""
function integrate_maps(maps...)
    lat_vals = deg2rad.(collect(0:res:180))
    dres   = deg2rad.(res)
    weight = reshape(sin.(lat_vals), 1, :, 1, 1)
    return Tuple(sum(M .* weight .* dres^2, dims=(2, 3)) for M in maps)
end


"""
    output_full_spectrum(out, knms_total, nmk, σ_range, N_σ, segments, is_seg, p, b, c, ecc, S_mass, sma)

Heating of the "full" (plotting) spectrum (S6): every frequency forced with the s = 1 Hansen coefficient. Writes the
netCDF file and returns the run_tides values.
"""
function output_full_spectrum(out, knms_total, nmk, σ_range, N_σ, segments, is_seg, p, b, c, ecc, S_mass, sma)
    R, dv = b.R, b.dv
    imag_kn = .-imag.(knms_total)
    n, m, _ = nmk[1]
    _, X = Hansen.get_hansen(ecc, n, m, 1, 1)
    U = potential_amplitude(n, m, 1, X[1], R, S_mass, sma)   # every frequency forced as mode s = 1
    prefactor = Float64.((2*n + 1) * R / (8π*G) .* σ_range)
    U2 = Float64.(abs2.(U))

    P_T_1_blk = prefactor .* imag_kn .* U2               # bulk heating per frequency [W]
    P_T_1_prf = zeros(Float64, N_σ, length(p.r)-1)       # heating profile per frequency [W m^-3]
    maps = (out.mμ .* U2, out.mκ .* U2, out.ml .* U2, out.mf .* U2, out.md .* U2)
    for iss in 1:N_σ
        P_T_1_prf[iss, :] = Float64.(out.prf[iss, :] .* U2)
        ratio = P_T_1_blk[iss] / sum(dv .* P_T_1_prf[iss, :])
        @debug("Freq Index: %d | Freq: %.6f | Ratio: %.6f\n", iss, σ_range[iss], ratio)
    end

    P_T_blk = Float64(sum(P_T_1_blk))
    P_T_prf = Float64.([sum(P_T_1_prf[:,j]) for j in 1:size(P_T_1_prf,2)])
    P_T_prf_blk = Float64(sum(dv .* P_T_prf))
    check_tidal_power(P_T_blk, P_T_prf_blk, c.enforce_ec, P_T_prf, dv; gas = get(c, :gas, nothing) !== nothing)

    # angle-integrated channels unless the maps are stored (one-cell maps hold integrated values already)
    (c.store_3D || size(maps[1], 2) == 1) || (maps = integrate_maps(maps...))
    maps = Float32.(maps[1]), Float32.(maps[2]), Float32.(maps[3]), Float32.(maps[4]), Float32.(maps[5])

    datafile_path = joinpath(c.outpath, @sprintf("%.0f_obliqua.nc", c.time))
    data_to_nc(nmk, is_seg, segments, knms_total, out.kT, out.kL, σ_range, P_T_blk, P_T_prf_blk, P_T_1_prf,
               Float64.(p.r), maps..., datafile_path)

    @info("Expected bulk heating: $P_T_blk")
    @info("Obtained bulk heating: $P_T_prf_blk")
    P_T_prf ./= p.ρ   # W/kg
    return Float64.(P_T_prf), Float64.(P_T_blk), nmk, Float64.(σ_range), ComplexF64.(knms_total)
end


"""
    output_spectrum(out, knms_total, nmk, σ_range, X_hansen, N_σ, segments, is_seg, p, b, c, S_mass, sma)

Heating of the adaptive or legacy spectrum (S6): the forcing amplitude of each mode (n, m, s) from its Hansen
coefficient, the power (2n+1) R σ / (8πG) Im k |U|^2 per mode, the heating profile and maps scaled by |U|^2. Writes
the netCDF file and returns the run_tides values.
"""
function output_spectrum(out, knms_total, nmk, σ_range, X_hansen, N_σ, segments, is_seg, p, b, c, S_mass, sma)
    R, dv = b.R, b.dv
    imag_kn = .-imag.(knms_total)
    nlay = p.N_layers
    nlat, nlon = size(out.mμ, 2), size(out.mμ, 3)   # angular grid of the maps (one cell without maps)
    U_nms_e = zeros(Float64, N_σ)
    P_T_s_blk = zeros(Float64, N_σ)                       # power per mode [W]
    P_T_s_prf = zeros(Float64, N_σ, nlay)                 # heating profile per mode [W m^-3]
    P_T_s_glb_μ = zeros(Float64, N_σ, nlat, nlon, nlay)
    P_T_s_glb_κ = zeros(Float64, N_σ, nlat, nlon, nlay)
    P_T_s_glb_l = zeros(Float64, N_σ, nlat, nlon, nlay)
    P_T_s_glb_f = zeros(Float64, N_σ, nlat, nlon, nlay)
    P_T_s_glb_d = zeros(Float64, N_σ, nlat, nlon, nlay)

    for iss in 1:N_σ
        n_i, m_i, s_i = nmk[iss]
        σ = σ_range[iss]
        iszero(σ) && continue   # no heating at zero frequency

        # potential amplitude of the mode (symmetry factors in mode_weight) and its tidal power
        U_nms_e[iss] = potential_amplitude(n_i, m_i, s_i, X_hansen[iss], R, S_mass, sma)
        U2 = abs2(U_nms_e[iss])
        P_T_s_blk[iss] = mode_power(n_i, σ, imag_kn[iss], U2, R)

        @views begin
            P_T_s_prf[iss, :] .= out.prf[iss, :] .* U2
            P_T_s_glb_μ[iss, :, :, :] .= out.mμ[iss, :, :, :] .* U2
            P_T_s_glb_κ[iss, :, :, :] .= out.mκ[iss, :, :, :] .* U2
            P_T_s_glb_l[iss, :, :, :] .= out.ml[iss, :, :, :] .* U2
            P_T_s_glb_f[iss, :, :, :] .= out.mf[iss, :, :, :] .* U2
            P_T_s_glb_d[iss, :, :, :] .= out.md[iss, :, :, :] .* U2
        end
        ratio = P_T_s_blk[iss] / sum(P_T_s_prf[iss, :] .* dv)
        @debug "Forcing Frequency: $σ, Global heating ratio (blk/prf): $ratio"
    end

    P_T_blk = sum(P_T_s_blk)                                      # total power [W]
    P_T_prf = [sum(P_T_s_prf[:,j]) for j in 1:size(P_T_s_prf,2)]  # heating profile [W m^-3]
    P_T_prf_blk = Float64.(sum(P_T_prf .* dv))
    check_tidal_power(P_T_blk, P_T_prf_blk, c.enforce_ec, P_T_prf, dv; gas = get(c, :gas, nothing) !== nothing)

    maps = (P_T_s_glb_μ, P_T_s_glb_κ, P_T_s_glb_l, P_T_s_glb_f, P_T_s_glb_d)
    # angle-integrated channels unless the maps are stored (one-cell maps hold integrated values already)
    (c.store_3D || nlat == 1) || (maps = integrate_maps(maps...))
    maps = Float32.(maps[1]), Float32.(maps[2]), Float32.(maps[3]), Float32.(maps[4]), Float32.(maps[5])

    datafile_path = joinpath(c.outpath, @sprintf("%.0f_obliqua.nc", c.time))
    data_to_nc(nmk, is_seg, segments, knms_total, out.kT, out.kL, σ_range, P_T_blk, P_T_prf_blk, P_T_s_prf,
               Float64.(p.r), maps..., datafile_path)

    @info("Expected bulk heating: $P_T_blk")
    @info("Obtained bulk heating: $P_T_prf_blk")
    P_T_prf ./= p.ρ   # W/kg
    return Float64.(P_T_prf), Float64(P_T_blk), nmk, Float64.(σ_range), ComplexF64.(knms_total)
end


"""
    data_to_nc(nmk, is_seg, segments, knms_T, knms_L, σ_range, P_T_s_prf, P_T_prf, P_T_blk, P_T_prf_blk, radius, P_T_s_glb_μ, P_T_s_glb_κ, P_T_s_glb_l, datafile_path)

Write model results to a NetCDF file.

# Arguments
- `nmk::Vector{Tuple{Int,Int,Int}}`         : Array of (n,m,k) tuples for each segment.
- `is_seg::Array{Tuple{Int,Int},1}`         : Array of (il,it) tuples indicating segment indices.
- `segments::Array{String,1}`               : Array of segment labels.
- `knms_total::Array{ComplexF64,1}`         : Total kn Lovenumbers for each (n,m,k).
- `knms_T::Matrix{ComplexF64}`              : Tidal kn Lovenumbers for each (n,m,k) and segment.
- `knms_L::Matrix{ComplexF64}`              : Load kn Lovenumbers for each (n,m,k) and segment.
- `σ_range::Array{Float64,1}`               : Array of forcing frequencies.
- `P_T_blk::Float64`                        : Tidal heating (bulk).
- `P_T_prf_blk::Float64`                    : Tidal heating (bulk from profile).
- `P_T_s_prf::Matrix{Float64}`              : Tidal heating profile for each (n,m,k) and spatial location.
- `radius::Vector{Float64}`                 : Radial grid points.
- `P_T_s_glb_μ::Array{Float64,4}`           : Shear tidal heating map for each (n,m,k) and spatial location.
- `P_T_s_glb_κ::Array{Float64,4}`           : Bulk tidal heating map for each (n,m,k) and spatial location.
- `P_T_s_glb_l::Array{Float64,4}`           : Darcy tidal heating map for each (n,m,k) and spatial location.
- `P_T_s_glb_f::Array{Float64,4}`           : Friction tidal heating map for each (n,m,k) and spatial location.
- `P_T_s_glb_d::Array{Float64,4}`           : Drag tidal heating map for each (n,m,k) and spatial location.
- `datafile_path::String`                   : Path to the output NetCDF file.
"""
function data_to_nc(nmk::Vector{Tuple{Int,Int,Int}}, 
                    is_seg::Array{Tuple{Int,Int},1}, 
                    segments::Array{String,1},  
                    knms_total::Array{ComplexF64,1},
                    knms_T::Matrix{ComplexF64}, 
                    knms_L::Matrix{ComplexF64}, 
                    σ_range::Array{Float64,1}, 
                    P_T_blk::Float64, 
                    P_T_prf_blk::Float64, 
                    P_T_s_prf::Matrix{Float64},
                    radius::Vector{Float64},
                    P_T_s_glb_μ::Array{Float32,4},
                    P_T_s_glb_κ::Array{Float32,4},
                    P_T_s_glb_l::Array{Float32,4},
                    P_T_s_glb_f::Array{Float32,4},
                    P_T_s_glb_d::Array{Float32,4},
                    datafile_path::String
                   )
    
    # helper function to convert Complex arrays to Float64 arrays with an extra dimension
    function pack_complex(A::AbstractArray{Complex{T}}) where T
        # Creates an array with an extra trailing dimension of size 2
        return cat(real.(A), imag.(A), dims=ndims(A)+1)
    end

    @info "Writing results to $datafile_path"

    n_vals = [t[1] for t in nmk]
    m_vals = [t[2] for t in nmk]
    k_vals = [t[3] for t in nmk]

    il_vals = [t[1] for t in is_seg]
    it_vals = [t[2] for t in is_seg]

    NCDataset(datafile_path, "c") do ds
        
        # DEFINE DIMENSIONS
        defDim(ds, "nmk",      length(nmk))
        defDim(ds, "segments", length(segments))
        defDim(ds, "r",        length(radius))
        defDim(ds, "z",        length(P_T_s_glb_μ[1, 1, 1, :]))
        defDim(ds, "lon",      length(P_T_s_glb_μ[1, 1, :, 1]))
        defDim(ds, "lat",      length(P_T_s_glb_μ[1, :, 1, 1]))
        defDim(ds, "complex",  2)

        # PART 1
        defVar(ds, "n", n_vals, ("nmk",))
        defVar(ds, "m", m_vals, ("nmk",))
        defVar(ds, "k", k_vals, ("nmk",))

        defVar(ds, "il", il_vals, ("segments",))
        defVar(ds, "it", it_vals, ("segments",))
        
        defVar(ds, "segment_lbl", segments, ("segments",))
        
        # data grids, packed into ("nmk", "segments", "complex")
        defVar(ds, "knms_T", pack_complex(knms_T), ("nmk", "segments", "complex"))
        defVar(ds, "knms_L", pack_complex(knms_L), ("nmk", "segments", "complex"))
        
        defVar(ds, "sigma_range", σ_range, ("nmk",))
        defVar(ds, "knms_total", pack_complex(knms_total), ("nmk", "complex"))

        defVar(ds, "P_T_blk",     P_T_blk,     ()) 
        defVar(ds, "P_T_prf_blk", P_T_prf_blk, ()) 

        defVar(ds, "radius", radius, ("r",))
        defVar(ds, "P_T_s_prf", P_T_s_prf, ("nmk", "z"))
        # angular coordinates [deg] of the heating maps (colatitude 0:res:180,
        # longitude 0:res:<360); a single 0.0 when the maps were angle-integrated
        # (store_3D = false)
        nlat = size(P_T_s_glb_μ, 2)
        nlon = size(P_T_s_glb_μ, 3)
        lat_coord = nlat == 1 ? [0.0] : Float64.(collect(0:res:180))[1:nlat]
        lon_coord = nlon == 1 ? [0.0] : Float64.(collect(0:res:360-0.001))[1:nlon]
        defVar(ds, "lon", lon_coord, ("lon",), attrib = ["units" => "degree"])
        defVar(ds, "lat", lat_coord, ("lat",), attrib = ["units" => "degree", "long_name" => "colatitude"])
        defVar(ds, "P_T_s_glb_μ", P_T_s_glb_μ, ("nmk", "lat", "lon", "z"))
        defVar(ds, "P_T_s_glb_κ", P_T_s_glb_κ, ("nmk", "lat", "lon", "z"))
        defVar(ds, "P_T_s_glb_l", P_T_s_glb_l, ("nmk", "lat", "lon", "z"))
        defVar(ds, "P_T_s_glb_f", P_T_s_glb_f, ("nmk", "lat", "lon", "z"))
        defVar(ds, "P_T_s_glb_d", P_T_s_glb_d, ("nmk", "lat", "lon", "z"))

        ds.attrib["title"] = "Obliqua Model Run Data"
    end
end
