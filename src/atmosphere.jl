# The gas piece of run_tides (included in module Obliqua): the `atmosphere` argument checked against the settings of
# `orbit.obliqua.veitchii.gas` and turned into the step that puts the gas on top of every Veitchii column.


# a per-level array or a scalar of the atmosphere argument
function atmosphere_values(atm::AbstractDict, key::String, n::Int; scalar::Bool = false)
    haskey(atm, key) || throw(ArgumentError("run_tides: atmosphere[\"$key\"] is missing"))
    v = atm[key]
    scalar && v isa Real && return Float64(v)
    v isa AbstractVector && length(v) == n && all(x -> x isa Real, v) ||
        throw(ArgumentError("run_tides: atmosphere[\"$key\"] needs one real value per level" *
                            "$(scalar ? " or one" : "") ($n levels)"))
    return Float64.(v)
end


"""
    gas_setup(atm, g, b) -> Union{Nothing,Function}

The step `fs -> with_gas(fs, gp; ...)` that puts the atmosphere `atm` on top of a Veitchii column, with the settings
`g` of `gas_config` and the planet structure `b` (radius `b.R` [m], enclosed mass `b.M_enc` [kg]); `nothing` when the
gas is off and no atmosphere is given. `atm` holds per level, from the ground up:

- "p" [Pa], decreasing, and "T" [K];
- "Rs" [J kg^-1 K^-1], the specific gas constant, and "gamma", the first adiabatic exponent Γ1 (per level or one);
- "cooling" [s^-1], the Newtonian cooling rate, only with `cooling = "input"` (it then replaces the constant rate).

An atmosphere with the gas off, or the gas on without an atmosphere, is an error.
"""
function gas_setup(atm, g, b)
    g === nothing && atm === nothing && return nothing
    g === nothing && throw(ArgumentError("run_tides: an `atmosphere` is given but `$SEC_GA.enabled` is false"))
    atm === nothing && throw(ArgumentError("run_tides: `$SEC_GA.enabled` needs the `atmosphere` argument"))
    atm isa AbstractDict || throw(ArgumentError("run_tides: `atmosphere` must be a dictionary, got $(typeof(atm))"))
    haskey(atm, "p") || throw(ArgumentError("run_tides: atmosphere[\"p\"] is missing"))
    n = length(atm["p"])
    p, T = atmosphere_values(atm, "p", n), atmosphere_values(atm, "T", n)
    Rs, Γ1 = atmosphere_values(atm, "Rs", n; scalar = true), atmosphere_values(atm, "gamma", n; scalar = true)
    gp = Veitchii.gas_profile(p, T; Rs = Rs, Γ1 = Γ1, R = Float64(b.R), GM = G * Float64(b.M_enc[end]))
    σ_C = if g.cooling === :input
        c = atmosphere_values(atm, "cooling", n)
        all(>=(0), c) || throw(ArgumentError("run_tides: atmosphere[\"cooling\"] must be >= 0 (a passive gas)"))
        f = Veitchii.Pchip(gp.x, c)      # monotone: stays >= 0 between the levels
        x -> f(x)
    else
        g.cooling
    end
    x_top = g.x_top === :profile ? gp.x[end] : g.x_top
    return fs -> Veitchii.with_gas(fs, gp; σ_C = σ_C, σ_R = g.drag, σ_Rr = g.drag_radial, law = g.law, x_top = x_top,
                                   per_H = g.per_H)
end
