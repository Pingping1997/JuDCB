module ThermoMSA

export AdsorbentParams, State, default_params,
       q_CO2, q_H2O, working_loads,
       preheat_work, humidification_work,
       wideal_MSA6, wideal_TSA4, wideal_MSA4_basic,
       eta_W, eta_ads,
       sweep_TH_RH

# Types and parameters
"""
Adsorbent & isotherm parameters.

Fill the TODOs with the paper's Table values.
Units:
- Temperatures in K
- q in mol/kg
- cp in J/(kg·K) for adsorbent, J/(mol·K) for gases
"""

Base.@kwdef struct AdsorbentParams
        # isotherm surrogate params (from the paper)
    A1::Float64     # CO₂ parameter
    A2::Float64     # CO₂ parameter
    B1::Float64     # CO₂ parameter
    B2::Float64     # CO₂ parameter
    C1::Float64     # H₂O parameter exponent

    q0_CO2::Float64 # CO₂ capacity scale [mol/kg]
    q0_H2O::Float64 # H₂O capacity scale [mol/kg]

    T0::Float64     # reference T [K]
    Tmax_CO2::Float64 # CO₂ cutoff T [K]
    Tmax_H2O::Float64 # H₂O cutoff T [K]

    cp_adsorbent::Float64 # [J/(kg·K)]
    m_adsorbent::Float64  # [kg adsorbent basis]

    qmax_CO2::Float64     # saturation capacity used in η_ads [mol/kg]

    # gas heat capacities (can make T-dependent if you wish)
    CpCO2::Float64 # [J/(mol·K)]
    CpH2O::Float64 # [J/(mol·K)]
end

function default_params()
    return AdsorbentParams(
        # TODO: paste from the paper:
        A1 = -8.43e-3,
        A2 = 1.72,
        B1 = 2.50,
        B2 = -4.80,
        C1 = 1.50,

        q0_CO2 = 1.00,     
        q0_H2O = 13.00,   

        T0 = 298.15,
        Tmax_CO2 = 353.15, 
        Tmax_H2O = 318.15, 

        cp_adsorbent = 1250.0, # J/(kg·K)
        m_adsorbent  = 1.0,    # model on 1 kg adsorbent basis

        qmax_CO2 = 2.0,        # TODO

        # Simple constants; for closer match, use T-dependent polynomials or REFPROP
        CpCO2 = 37.0,  # ~ J/(mol·K) near 300K
        CpH2O = 34.0   # ~ J/(mol·K) near 300K (vapor)
    )
end

# ========== Physical helpers ==========
const R = 8.31446261815324  # J/(mol·K)

"""
Saturation vapor pressure of water [kPa] via Tetens-like fit.
Inputs/Outputs:
- T in K
- returns kPa
Feel free to swap for Antoine/Wagner for better fidelity.
"""
function psat_kPa(T::Real)
    # Convert to °C for this simple correlation
    Tc = T - 273.15
    return 0.61078 * exp(17.2694 * Tc / (Tc + 237.3)) * 1.0 # kPa
end

function pw_kPa(T::Real, RH::Real)
    return RH * psat_kPa(T)
end

# ========== Isotherm surrogates (paper's fitted forms) ==========
"""
q_CO2(T, RH; p=AdsorbentParams)

Implements the paper's surrogate (Eq. 11):
q_CO2 = q0_CO2 * (1 - (T - T0)/(Tmax_CO2 - T0)) * (1 + α * RH^β)
where α = A1*T + A2, β = B1*(T/T0)^B2

Returns [mol/kg adsorbent]
"""
function q_CO2(T::Real, RH::Real, p::AdsorbentParams)
    α = p.A1 * T + p.A2
    β = p.B1 * (T / p.T0)^p.B2

    temp_fac = 1 - (T - p.T0)/(p.Tmax_CO2 - p.T0)
    temp_fac = max(temp_fac,0.0)
    return p.q0_CO2 * temp_fac * (1 + α * RH^β)
end

"""
q_H2O(T, RH; p=AdsorbentParams)

Implements the paper's surrogate (Eq. 12):
q_H2O = q0_H2O * RH^C1 * (1 - (T - T0)/(Tmax_H2O - T0))

Returns [mol/kg adsorbent]
"""
function q_H2O(T::Real, RH::Real, p::AdsorbentParams)
    temp_fac = 1 - (T - p.T0)/(p.Tmax_H2O - p.T0)
    temp_fac = max(temp_fac,0.0)
    return p.q0_H2O * RH^p.C1 * temp_fac
end
# ========== Thermodynamic states ==========
"""
State = (T, RH). All T in K, RH in 0..1.
We consider an adsorption (low T,RH) state 'L' and a desorption (high T,RH) state 'H'.
"""
struct State
    T::Float64
    RH::Float64
end

function working_loads(L::State, H::State, p::AdsorbentParams)
    qCO2_L = q_CO2(L.T, L.RH, p)
    qCO2_H = q_CO2(H.T, H.RH, p)
    ΔqCO2 = qCO2_L - qCO2_H

    qH2O_L = q_H2O(L.T, L.RH, p)
    qH2O_H = q_H2O(H.T, H.RH, p)
    
    return ΔqCO2, qCO2_L, qCO2_H, qH2O_L, qH2O_H
end

# ================Energy terms (ideal) ======================
"""
Preheating the bed + loaded gas from L→H.
q_CO2 at adsorption carries to preheat; H2O at desorption typically appears as heated vapor inventory.

Returns J per kg adsorbent (basis p.m_adsorbent).
"""
function preheat_work(L::State, H::State, p::AdsorbentParams)
    ΔT = H.T - L.T

    term = q_CO2(L.T, L.RH, p) * p.CpCO2 + q_H2O(H.T, H.RH, p) * p.CpH2O
    return (term + p.m_adsorbent * p.cp_adsorbent) * ΔT
end

"""
Humdification stage: isobaric, isosteric
W = n * R * TH * ln(pw_H/pw_L)
where n is the relevant molar amount (H2O inventory added/removed).
Returns J per kg adsorbent.
"""
function humidification_work(H::State, L::State, n::Real)
    pwH = pw_kPa(H.T, H.RH)
    pwL = pw_kPa(L.T, L.RH)
    return n * R * H.T * log(pwH / pwL)
end

# ========== Cycle definitions ==========
"""
Ideal work for the 6-step MSA cycle (adsorb, preheat, humidify, desorb, dehumidify, precool).
W_ideal = Preheat + Humidify + Dehumidify
(Precool negatives balance preheat ideally; we keep the canonical positive terms.)

Returns:
- Wideal [J/kg-adsorbent]
- ΔqCO2 [mol/kg-adsorbent]
- Thermodynamic state
"""
function wideal_MSA6(L::State, H::State, p::AdsorbentParams)
    # Working loads
    ΔqCO2, qCO2_L, qCO2_H, qH2O_L, qH2O_H = working_loads(L, H, p)

    # Preheat work
    W_preheat = preheat_work(L, H, p)

    # Humidification work (adding water vapor)
    W_humid = humidification_work(H, L, qH2O_H)

    # Dehumidification work (removing water vapor)
    W_dehumid = humidification_work(H, L, qH2O_L)

    # Total ideal work
    Wideal = W_preheat + W_humid + W_dehumid

    return Wideal, ΔqCO2, (qCO2_L=qCO2_L, qCO2_H=qCO2_H, qH2O_L=qH2O_L, qH2O_H=qH2O_H,
                           W_preheat=W_preheat, W_humid=W_humid, W_dehumid=W_dehumid)
end

"""
Ideal work for the 4-step TSA cycle (adsorb, preheat, desorb, precool)
W_ideal = Preheat
"""

function wideal_TSA4(L::State, H::State, p::AdsorbentParams)
    ΔqCO2, qCO2_L, qCO2_H, qH2O_L, qH2O_H = working_loads(L, H, p)

    # Only sensible heating of bed + loaded gas
    W_preheat = preheat_work(L, H, p)

    Wideal = W_preheat
    return Wideal, ΔqCO2, (qCO2_L=qCO2_L, qCO2_H=qCO2_H,
                           qH2O_L=qH2O_L, qH2O_H=qH2O_H,
                           W_preheat=W_preheat)
end

"""
Ideal work for the 4-step MSA cycle (adsorb, humidify, desorb, dehumidify)
W_ideal = Humidify + Dehumidify
"""
function wideal_MSA4_basic(L::State, H::State, p::AdsorbentParams)
    ΔqCO2, qCO2_L, qCO2_H, qH2O_L, qH2O_H = working_loads(L, H, p)

    # Only humidity swing work at TH:
    W_humid   = humidification_work(H, L, qH2O_H)
    W_dehumid = humidification_work(H, L, qH2O_L)

    Wideal = W_humid + W_dehumid
    return Wideal, ΔqCO2, (qCO2_L=qCO2_L, qCO2_H=qCO2_H,
                           qH2O_L=qH2O_L, qH2O_H=qH2O_H,
                           W_humid=W_humid,
                           W_dehumid=W_dehumid)
end

# ========== Efficiencies ==========
"""
Minimum separation work Wmin at temperature T for upgrading CO₂
from y_feed to y_prod (mole fractions), assuming binary (CO₂ vs 'others') ideal mixture.

Per mole of CO₂ product, a common expression is:
Wmin/CO2 = R*T * [ ln(y_prod/y_feed) + ((1 - y_prod)/y_prod) * ln((1 - y_prod)/(1 - y_feed)) ]

If you prefer per mole of feed or a multicomponent generalization, adapt here.

Returns J/mol-CO2(product).
"""
function Wmin_per_molCO2(T::Real; y_feed::Real=400e-6, y_prod::Real=0.95)
    @assert 0.0 < y_feed < 1.0
    @assert 0.0 < y_prod < 1.0
    term = log(y_prod / y_feed) + ((1 - y_prod) / y_prod) * log((1 - y_prod) / (1 - y_feed))
    return R * T * term
end

"""
Compute thermodynamic efficiency ηW and specific energy wideal
in a way consistent with the paper:

Eq. (7): wideal = Wideal / ΔqCO2  [J/mol CO2]
Eq. (8): ηW    = Wmin / Wideal    (same basis, here per kg adsorbent)

We implement this by:
- Wideal_J_per_kg: ideal cycle energy per kg adsorbent (J/kg)
- ΔqCO2_mol_per_kg: cyclic CO2 capacity (mol/kg)
- Wmin_per_molCO2: minimum separation work per mol CO2 (J/mol)
"""
function eta_W(
    Wideal_J_per_kg::Real,
    ΔqCO2_mol_per_kg::Real,
    T::Real;
    y_feed::Real = 400e-6,
    y_prod::Real = 0.95,
)
    @assert ΔqCO2_mol_per_kg > 0 "Non-positive CO2 working capacity."

    # Minimum separation work per mol CO2 (J/mol)
    Wmin_per_mol = Wmin_per_molCO2(T; y_feed=y_feed, y_prod=y_prod)

    # Put Wmin on the same per-kg basis as Wideal:
    Wmin_per_kg = Wmin_per_mol * ΔqCO2_mol_per_kg   # J/kg

    # Thermodynamic efficiency (Eq. 8)
    ηW = Wmin_per_kg / Wideal_J_per_kg

    # Ideal specific energy consumption (Eq. 7)
    wideal = Wideal_J_per_kg / ΔqCO2_mol_per_kg     # J/mol CO2

    return ηW, (Wmin_per_mol=Wmin_per_mol,
                Wmin_per_kg=Wmin_per_kg,
                wideal=wideal)
end

"""
Adsorbent efficiency:
η_ads = ΔqCO2 / qmax_CO2
"""
eta_ads(ΔqCO2::Real; p::AdsorbentParams) = ΔqCO2 / p.qmax_CO2

# ========== Convenience runner ==========
"""
Evaluate a chosen cycle over a grid of (T_H, RH_H) at fixed (T_L, RH_L).
Returns vectors and a NamedTuple of matrices for Wideal, ΔqCO2, η_W, η_ads.
"""
function sweep_TH_RH(
    TL::Real, RHL::Real,
    TH_vec::AbstractVector,
    RHH_vec::AbstractVector;
    p::AdsorbentParams = default_params(),
    cycle::Function    = wideal_MSA6,
    y_feed::Real       = 400e-6,
    y_prod::Real       = 0.95,
)
    # adsorption state (low T, RH)
    L = State(TL, RHL)

    # grid sizes
    nTH, nRH = length(TH_vec), length(RHH_vec)

    # allocate result matrices
    W      = zeros(nTH, nRH)   # Wideal [J/kg adsorbent]
    Δq_mat = zeros(nTH, nRH)   # Δq_CO₂ [mol/kg]
    ηW     = zeros(nTH, nRH)   # thermodynamic efficiency
    ηads   = zeros(nTH, nRH)   # adsorbent efficiency

    # sweep over desorption conditions
    for (i, TH) in enumerate(TH_vec)
        for (j, RHH) in enumerate(RHH_vec)
            H = State(TH, RHH)

            # call chosen cycle model: Wideal, ΔqCO2, details
            Wideal_ij, ΔqCO2_ij, _ = cycle(L, H, p)

            W[i, j]      = Wideal_ij
            Δq_mat[i, j] = ΔqCO2_ij

            if ΔqCO2_ij > 0
                ηW[i, j], _ = eta_W(Wideal_ij, ΔqCO2_ij, TH;
                                     y_feed = y_feed, y_prod = y_prod)
                ηads[i, j]   = eta_ads(ΔqCO2_ij; p = p)
            else
                ηW[i, j]   = 0.0
                ηads[i, j] = 0.0
            end
        end
    end

    return (
        TH    = collect(TH_vec),
        RHH   = collect(RHH_vec),
        fields = (
            Wideal = W,
            ΔqCO2  = Δq_mat,
            etaW   = ηW,
            etaAds = ηads,
        ),
    )
end

end # module