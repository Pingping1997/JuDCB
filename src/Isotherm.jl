module Isotherm
export Toth_parameter, Toth_I!, Toth!
export Extended_Langmuir_parameter, Extended_Langmuir_I!, Extended_Langmuir!
export Extended_dual_site_Langmuir_parameter, Extended_dual_site_Langmuir_I!, Extended_dual_site_Langmuir!
export Extended_Sips_parameter, Extended_Sips_I!, Extended_Sips!
export Extended_Langmuir_1_parameter, Extended_Langmuir_1_I!, Extended_Langmuir_1!
export SShape_parameter, SShape_I!, SShape!

using UnPack
using XLSX

const R = 8.31446261815324

mutable struct Toth_parameter
    N_comp :: Int64
    Comp_name :: Vector{String}
    q_m₀ :: Vector
    K_T₀ :: Vector
    m_T₀ :: Vector
    α :: Vector
    η :: Vector
    ∆H :: Vector
    T₀ :: Float64
end

function Toth_I!()
    # @unpack N_comp, Comp_name, K_T₀, q_m₀, m_T₀, α, η, ∆H, T₀ = Toth_p
    xls_path = joinpath(@__DIR__, "..", "input", "Isotherm parameter I.xlsx")
    xf = XLSX.readxlsx(xls_path)
    sheet = xf["Toth"]
    N_comp::Int64 = 0;
    N_comp = Int64(sheet[2,1])
    Comp_name = Vector{String}(undef,N_comp);
    T₀ = 0.0; 
    q_m₀ = zeros(N_comp); K_T₀ = zeros(N_comp); m_T₀ = zeros(N_comp);
    α = zeros(N_comp); η = zeros(N_comp); ∆H = zeros(N_comp); 

   
    T₀ = sheet[6,2]

    for i in 1 : N_comp
        Comp_name[i] = sheet[8,i+1]
        q_m₀[i] = sheet[10,i+1]
        K_T₀[i] = sheet[11,i+1]
        m_T₀[i] = sheet[12,i+1]
        α[i] = sheet[13,i+1]
        η[i] = sheet[14,i+1]
        ∆H[i] = sheet[15,i+1]
    end
    Iso_p = Toth_parameter(N_comp, Comp_name, q_m₀, K_T₀, m_T₀, α, η, ∆H, T₀)
    return Iso_p
end

function Toth!(pr, T, q⃰, Toth_p::Toth_parameter)
    @unpack N_comp, Comp_name, q_m₀, K_T₀,  m_T₀, α, η, ∆H, T₀ = Toth_p
    K_T = zeros(N_comp); m_T = zeros(N_comp);q_m = zeros(N_comp)
    for i in 1 : N_comp

        K_T[i] = K_T₀[i] * exp(-∆H[i]/R/T₀ * (T₀-T)/T)
        q_m[i] = q_m₀[i] * exp(η[i] * (T₀-T)/T)
        m_T[i] = m_T₀[i] + α[i] * (T₀-T)/T

    end

    # ΣKp = 0.0

    # for i in 1 : N_comp
    #     ΣKp = ΣKp + (K_T[i] * p[i])^m_T[i]
        
    # end

    for i in 1 : N_comp

        # q⃰[i] = q_m[i] * K_T[i] * p[i] / (1 + ΣKp)^(1/m_T[i])
        q⃰[i] = q_m[i] * K_T[i] * pr[i] / (1 + (K_T[i] * pr[i])^m_T[i])^(1/m_T[i])

    end

end

mutable struct Extended_Langmuir_parameter
    N_comp :: Int64                           # Component Number 
    Comp_name :: Vector{String}             # Component name
    a₁ :: Vector                            # Isotherm parameter
    a₂ :: Vector                            # Isotherm parameter
    b₀ :: Vector                            # Isotherm parameter
    b₁ :: Vector                            # Isotherm parameter
    ∆H :: Vector                            # Isotherm parameter
end

function Extended_Langmuir_I!()
    xls_path = joinpath(@__DIR__, "..", "input", "Isotherm parameter I.xlsx")
    xf = XLSX.readxlsx(xls_path) # read excel
    sheet = xf["Extended_Langmuir"]             # related sheet name
    # Initialization the parameters || Correlation data and parameters
    N_comp::Int64 = 0;                       
    N_comp = Int64(sheet[2,1])
    Comp_name = Vector{String}(undef, N_comp);
    a₁ = zeros(N_comp); a₂ = zeros(N_comp);
    b₀ = zeros(N_comp); b₁ = zeros(N_comp);
    ∆H = zeros(N_comp);
    for i in 1 : N_comp
        Comp_name[i] = sheet[8,i+1]
        a₁[i] = sheet[10, i+1]
        a₂[i] = sheet[11, i+1]
        b₀[i] = sheet[12, i+1]
        b₁[i] = sheet[13, i+1]
        ∆H[i] = sheet[14, i+1]
    end
    # Output
    Iso_p = Extended_Langmuir_parameter(N_comp, Comp_name, a₁, a₂, b₀, b₁, ∆H)
    return Iso_p
end

function Extended_Langmuir!(pr, T, q⃰, Extended_Langmuir_p::Extended_Langmuir_parameter)
    @unpack N_comp, Comp_name, a₁, a₂, b₀, b₁, ∆H = Extended_Langmuir_p

    qˢ = zeros(N_comp); b = zeros(N_comp); Σbp = 0.0;
    for i in 1 : N_comp

        qˢ[i] = a₁[i] + a₂[i] / T
        b[i] = b₀[i] * exp(b₁[i] / T)

    end

    for i in 1 : N_comp
        Σbp = Σbp + b[i] * pr[i]
    end

    for i in 1 : N_comp

        q⃰[i] = qˢ[i] * b[i] * pr[i] / (1 + Σbp)

    end
end

mutable struct Extended_dual_site_Langmuir_parameter
    N_comp :: Int64                           # Component Number 
    Comp_name :: Vector{String}         # Component name
    b₀ :: Vector        # Isotherm parameter
    d₀ :: Vector        # Isotherm parameter
    ∆U_b :: Vector      # Isotherm parameter
    ∆U_d :: Vector      # Isotherm parameter
    q_b :: Vector       # Isotherm parameter
    q_d :: Vector       # Isotherm parameter
end

function Extended_dual_site_Langmuir_I!()
    xls_path = joinpath(@__DIR__, "..", "input", "Isotherm parameter I.xlsx")
    xf = XLSX.readxlsx(xls_path)
    sheet = xf["Extended_dual_site_Langmuir"]
    # Initialization the parameters || Correlation data and parameters
    N_comp::Int64 = 0;                       
    N_comp = Int64(sheet[2,1])
    Comp_name = Vector{String}(undef, N_comp);
    b₀ = zeros(N_comp); d₀ = zeros(N_comp);
    ∆H_b = zeros(N_comp); ∆H_d = zeros(N_comp);
    q_b = zeros(N_comp); q_d = zeros(N_comp);
    for i in 1 : N_comp
        Comp_name[i] = sheet[8,i+1]
        b₀[i] = sheet[10,i+1]
        d₀[i] = sheet[11,i+1]
        ∆U_b[i] = sheet[12,i+1]
        ∆U_d[i] = sheet[13,i+1]
        q_b[i] = sheet[14,i+1]
        q_d[i] = sheet[15,i+1]
    end
    # Output
    Iso_p = Extended_dual_site_Langmuir_parameter(N_comp, Comp_name, b₀, d₀, ∆U_b, ∆U_d, q_b, q_d)
    return Iso_p
end

function Extended_dual_site_Langmuir!(pr, T, q⃰, Extended_dual_site_Langmuir_p::Extended_dual_site_Langmuir_parameter)
    @unpack N_comp, Comp_name, b₀, d₀, ∆U_b, ∆U_d, q_b, q_d = Extended_dual_site_Langmuir_p

    b = zeros(N_comp); d = zeros(N_comp); 
    Σbp = 0.0; Σdp = 0.0

    for i in 1 : N_comp
        b[i] = b₀[i] * exp(-∆U_b[i] / R / T)
        d[i] = d₀[i] * exp(-∆U_d[i] / R / T)
    end

    for i in 1 : N_comp
        Σbp = Σbp + b[i] * pr[i]
        Σdp = Σdp + d[i] * pr[i]
    end

    for i in 1 : N_comp
        q⃰[i] = q_b[i] * b[i] * pr[i] /(1 + Σbp) + q_d[i]*d[i]*pr[i]/(1+Σdp)
    end

end

mutable struct Extended_Sips_parameter
    N_comp :: Int64                           # Component Number 
    Comp_name :: Vector{String}             # Component name
    q₀ :: Vector                            # Isotherm parameter    
    ∆U_q :: Vector                              # Isotherm parameter  
    b₀ :: Vector                               # Isotherm parameter 
    ∆U_b :: Vector                              # Isotherm parameter  
    s₁ :: Vector                                # Isotherm parameter
    s₂ :: Vector                                # Isotherm parameter
    s₀ :: Vector                                # Isotherm parameter
    T₀ :: Vector                                # Isotherm parameter
end

function Extended_Sips_I!()
    xls_path = joinpath(@__DIR__, "..", "input", "Isotherm parameter I.xlsx")
    xf = XLSX.readxlsx(xls_path)
    sheet = xf["Extended_Sips"]
    # Initialization the parameters || Correlation data and parameters
    N_comp::Int64 = 0;                       
    N_comp = Int64(sheet[2,1])
    Comp_name = Vector{String}(undef, N_comp);
    q₀ = zeros(N_comp); ∆U_q = zeros(N_comp);
    b₀ = zeros(N_comp); ∆U_b = zeros(N_comp);
    s₁ = zeros(N_comp); s₂ = zeros(N_comp); s₀ = zeros(N_comp);
    T₀ = zeros(N_comp);
    for i in 1 : N_comp
        Comp_name[i] = sheet[8,i+1]
        q₀[i] = sheet[10,i+1]                             
        ∆U_q[i] = sheet[11,i+1]                            
        b₀[i] = sheet[12,i+1]                            
        ∆U_b[i] = sheet[13,i+1]  
        s₁[i] = sheet[14,i+1]              
        s₂[i] = sheet[15,i+1]                        
        s₀[i] = sheet[16,i+1]                      
        T₀[i] = sheet[17,i+1]
    end
    # Output
    Iso_p = Extended_Sips_parameter(N_comp, Comp_name, q₀, ∆U_q, b₀, ∆U_b, s₁, s₂, s₀, T₀)

    return Iso_p
end

function Extended_Sips!(pr, T, q⃰, Extended_Sips_p::Extended_Sips_parameter)
    @unpack N_comp, Comp_name, q₀, ∆U_q, b₀, ∆U_b, s₁, s₂, s₀, T₀ = Extended_Sips_Langmuir_p

    q_sat = zeros(N_comp); b = zeros(N_comp); s = zeros(N_comp);
    Σbps = 0.0;

    for i in 1 : N_comp
        q_sat[i] = q₀[i] * exp(-∆U_q[i]/R/T)
        b[i] = b₀[i] * exp(-∆U_b[i]/R/T)
        s[i] = s₁[i] * atan(s₂[i]*(T-T₀[i])) + s₀[i]
    end

    for i in 1 : N_comp
        Σbps = Σbps + (b[i] * pr[i])^(s[i])
    end

    for i in 1 : N_comp
        q⃰[i] = q_sat[i] * (b[i]*pr[i])^s[i] / (1 + Σbps)
    end


end


mutable struct Extended_Langmuir_1_parameter
    N_comp :: Int64                           # Component Number 
    Comp_name :: Vector{String}             # Component name
    a₁ :: Vector                            # Isotherm parameter
    a₂ :: Vector                            # Isotherm parameter
    b₀ :: Vector                            # Isotherm parameter
    b₁ :: Vector                            # Isotherm parameter
    ∆H :: Vector                            # Isotherm parameter
end


function Extended_Langmuir_1_I!()
    xls_path = joinpath(@__DIR__, "..", "input", "Isotherm parameter I.xlsx")
    xf = XLSX.readxlsx(xls_path) # read excel
    sheet = xf["Extended_Langmuir_1"]   # related sheet name
    # Initialization the parameters || Correlation data and parameters
    N_comp::Int64 = 0;  
    N_comp = Int64(sheet[2,1])
    Comp_name = Vector{String}(undef, N_comp);
    a₁ = zeros(N_comp); a₂ = zeros(N_comp);
    b₀ = zeros(N_comp); b₁ = zeros(N_comp);
    ∆H = zeros(N_comp);
    for i in 1 : N_comp
        Comp_name[i] = sheet[8,i+1]
        a₁[i] = sheet[10, i+1]
        a₂[i] = sheet[11, i+1]
        b₀[i] = sheet[12, i+1]
        b₁[i] = sheet[13, i+1]
        ∆H[i] = sheet[14, i+1]
    end
    # Output
    Iso_p = Extended_Langmuir_1_parameter(N_comp, Comp_name, a₁, a₂, b₀, b₁, ∆H)
    return Iso_p
end 

function Extended_Langmuir_1!(pr, T, q⃰, Extended_Langmuir_1_p::Extended_Langmuir_1_parameter)
    @unpack N_comp, Comp_name, a₁, a₂, b₀, b₁, ∆H = Extended_Langmuir_1_p

    qˢ = zeros(N_comp); b = zeros(N_comp); Σbp = 0.0;
    for i in 1 : N_comp

        qˢ[i] = a₁[i] * exp( -a₂[i] / T)
        b[i] = b₀[i] * exp(-b₁[i] / T)

    end

    for i in 1 : N_comp
        Σbp = Σbp + b[i] * pr[i]
    end

    for i in 1 : N_comp

        q⃰[i] = qˢ[i] * b[i] * pr[i] / (1 + Σbp)

    end
end

mutable struct SShape_parameter
    N_comp :: Int
    Comp_name :: Vector{String}
    q₀ :: Vector
    α :: Vector
    m :: Vector
    # Q_sat0 = Q_sat0_a + Q_sat0_b * T if const set Q_sat_b to 0
    Q_sat0_a :: Vector
    Q_sat0_b :: Vector
    h_evap :: Vector
    p_sat :: Vector
end

function SShape_I!()
    xls_path = joinpath(@__DIR__, "..", "input", "Isotherm parameter I.xlsx")
    xf = XLSX.readxlsx(xls_path)
    sheet = xf["SShape"]
    N_comp::Int64 = 0;
    N_comp = Int64(sheet[2,1])
    Comp_name = Vector{String}(undef,N_comp);
    Comp_name = Vector{String}(undef, N_comp);
    q₀        = Vector{Float64}(undef, N_comp);
    Q_sat0_a  = Vector{Float64}(undef, N_comp);
    Q_sat0_b  = Vector{Float64}(undef, N_comp);
    α         = Vector{Float64}(undef, N_comp);
    m         = Vector{Float64}(undef, N_comp);
    h_evap    = Vector{Float64}(undef, N_comp);
    p_sat     = Vector{Float64}(undef, N_comp);

    for i in 1 : N_comp 
        Comp_name[i] = String(sheet[8,  i+1])
        q₀[i]        = Float64(sheet[10, i+1])
        Q_sat0_a[i]  = Float64(sheet[11, i+1])
        Q_sat0_b[i]  = Float64(sheet[12, i+1])
        α[i]         = Float64(sheet[13, i+1])
        m[i]         = Float64(sheet[14, i+1])
        h_evap[i]    = Float64(sheet[15, i+1])
        p_sat[i]     = Float64(sheet[16, i+1])
    end
    Iso_p = SShape_parameter(N_comp, Comp_name, q₀, α, m, Q_sat0_a, Q_sat0_b, h_evap, p_sat)
    return Iso_p
end

function SShape!(pr, T, q⃰, SShape_p::SShape_parameter)
    @unpack N_comp, Comp_name, q₀, α, m, Q_sat0_a, Q_sat0_b, h_evap, p_sat = SShape_p
    
    Mw = 0.018015   #kg/mol
    Rw = R/Mw/1000  # kJ/(kg.K) 

    Q_sat = zeros(N_comp); K = zeros(N_comp);RH = zeros(N_comp);

    for i in 1 : N_comp
        Q_sat[i] = Q_sat0_a[i] + Q_sat0_b[i] * T
        K[i] = α[i]* exp(m[i]*(Q_sat[i] - h_evap[i])/Rw/T)
        RH[i] = p_sat[i]>0 ? clamp(pr[i] / p_sat[i], 0.0, 1.0-1e-12) : 0.0

        q⃰[i] = q₀[i]* K[i]* RH[i]^m[i]/ (1+(K[i]-1)*RH[i]^m[i])
    end
end





end

