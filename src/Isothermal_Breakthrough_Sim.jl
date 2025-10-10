include("Isotherm.jl")

using .Isotherm
using CairoMakie
using XLSX
using DifferentialEquations
using Dates,Printf
import Base.Filesystem: mkpath

const R_universal = 8.31446261815324
Z = 1.0
R = Z * R_universal

############################ Input ################################

Iso_para = Toth_I!()
Iso_model! = Toth!


#################################################################


N_comp = Iso_para.N_comp
pr = zeros(N_comp); q⃰ = zeros(N_comp);
k = zeros(N_comp); D_ax = zeros(N_comp);
xf = XLSX.readxlsx("Julia Breakthrough Sim & Fit/input/Isothermal Input.xlsx")
sheet1 = xf["Kinetic"]
for i in 1 : N_comp
    k[i] = sheet1[4,i+1]
    D_ax[i] = sheet1[5,i+1]
end

sheet2 = xf["Gas Properties"]
μ::Float64 = sheet2[2,2]
M = zeros(N_comp)
for i in 1 : N_comp
    M[i] = sheet2[6,i+1]
end
sheet3 = xf["Bed Parameters"]
L::Float64 = sheet3[2,2]
r_i::Float64 = sheet3[4,2]
ε_b::Float64 = sheet3[6,2]
sheet4 = xf["Adsorbent Parameters"]
ρ_p::Float64 = sheet4[2,2]
r_p::Float64 = sheet4[4,2]
sheet5 = xf["Operation Parameters"]
t_tot::Float64 = sheet5[2,2]
tspan = (0.0, t_tot)
v_feed::Float64 = sheet5[4,2]
u_feed::Float64 = v_feed / ε_b
y_feed = zeros(N_comp); y_init = zeros(N_comp)
for i in 1 : N_comp
    y_feed[i] = sheet5[12,i+1]
    y_init[i] = sheet5[13,i+1]
end
T_feed::Float64 = sheet5[6,2]
P_feed::Float64 = sheet5[8,2]
c_feed = zeros(N_comp); @. c_feed = y_feed * P_feed / R / T_feed
P_init::Float64 = sheet5[8,7]
T_init::Float64 = sheet5[6,7]
pr_init = zeros(N_comp); pr_init = P_init .* y_init
q⃰_init = zeros(N_comp); Iso_model!(pr_init, T_init, q⃰_init, Iso_para)
c_init = zeros(N_comp); c_init = pr_init ./ R ./ T_init
sheet6 = xf["Simulation Parameters"]
N_cell::Int64 = sheet6[2,2]
t_sav::Float64 = sheet6[4,2]
∆z = L / N_cell
r0 = zeros(N_cell, 2 * N_comp)
for i in 1 : N_comp
    @. r0[:,i] = c_init[i]
    @. r0[:,N_comp + i] = q⃰_init[i]
end
r_inf = zeros(N_cell + 1, 2 * N_comp + 3)
q⃰_im = zeros(N_cell, N_comp)
C_im = zeros(N_cell)
ρ_g_im = zeros(N_cell)
Σdq = zeros(N_cell)
term1 = zeros(N_cell)

Ergun_A = -1.75/2/r_p * (1-ε_b)/ε_b
Ergun_B = -150/4/r_p^2 * (1-ε_b)^2/ε_b^2
Dp = 0.0
r_feed = [c_feed; T_feed; u_feed]
function flux_limiter!(r, r_inf, r_feed, N_cell, ∆z)

    for i in 1 : N_comp

        Pe_cell = u_feed * ∆z / D_ax[i]

        if Pe_cell > 150.0  # For high Pe, dispersion is negligible
            r_inf[1,i] = c_feed[i]  # Use simple Dirichlet (fast)
        else
        # Only use Danckwerts for low Pe cases (much more computation)
            c_ghost = r[1,i] + (u_feed * ∆z / D_ax[i]) * (c_feed[i] - r[1,i])
            r_inf[1,i] = 0.5 * (c_ghost + r[1,i])
        end


        # r_inf[1,i] = r_feed[i]
        U₀ = 2 * r_inf[1,i] - r[1,i]
        rfl₀ = (r[2,i] - r[1,i] + 1.0e-10) / (r[1,i] - U₀ + 1.0e-10)
        φ₀ = max(0.0, min(2 * rfl₀, min(1/3 + 2/3 * rfl₀, 2)))
        r_inf[2,i] = r[1,i] + 1/2 * φ₀ * (r[1,i] - U₀)
        r_inf[N_cell + 1,i]  = r[N_cell,i]

        for j in 2 : N_cell - 1

            rfl = (r[j+1,i] - r[j,i] + 1.0e-10) / (r[j,i] - r[j-1,i] + 1.0e-10)
            φ = max(0.0, min(2 * rfl, min(1/3 + 2/3 * rfl, 2)))
            r_inf[j+1,i] = r[j,i] + 1/2 * φ * (r[j,i] - r[j-1,i])

        end

        r_inf[2:N_cell,N_comp+i] = 1/∆z * (r[2:N_cell,i] - r[1:N_cell-1,i])
        r_inf[1,N_comp+i] = 1/(∆z/2) * (r[1,i] - r_inf[1,i])
        r_inf[N_cell+1, N_comp+i] = 1/(∆z/2) * (r_inf[N_cell + 1, i] - r[N_cell, i])

    end
end

function Breakthrough!(dr, r, p, t)

    @. r[:, 1:2*N_comp] = max(0.0, r[:, 1:2*N_comp])

    flux_limiter!(r, r_inf, r_feed, N_cell, ∆z)

    r_inf[1,2*N_comp+3] = u_feed

    for i in 1 : N_cell

        C_im[i] = 0.0
        ρ_g_im[i] = 0.0

        for j in 1 : N_comp

        C_im[i] = C_im[i] + r[i, j]

        ρ_g_im[i] = ρ_g_im[i] + M[j] * r[i,j]

        pr[j] = r[i,j] * R * T_feed

        Iso_model!(pr, T_feed, q⃰, Iso_para)
        
        q⃰_im[i,j] = q⃰[j]

        end

    end

    for i in 2 : N_cell + 1

        Dp = Ergun_B * μ * r_inf[i-1, 2*N_comp+3] + Ergun_A * ρ_g_im[i-1] * (r_inf[i-1, 2*N_comp+3])^2

        Σdq[i-1] = 0.0
        term1[i-1] = 0.0 

        for j in 1 : N_comp

            Σdq[i-1] = Σdq[i-1] + dr[i-1, N_comp + j]
            term1[i-1] = term1[i-1] + D_ax[j] * 1/∆z * (r_inf[i, N_comp+j] - r_inf[i-1,N_comp+j])
            
        end
        # @show term1
        # r_inf[i,2*N_comp+3] = u_feed 
        

        r_inf[i,2*N_comp+3] = r_inf[i-1, 2*N_comp+3] - ∆z/C_im[i-1] * ((1-ε_b)/ε_b * ρ_p * Σdq[i-1] + r_inf[i-1,2*N_comp+3]/R/T_feed * Dp - term1[i-1])

    end

    for j in 1 : N_cell

        for i in 1 : N_comp
            
            dr[j,i] = -1/∆z * (r_inf[j+1,2*N_comp+3] * r_inf[j+1,i] - r_inf[j,2*N_comp+3] * r_inf[j,i]) -(1-ε_b)/ε_b * ρ_p * dr[j,N_comp+i] +
                        D_ax[i] * 1/∆z * (r_inf[j+1, N_comp+i] - r_inf[j,N_comp+i])

            dr[j,N_comp+i] = k[i] * (q⃰_im[j,i] - r[j,N_comp+i])

        end

    end

end

prob = ODEProblem(Breakthrough!, r0, tspan)


# @time sol = solve(prob, Midpoint())
sol = solve(prob, Midpoint(), saveat = t_sav)
Sol_Matrix = convert(Array, sol)

time_data = sol.t
C_data = zeros(N_cell, length(time_data))
y_data = zeros(N_cell, N_comp ,length(time_data))
C_C₀_data = zeros(N_cell, N_comp, length(time_data))

for i in eachindex(time_data)

    for j in 1 : N_cell

        C_data[j,i] = sum(Sol_Matrix[j,1:N_comp,i])

        for k in 1 : N_comp
            y_data[j,k,i] = Sol_Matrix[j,k,i]/C_data[j,i]
            C_C₀_data[j,k,i] = Sol_Matrix[j,k,i]/c_feed[k]
        end

    end

end



BF_C_C₀_t = Figure();
ax_C_C₀_t = Axis(BF_C_C₀_t[1,1],
                 title = "Breakthrough curve",
                 xlabel = "Time [s]",
                 ylabel = "C/C₀ [-]")
for i in 1 : N_comp
    lines!(time_data, C_C₀_data[end,i,:], label = Iso_para.Comp_name[i])
end
# lines!(time_data, C_C₀_data[end,1,:], label = "Fit")

leg_C_C₀_t = Legend(BF_C_C₀_t[1,2], ax_C_C₀_t)
BF_C_C₀_t


BF_y_t = Figure();
ax_y_t = Axis(BF_y_t[1,1],
              title = "Breakthrough curve",
              xlabel = "Time [s]",
              ylabel = "Mole fraction y [-]")
for i in 1 : N_comp
    lines!(time_data, y_data[end,i,:], label = Iso_para.Comp_name[i])
end
leg_y_t = Legend(BF_y_t[1,2], ax_y_t)
BF_y_t


function write_matrix!(sh, A::AbstractMatrix{T}, row0::Int=1, col0::Int=1) where T
    nr, nc = size(A)
    @inbounds for r in 1:nr, c in 1:nc
        sh[row0 + r - 1, col0 + c - 1] = A[r, c]
    end
    return nothing
end

"""
Parameters:
- filepath::String              output filepath
- time_data                     length = Nt
- ydata ::Array                 (Ncell, Ncomp, Nt); y_data[end,j,i] for outlet
- C_C0_data::Array              (Ncell, Ncomp, Nt); C_C0_data[end, j, i] for outlet 
- comp_names::Vector{String}    Ncomp
- overwrite::Bool               whether overwrite exist file (default=true)
"""
function write_isothermal_outlet(filepath::String,
                                 time_data,
                                 y_data,
                                 C_C0_data,
                                 comp_names::Vector{String};
                                 overwrite::Bool = true)

    Nt = length(time_data)
    Ncell, Ncomp, Nt2 = size(y_data)
    @assert Nt2 == Nt "y_data length equals to time_data"
    @assert size(C_C0_data) == size(y_data) "C_C0_data size equals to y_data "
    @assert Ncell ≥ 1
    @assert Ncomp == length(comp_names)

    outY = Array{Any}(undef, Nt+1, Ncomp+1)
    outY[1,1] = "time [s]"
    for j in 1:Ncomp
        outY[1, 1+j] = @sprintf("y %s [-]", comp_names[j])
    end
    for i in 1:Nt
        outY[i+1, 1] = time_data[i]
        for j in 1:Ncomp
            outY[i+1, 1+j] = y_data[end, j, i]
        end
    end

    outCC0 = Array{Any}(undef, Nt+1, Ncomp+1)
    outCC0[1,1] = "time [s]"
    for j in 1:Ncomp
        outCC0[1, 1+j] = @sprintf("C/C₀ %s [-]", comp_names[j])
    end
    for i in 1:Nt
        outCC0[i+1, 1] = time_data[i]
        for j in 1:Ncomp
            outCC0[i+1, 1+j] = C_C0_data[end, j, i]
        end
    end

    mkpath(dirname(filepath))

    mode = overwrite ? "w" : "rw"
    XLSX.openxlsx(filepath, mode=mode) do xf

        sh_y = xf[1]
        XLSX.rename!(sh_y, "Outlet (y)")
        write_matrix!(sh_y, outY, 1, 1)

        sh_cc0 = XLSX.addsheet!(xf, "Outlet (C_C0)")
        write_matrix!(sh_cc0, outCC0, 1, 1)

        sh_meta = XLSX.addsheet!(xf, "README")
        meta = [
            "Generated by JuDCB (isothermal breakthrough)"; ""
            @sprintf("Timestamp: %s", Dates.format(now(), "yyyy-mm-dd HH:MM:SS")); ""
            "Sheets:"; "  - Outlet (y): outlet mole fractions vs. time"
            "  - Outlet (C/C0): normalized outlet concentration vs. time"
            ""; "Notes:"
            "  1) time: simulation time in seconds"
            "  2) Columns are ordered as provided in comp_names"
        ]
        for (i, line) in enumerate(meta)
            sh_meta["A$(i)"] = line
        end
    end

    return nothing
end

write_isothermal_outlet(
    "Julia Breakthrough Sim & Fit/output/Isothermal Breakthrough Sim O.xlsx",
    time_data, y_data, C_C₀_data, Iso_para.Comp_name;
    overwrite=true
)



