include("Isotherm.jl")

using .Isotherm
using CairoMakie
using XLSX
using DifferentialEquations

const R = 8.31446261815324

######################### Input ###########################################


Iso_para = Extended_Langmuir_I!()       # Input 'Isotherm modoel name' + '_I!()'
Iso_model! = Extended_Langmuir!         # Input 'Isotherm model name' + '!'


###########################################################################


N_comp = Iso_para.N_comp
∆H = Iso_para.∆H
pr = zeros(N_comp); q⃰ = zeros(N_comp);
k =  zeros(N_comp); D_ax = zeros(N_comp);
xf = XLSX.readxlsx("Julia Breakthrough Sim & Fit/input/Non-isothermal Input.xlsx")
sheet1 = xf["Kinetic"]
for i in 1 : N_comp
    k[i] = sheet1[4,i+1]
    D_ax[i] = sheet1[5,i+1]
end
h_i::Float64 = sheet1[7,2]
h_o::Float64 = sheet1[9,2]
K_L::Float64 = sheet1[11,2]
sheet2 = xf["Gas Properties"]
μ::Float64 = sheet2[2,2]
M = zeros(N_comp); 
Cp_A = zeros(N_comp); Cp_B = zeros(N_comp); Cp_C = zeros(N_comp); 
Cp_D = zeros(N_comp); Cp_E = zeros(N_comp);
for i in 1 : N_comp
    M[i] = sheet2[6,i+1]
    Cp_A[i] = sheet2[9,i+1]
    Cp_B[i] = sheet2[10,i+1]
    Cp_C[i] = sheet2[11,i+1]
    Cp_D[i] = sheet2[12,i+1]
    Cp_E[i] = sheet2[13,i+1]
end
sheet3 = xf["Bed Parameters"]
L::Float64 = sheet3[2,2]
r_i::Float64 = sheet3[4,2]
r_o::Float64 = sheet3[8,2]
Cp_w::Float64 = sheet3[10,2]
ρ_w::Float64 = sheet3[12,2]
ε_b::Float64 = sheet3[6,2]
A_w = pi * (r_o^2 - r_i^2)
sheet4 = xf["Adsorbent Parameters"]
ρ_p::Float64 = sheet4[2,2]
r_p::Float64 = sheet4[4,2]
Cp_s::Float64 = sheet4[6,2]
sheet5 = xf["Operation Parameters"]
t_tot::Float64 = sheet5[2,2]
tspan = (0.0,t_tot)
v_feed::Float64 = sheet5[4,2]
u_feed::Float64 = v_feed / ε_b
y_feed = zeros(N_comp); y_init = zeros(N_comp)
for i in 1 : N_comp
    y_feed[i] = sheet5[12,i+1]
    y_init[i] = sheet5[13,i+1]
end
T_feed::Float64 = sheet5[6,2]
P_feed::Float64 = sheet5[8,2]
c_feed = zeros(N_comp); c_feed = y_feed * P_feed / R / T_feed
T_init::Float64 = sheet5[6,7]
P_init::Float64 = sheet5[8,7]
T_w_init::Float64 = sheet5[6,10]
T_a::Float64 = sheet5[6,10]
pr_init = zeros(N_comp); pr_init = P_init .* y_init
q⃰_init = zeros(N_comp); Iso_model!(pr_init, T_init, q⃰_init, Iso_para)
c_init = zeros(N_comp); c_init = pr_init ./R ./ T_init
sheet6 = xf["Simulation Parameters"]
N_cell::Int64 = sheet6[2,2]
t_sav::Float64 = sheet6[4,2]
∆z = L / N_cell
function Shomate!(T, A, B, C, D, E)

    Cp = A + B * T/1000 + C * (T/1000)^2 + D * (T/1000)^3 + E / (T/1000)^2

    return Cp

end
Cp_g = zeros(N_comp)
for i in 1:N_comp
    Cp_g[i] = Shomate!(T_feed, Cp_A[i], Cp_B[i], Cp_C[i], Cp_D[i], Cp_E[i])
end
r0 = zeros(N_cell, 2 * N_comp + 2)
for i in 1 : N_comp
    @. r0[:,i] = c_init[i]
    @. r0[:,N_comp+i] = q⃰_init[i]
end
@. r0[:, 2*N_comp + 1] = T_init
@. r0[:, 2*N_comp + 2] = T_w_init

# r0[:,1:N_comp] -> c[1:N_comp]
# r0[:,N_comp+1:2*N_comp] -> q[1:N_comp]
# r0[:,2*N_comp+1] -> T
# r0[:,2*N_comp+2] -> T_w

r_inf = zeros(N_cell + 1, 2 * N_comp + 3)

# r_inf[:,1:N_comp] -> c_inf[1:N_comp]
# r_inf[:,N_comp+1:2*N_comp] -> dc_inf[1:N_comp]
# r_inf[:,2*N_comp+1] -> T[1:N_comp]
# r_inf[:,2*N_comp+2] -> dT[1:N_comp]
# r_inf[:,2*N_comp+3] -> v[1:N_comp]


q⃰_im = zeros(N_cell, N_comp)
C_im = zeros(N_cell)
ρ_g_im = zeros(N_cell)
Cp_g_im = zeros(N_cell)
Σdq = zeros(N_cell)
ΣHdq = zeros(N_cell)
Ergun_A = -1.75/2/r_p * (1-ε_b)/ε_b
Ergun_B = -150/4/r_p^2 * (1-ε_b)^2/ε_b^2
Dp = 0.0
r_feed = [c_feed; T_feed; u_feed]
function flux_limiter!(r, r_inf, r_feed, N_cell, ∆z)

    for i in 1 : N_comp

        r_inf[1,i] = r_feed[i]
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

    r_inf[1,2*N_comp+1] = r_feed[N_comp+1]
    U₀ = 2 * r_inf[1,2*N_comp+1] - r[1,2*N_comp+1]
    rfl₀ = (r[2,2*N_comp+1] - r[1,2*N_comp+1] + 1.0e-10) / (r[1,2*N_comp+1] - U₀ + 1.0e-10)
    φ₀ = max(0.0, min(2 * rfl₀, min(1/3 + 2/3 * rfl₀, 2)))
    r_inf[2, 2*N_comp+1] = r[1,2*N_comp+1] + 1/2 * φ₀ * (r[1,2*N_comp+1] - U₀)
    r_inf[N_cell+1,2*N_comp+1] = r[N_cell, 2*N_comp+1]

    for i in 2 : N_cell - 1

        rfl = (r[i+1,2*N_comp+1] - r[i,2*N_comp+1] + 1.0e-10) / (r[i,2*N_comp+1] - r[i-1,2*N_comp+1] + 1.0e-10)
        φ = max(0.0, min(2 * rfl, min(1/3 + 2/3 * rfl, 2)))
        r_inf[i+1,2*N_comp+1] = r[i,2*N_comp+1] + 1/2 * φ * (r[i,2*N_comp+1] - r[i-1,2*N_comp+1])

    end

    r_inf[2:N_cell, 2*N_comp+2] = 1/∆z * (r[2:N_cell, 2*N_comp+1] - r[1:N_cell-1,2*N_comp+1])
    r_inf[1,2*N_comp+2] = 1/(∆z/2) * (r[1,2*N_comp+1] - r_inf[1,2*N_comp+1])
    r_inf[N_cell+1,2*N_comp+2] = 1/(∆z/2) * (r_inf[N_cell+1, 2*N_comp+1] - r[N_cell,2*N_comp+1])

end
function Breakthrough!(dr, r, p, t)

    @. r[:, 1:2*N_comp] = max(0.0, r[:, 1:2*N_comp])

    flux_limiter!(r, r_inf, r_feed, N_cell, ∆z)

    r_inf[1,2*N_comp+3] = u_feed

    for i in 1 : N_cell

        C_im[i] = 0.0
        ρ_g_im[i] = 0.0
        Cp_g_im[i] = 0.0

        for j in 1 : N_comp

        C_im[i] = C_im[i] + r[i, j]

        ρ_g_im[i] = ρ_g_im[i] + M[j] * r[i,j]

        Cp_g_im[i] = Cp_g_im[i] + Cp_g[j] * r[i,j]

        pr[j] = r[i,j] * R * r[i,2*N_comp+1]

        Iso_model!(pr, r[i,2*N_comp+1], q⃰, Iso_para)
        
        q⃰_im[i,j] = q⃰[j]

        end

    end

    for i in 2 : N_cell + 1

        Dp = Ergun_B * μ * r_inf[i-1, 2*N_comp+3] + Ergun_A * ρ_g_im[i-1] * (r_inf[i-1, 2*N_comp+3])^2

        Σdq[i-1] = 0.0

        for j in 1 : N_comp

            Σdq[i-1] = Σdq[i-1] + dr[i-1, N_comp + j]

        end

        r_inf[i,2*N_comp+3] = r_inf[i-1, 2*N_comp+3] - ∆z/C_im[i-1] * ((1-ε_b)/ε_b * ρ_p * Σdq[i-1] + r_inf[i-1,2*N_comp+3]/R/r[i-1,2*N_comp+1] * Dp) + 
                                ∆z * r_inf[i-1, 2*N_comp+3]/R/r[i-1, 2*N_comp+1] * 1/∆z * (r_inf[i,2*N_comp+1] - r_inf[i-1, 2*N_comp+1]) - 
                                ∆z/r[i-1, 2*N_comp+1] * dr[i-1,2*N_comp+1]

        # r_inf[i,2*N_comp+3] = u_feed 
    end

    for j in 1 : N_cell
        ΣHdq[j] = 0.0
        for i in 1 : N_comp
            
            dr[j,i] = -1/∆z * (r_inf[j+1,2*N_comp+3] * r_inf[j+1,i] - r_inf[j,2*N_comp+3] * r_inf[j,i]) -(1-ε_b)/ε_b * ρ_p * dr[j,N_comp+i] +
                         D_ax[i] * 1/∆z * (r_inf[j+1, N_comp+i] - r_inf[j,N_comp+i])

            dr[j,N_comp+i] = k[i] * (q⃰_im[j,i] - r[j,N_comp+i])

            ΣHdq[j] = ΣHdq[j] + ∆H[i] * dr[j,N_comp+i]
        end

        dr[j,2*N_comp+1] = 1/(ε_b * Cp_g_im[j] + (1-ε_b)*ρ_p*Cp_s) * 
                            (-ε_b * Cp_g_im[j] * 1/∆z * (r_inf[j+1,2*N_comp+3]*r_inf[j+1,2*N_comp+1] - r_inf[j,2*N_comp+3]*r_inf[j,2*N_comp+1]) + 
                                (1-ε_b) * ρ_p * ΣHdq[j] + 
                                2 * h_i/r_i * (r[j,2*N_comp+2] - r[j,2*N_comp+1]) +
                                K_L * 1/∆z * (r_inf[j+1,2*N_comp+2] - r_inf[j,2*N_comp+2]))
        # dr[j,2*N_comp+1] = 0.0

        dr[j,2*N_comp+2] = 2*pi/(Cp_w * A_w * ρ_w) * 
                            (h_i*r_i*(r[j,2*N_comp+1]-r[j,2*N_comp+2]) - 
                                h_o*r_o*(r[j,2*N_comp+2] - T_a))
        # dr[j,2*N_comp+2] = 0.0

    end

end
prob = ODEProblem(Breakthrough!, r0, tspan)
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

# lines(sol.t, Sol_Matrix[18,9,:])



Alphabet = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'J', 'K', 'L', 'M', 'N', 'O', 'P', 'Q', 
            'R', 'S', 'T', 'U', 'V', 'W', 'X', 'Y', 'Z']
XLSX.openxlsx("Julia Breakthrough Sim & Fit/output/Non-isothermal Breakthrough Sim O.xlsx",mode = "rw") do xf
    sheet1 = xf[1]
    XLSX.rename!(sheet1, "Outlet Data")
    for j in 1:26
        for i in 1 : 10000
            sheet1["$(Alphabet[j])$(i)"] = ""
        end
     end
            
    sheet1["A1"] = "time [s]"
                
    for i in 1 : N_comp
        sheet1["$(Alphabet[i+1])1"] = "y $(Iso_para.Comp_name[i]) [-]"
        sheet1["$(Alphabet[i+N_comp+1])1"] = "C/C₀ $(Iso_para.Comp_name[i]) [-]"
    end
            
    for i in eachindex(time_data)
        sheet1["A$(i+1)"] = time_data[i]
            
        for j in 1 : N_comp
            sheet1["$(Alphabet[j+1])$(i+1)"] = y_data[end,j,i]
            sheet1["$(Alphabet[j+N_comp+1])$(i+1)"] = C_C₀_data[end,j,i]
        end
        
    end
            
end