include("Isotherm.jl")

using .Isotherm
using CairoMakie
using XLSX
using DifferentialEquations
using Evolutionary

const R = 8.31446261815324

Iso_para = Toth_I!()
Iso_model! = Toth!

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

sheet7 = xf["Fit Data & Parameters"]

N_curve = Int64(sheet7[4,25])
Col_No = Vector(undef,0)
for i in 1 : N_curve
    push!(Col_No, sheet7[6,24+i])
end
x_data_raw = Vector(undef,0);x_exp = Vector(undef,0)
y_data_raw = Vector(undef,0);y_exp = Vector(undef,0)
for i in 1 : N_curve
    for r in XLSX.eachrow(sheet7)
        # r is a `SheetRow`, values are read using column references
        # v1 = r[1]    # will read value at column 1
        # v2 = r[Col_No[1]]
        push!(x_data_raw, r[1])
        push!(y_data_raw, r[Col_No[i]])
    end
end
data_num = Int64(length(x_data_raw)/N_curve)
for i in 1 : N_curve
    push!(x_exp, x_data_raw[(i-1)*data_num+4:i*data_num])
    push!(y_exp, y_data_raw[(i-1)*data_num+4:i*data_num])
end
x_exp = x_exp[1];y_exp = y_exp[1]


N_fit = Int64(sheet7[8,25])
p = zeros(N_fit)

function Breakthrough_fit!(dr, r, p, t)

    k[1], D_ax[1] = p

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
prob_fit = ODEProblem(Breakthrough_fit!, r0, tspan, p)
CoTrans = Dict("B" => 1,
                "C" => -1,
                "D" => 2,
                "E" => -2,
                "F" => 3,
                "G" => -3,
                "H" => 4,
                "I" => -4,
                "J" => 5,
                "K" =>-5,
                "L" => 6,
                "M" => -6,
                "N" => 7,
                "O" => -7,
                "P" => 8,
                "Q" => -8,
                "R" => 9,
                "S" => -9,
                "T" => 10,
                "U" => -10
)
matrix_num = Vector(undef, 0)
for i in 1 : N_curve
    push!(matrix_num, CoTrans[Col_No[i]])
end
y_sim = similar(y_exp)

function loss_C_C₀!(p)
    SimSolve = solve(prob_fit, Midpoint(), p = p)
    
    for j in 1 : N_curve
        for i in 1 : Int64(data_num-3)
            y_sim[(j-1)*Int64(data_num-3)+i] = SimSolve(x_exp[i])[end,matrix_num[j],1]/c_feed[matrix_num[j]]
        end
    end
    loss = sum(abs2, y_exp .- y_sim)
    return loss
end

C_data = zeros(data_num-3)

function loss_y!(p)
    SimSolve = solve(prob_fit, Midpoint(), p = p)

    for i in 1 : data_num-3

        C_data[i] = sum(SimSolve(x_exp[i])[end,1:N_comp,1])
        
    end

    for j in 1 : N_curve
        for i in 1 : Int64(data_num-3)
            y_sim[(j-1)*Int64(data_num-3)+i] = SimSolve(x_exp[i])[end,-matrix_num[j],1]/C_data[i]
        end
    end
    loss = sum(abs2, y_exp .- y_sim)
    return loss
end

if sum(matrix_num) > 0
    loss! = loss_C_C₀!
elseif sum(matrix_num) < 0
    loss! = loss_y!
else 
    return "Failure"

end

p0 = zeros(N_fit);lower = zeros(N_fit); upper = zeros(N_fit)
for i in 1: N_fit
    p0[i] = sheet7[13,24+i]
    lower[i] = sheet7[14,24+i]
    upper[i] = sheet7[15,24+i]
end

function Evolutionary.trace!(record::Dict{String,Any}, objfun, state, population, method::CMAES, options)
    record["value"] = Evolutionary.minimizer(state)
end
Opt_tl = Float64(sheet7[17,25])
abstol = Float64(sheet7[19,25])

fit_res = Evolutionary.optimize(loss!, BoxConstraints(lower, upper),p0, CMAES(),
                                Evolutionary.Options(show_trace=true, 
                                abstol= abstol,
                                time_limit = Opt_tl,
                                store_trace=true))


Evolutionary.minimizer(fit_res)