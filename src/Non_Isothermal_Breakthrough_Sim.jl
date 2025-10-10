include("Isotherm.jl")

using .Isotherm
using CairoMakie, Colors
using XLSX, Dates
using DifferentialEquations
import Base.Filesystem: mkpath


const R_universal = 8.31446261815324
Z = 1.0
R = Z * R_universal

######################### Input ###########################################


Iso_para = Extended_Langmuir_1_I!()       # Input 'Isotherm modoel name' + '_I!()'
Iso_model! = Extended_Langmuir_1!         # Input 'Isotherm model name' + '!'


###########################################################################

###########User input： position fractions for temperature profile 
z_frac = [0.083, 0.292, 0.5, 0.708, 0.917]

###################################################################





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
z_obj = z_frac * L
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
N_cell = 400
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
# r_inf[:,2*N_comp+1] -> T_inf
# r_inf[:,2*N_comp+2] -> dT_inf
# r_inf[:,2*N_comp+3] -> v_inf


q⃰_im = zeros(N_cell, N_comp)
C_im = zeros(N_cell)
ρ_g_im = zeros(N_cell)
Cp_g_im = zeros(N_cell)
Σdq = zeros(N_cell)
ΣHdq = zeros(N_cell)
term1 = zeros(N_cell)
Ergun_A = -1.75/2/r_p * (1-ε_b)/ε_b
Ergun_B = -150/4/r_p^2 * (1-ε_b)^2/ε_b^2
Dp = 0.0
r_feed = [c_feed; T_feed; u_feed]
v_im = zeros(N_cell)
function flux_limiter!(r, r_inf, r_feed, N_cell, ∆z)

    for i in 1 : N_comp

        # Pe_cell = u_feed * ∆z / D_ax[i]

        # if Pe_cell > 150.0  # For high Pe, dispersion is negligible
        #     r_inf[1,i] = c_feed[i]  # Use simple Dirichlet (fast)
        # else
        # # Only use Danckwerts for low Pe cases (much more computation)
        #     α = 2 * D_ax[i] / ∆z 
        #     r_inf[1,i] = (α * r[1,i] + u_feed * c_feed[i]) / (α + u_feed)
        # end

        # Dirichlet boundary 
        # r_inf[1,i] = r_feed[i]

        # Danckwerts boundary
        α = 2 * D_ax[i] / ∆z 
        r_inf[1,i] = (α * r[1,i] + u_feed * c_feed[i]) / (α + u_feed)
        ##########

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
        term1[i-1] = 0.0

        for j in 1 : N_comp

            Σdq[i-1] = Σdq[i-1] + dr[i-1, N_comp + j]
            term1[i-1] = term1[i-1] + D_ax[j] * 1/∆z * (r_inf[i, N_comp+j] - r_inf[i-1,N_comp+j])

        end

        r_inf[i,2*N_comp+3] = r_inf[i-1, 2*N_comp+3] - ∆z/C_im[i-1] * ((1-ε_b)/ε_b * ρ_p * Σdq[i-1] + r_inf[i-1,2*N_comp+3]/R/r[i-1,2*N_comp+1] * Dp - term1[i-1]) + 
                                ∆z * r_inf[i-1, 2*N_comp+3]/r[i-1, 2*N_comp+1] * 1/∆z * (r_inf[i,2*N_comp+1] - r_inf[i-1, 2*N_comp+1]) + 
                                ∆z/r[i-1, 2*N_comp+1] * dr[i-1,2*N_comp+1]

        # r_inf[i,2*N_comp+3] = u_feed
    end
    
    for j in 1 : N_cell

        v_im[j] = (r_inf[j,2*N_comp+3] + r_inf[j+1, 2*N_comp+3])/2
    end
    
    for j in 1 : N_cell
        ΣHdq[j] = 0.0
        for i in 1 : N_comp
            
            dr[j,i] = -1/∆z * (r_inf[j+1,2*N_comp+3] * r_inf[j+1,i] - r_inf[j,2*N_comp+3] * r_inf[j,i]) -(1-ε_b)/ε_b * ρ_p * dr[j,N_comp+i] +
                         D_ax[i] * 1/∆z * (r_inf[j+1, N_comp+i] - r_inf[j,N_comp+i])

            dr[j,N_comp+i] = k[i] * (q⃰_im[j,i] - r[j,N_comp+i])

            ΣHdq[j] = ΣHdq[j] + ∆H[i] * dr[j,N_comp+i]
        end

        # dr[j,2*N_comp+1] = 1/(ε_b * Cp_g_im[j] + (1-ε_b)*ρ_p*Cp_s) * 
        #                     (-ε_b * Cp_g_im[j] * 1/∆z * (r_inf[j+1,2*N_comp+3]*r_inf[j+1,2*N_comp+1] - r_inf[j,2*N_comp+3]*r_inf[j,2*N_comp+1]) + 
        #                         (1-ε_b) * ρ_p * ΣHdq[j] + 
        #                         2 * h_i/r_i * (r[j,2*N_comp+2] - r[j,2*N_comp+1]) +
        #                         K_L * 1/∆z * (r_inf[j+1,2*N_comp+2] - r_inf[j,2*N_comp+2]))

        dr[j,2*N_comp+1] = 1/(ε_b * Cp_g_im[j] + (1-ε_b)*ρ_p*Cp_s) *
                            (-ε_b * Cp_g_im[j] * v_im[j] * 1/∆z * (r_inf[j+1,2*N_comp+1] - r_inf[j,2*N_comp+1]) + 
                                (1-ε_b) * ρ_p * ΣHdq[j] + 
                                2 * h_i/r_i * (r[j,2*N_comp+2] - r[j,2*N_comp+1]) +
                                K_L * 1/∆z * (r_inf[j+1,2*N_comp+2] - r_inf[j,2*N_comp+2]) -
                                v_im[j] * (Ergun_A*ρ_g_im[j]*v_im[j]^2+ Ergun_B*μ*v_im[j])
                                )
                            
        # dr[j,2*N_comp+1] = 0.0

        dr[j,2*N_comp+2] = 2*pi/(Cp_w * A_w * ρ_w) * 
                            (h_i*r_i*(r[j,2*N_comp+1]-r[j,2*N_comp+2]) - 
                                h_o*r_o*(r[j,2*N_comp+2] - T_a))
        
        # dr[j,2*N_comp+2] = 0.0

    end

end


prob = ODEProblem(Breakthrough!, r0, tspan)
@time sol = solve(prob, Midpoint(), saveat = t_sav)

Sol_Matrix = convert(Array, sol)
time_data = sol.t
C_data = zeros(N_cell, length(time_data))
y_data = zeros(N_cell, N_comp ,length(time_data))
C_C₀_data = zeros(N_cell, N_comp, length(time_data))
z_mesh = collect(range(∆z/2, L-∆z/2, N_cell))
T_mesh = Sol_Matrix[:, 2*N_comp+1, :]
Tw_mesh = Sol_Matrix[:, 2*N_comp+2,:]


for i in eachindex(time_data)

    for j in 1 : N_cell

        C_data[j,i] = sum(Sol_Matrix[j,1:N_comp,i])

        for k in 1 : N_comp
            y_data[j,k,i] = Sol_Matrix[j,k,i]/C_data[j,i]
            C_C₀_data[j,k,i] = Sol_Matrix[j,k,i]/c_feed[k]
        end

    end

end

# Interpolate temperauter at the objective positions 
nz, nt = length(z_obj), length(time_data)
T_z = zeros(nt, nz)
Tw_z = zeros(nt, nz)

for j in 1 : nz 
    zT = z_obj[j]
    for  i in 1 : N_cell - 1
        if zT >= z_mesh[i] && zT <= z_mesh[i+1]
            frac = (zT - z_mesh[i]) / ∆z
            T_z[:, j]  .= T_mesh[i,:]  .+ (T_mesh[i+1,:]  .- T_mesh[i,:])  .* frac
            Tw_z[:, j] .= Tw_mesh[i,:] .+ (Tw_mesh[i+1,:] .- Tw_mesh[i,:]) .* frac
            break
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


# Temperature profiles at specific positions 
TP_T_t = Figure();
ax_T_t = Axis(TP_T_t[1,1], 
              title = "Temperature profiles",
              xlabel = "Time [s]",
              ylabel = "Temperature [K]")
for j in 1 : nz 
    lines!(time_data, T_z[:,j], label = "z = $(round(z_obj[j], digits = 2)) m")
end 
leg_T_t = Legend(TP_T_t[1,2], ax_T_t)

TP_T_t

# concentration profile (C/C0) & temperature profile
# Example: select three time indices (early, mid, late breakthrough)
t_idx = [Int(201),  # early
         Int(471),  # mid
         Int(601)]  # late
base_palette = [
    colorant"#D62728", # comp 1 red
    colorant"#1F77B4", # comp 2 
    colorant"#2CA02C", # comp 3 green
    colorant"#9467BD", # comp 4 purple
][1:N_comp]
light_scales = [1.35, 1.0, 0.75]    # >1 deeper; <1 lighter
shade(c::Colorant, f) = let hsl = convert(HSL, c)
    HSL(hsl.h, hsl.s, clamp(hsl.l * f, 0, 1))
end

# # Concentration profiles along z

# Interleave stitching (face[1], cell[1], face[2], ..., cell[N], face[N+1])
function interleave_profile(zf, zc, uf, uc)
    @assert length(zf) == length(uf)
    @assert length(zc) == length(uc)
    N = length(zc)
    z = zeros(2N + 1)
    u = zeros(2N + 1)
    z[1] = zf[1]; u[1] = uf[1]
    @inbounds for i in 1:N
        z[2i]   = zc[i];   u[2i]   = uc[i]
        z[2i+1] = zf[i+1]; u[2i+1] = uf[i+1]
    end
    return z, u
end

function extract_faces_cells_at_ti!(buf_r_inf,Sol_Matrix,ti,r_feed, N_cell,Δz, N_comp)
    r_t = @view Sol_Matrix[:,:,ti]
    fill!(buf_r_inf, 0.0)
    flux_limiter!(r_t, buf_r_inf, r_feed, N_cell, Δz)

    c_cells = @view r_t[:, 1:N_comp]
    c_faces = @view buf_r_inf[:, 1:N_comp] 
    T_cells = @view r_t[:, 2N_comp+1]
    T_faces = @view buf_r_inf[:, 2N_comp+1]

    return c_faces, c_cells, T_faces, T_cells
end

z_faces = collect(range(0, L, length = N_cell+1))
r_inf_buf = zeros(N_cell + 1, size(Sol_Matrix, 2))

#region pure C_C0 v.s. z
# CP_z = Figure();
# ax_C_z = Axis(CP_z[1,1],
#               title = "Concentration profiles along column",
#               xlabel = "z [m]",
#               ylabel = "C/C₀ [-]")

# for (k, comp) in enumerate(Iso_para.Comp_name)
#     for (n, ti) in enumerate(t_idx)
#         col = shade(base_palette[k], light_scales[n])

#         c_faces, c_cells, _, _ =
#             extract_faces_cells_at_ti!(r_inf_buf, Sol_Matrix, ti, r_feed, N_cell, ∆z, N_comp)

#         c0 = c_feed[k]
#         cf = @view c_faces[:, k]
#         cc = @view c_cells[:, k]
#         cf_norm = cf ./ c0
#         cc_norm = cc ./ c0

#         z_line, c_line = interleave_profile(z_faces, z_mesh, cf_norm, cc_norm)

#         lines!(ax_C_z, z_line, c_line;
#                color = col,
#                label = "$(comp), $(round(time_data[ti], digits=1)) s")
#     end
# end

# Legend(CP_z[1,2], ax_C_z)
# CP_z
#endregion

function lines_window!(ax, z::AbstractVector, u::AbstractVector, zmin, zmax; kws...)
    idx = findall(z .>= zmin .&& z .<= zmax)
    if !isempty(idx)
        lines!(ax, z[idx], u[idx]; kws...)
    end
end

CP_z = Figure(resolution=(1000,600))

ax_in  = Axis(CP_z[1,1], title="Zoom at inlet",  xlabel="z [m]", ylabel="C/C₀ [-]")
ax_out = Axis(CP_z[2,1], title="Zoom at outlet", xlabel="z [m]", ylabel="C/C₀ [-]")

ax_C_z = Axis(CP_z[1:2,2],
              title = "Concentration profiles along column",
              xlabel = "z [m]", ylabel = "C/C₀ [-]")

zin_ratio_in  = 0.02   # zoom rate
zin_ratio_out = 0.02

for (k, comp) in enumerate(Iso_para.Comp_name)
    for (n, ti) in enumerate(t_idx)
        col = shade(base_palette[k], light_scales[n])

        c_faces, c_cells, _, _ =
            extract_faces_cells_at_ti!(r_inf_buf, Sol_Matrix, ti, r_feed, N_cell, ∆z , N_comp)

        c0 = c_feed[k]
        cf = @view c_faces[:, k];  cf_norm = cf ./ c0
        cc = @view c_cells[:, k];  cc_norm = cc ./ c0
        @show cf_norm[1,:]
        z_line, c_line = interleave_profile(z_faces, z_mesh, cf_norm, cc_norm)
        
        # main figure
        lines!(ax_C_z, z_line, c_line; color=col,
               label="$(comp), $(round(time_data[ti], digits=1)) s")

        # inlet zoom
        idx_in = findall(z_line .<= zin_ratio_in*L)
        lines!(ax_in, z_line[idx_in], c_line[idx_in]; color=col)

        # outlet zoom
        idx_out = findall(z_line .>= (1.0-zin_ratio_out)*L)
        lines!(ax_out, z_line[idx_out], c_line[idx_out]; color=col)
    end
end

Legend(CP_z[1,3], ax_C_z)
CP_z


YP_z = Figure();
ax_y_z = Axis(YP_z[1,1];
    title  = "Mole fraction profiles along column",
    xlabel = "z [m]",
    ylabel = "y [-]")

for (k, comp) in enumerate(Iso_para.Comp_name)
    for (n, ti) in enumerate(t_idx)
        col = shade(base_palette[k], light_scales[n])

        c_faces, c_cells, _, _ =
            extract_faces_cells_at_ti!(r_inf_buf, Sol_Matrix, ti, r_feed, N_cell, ∆z, N_comp)

        Ctot_faces = sum(c_faces, dims=2)[:]      # (N_cell+1)
        Ctot_cells = sum(c_cells, dims=2)[:]      # (N_cell)

        cf = @view c_faces[:, k]
        y_faces = cf ./ Ctot_faces
        cc = @view c_cells[:, k]
        y_cells = cc ./ Ctot_cells

        z_line, y_line = interleave_profile(z_faces, z_mesh, y_faces, y_cells)

        lines!(ax_y_z, z_line, y_line;
               color = col,
               label = "$(comp), $(round(time_data[ti], digits=1)) s")
    end
end

ylims!(ax_y_z, 0, 1)
Legend(YP_z[1,2], ax_y_z)
YP_z

TP_z = Figure();
ax_T_z = Axis(TP_z[1,1],
              title = "Temperature profiles along column",
              xlabel = "z [m]",
              ylabel = "T [K]")

for (n, ti) in enumerate(t_idx)
    _, _, T_faces, T_cells =
        extract_faces_cells_at_ti!(r_inf_buf, Sol_Matrix, ti, r_feed, N_cell, ∆z, N_comp)

    z_line, T_line = interleave_profile(z_faces, z_mesh, T_faces, T_cells)

    lines!(ax_T_z, z_line, T_line,
           label = "t=$(round(time_data[ti], digits=1)) s")
end

Legend(TP_z[1,2], ax_T_z)
TP_z


function write_nonisothermal_outlet(filepath::String,
                                    time_data,
                                    y_data,
                                    C_C0_data,
                                    T_z,     # size: (Nt, Nz)
                                    Tw_z,    # size: (Nt, Nz)
                                    z_obj::Vector{Float64},
                                    T_out,   # vector length Nt
                                    Tw_out,  # vector length Nt
                                    comp_names::Vector{String};
                                    overwrite::Bool = true)

    Nt = length(time_data)
    Ncell, Ncomp, Nt2 = size(y_data)
    @assert Nt2 == Nt
    @assert size(C_C0_data) == size(y_data)
    @assert Ncomp == length(comp_names)

    Nz = length(z_obj)
    @assert size(T_z) == (Nt, Nz)
    @assert size(Tw_z) == (Nt, Nz)

    mkpath(dirname(filepath))
    mode = overwrite ? "w" : "rw"

    XLSX.openxlsx(filepath, mode=mode) do xf
        # Outlet (y)
        sh_y = xf[1]
        XLSX.rename!(sh_y, "Outlet (y)")
        sh_y["A1"] = "time [s]"
        for j in 1:Ncomp
            sh_y[1, j+1] = "y $(comp_names[j]) [-]"
        end
        for i in 1:Nt
            sh_y[i+1, 1] = time_data[i]
            for j in 1:Ncomp
                sh_y[i+1, j+1] = y_data[end, j, i]
            end
        end

        # Outlet (C/C0)
        sh_cc0 = XLSX.addsheet!(xf, "Outlet (C_C0)")
        sh_cc0["A1"] = "time [s]"
        for j in 1:Ncomp
            sh_cc0[1, j+1] = "C/C₀ $(comp_names[j]) [-]"
        end
        for i in 1:Nt
            sh_cc0[i+1, 1] = time_data[i]
            for j in 1:Ncomp
                sh_cc0[i+1, j+1] = C_C0_data[end, j, i]
            end
        end

        # Outlet (T, Tw)
        sh_T = XLSX.addsheet!(xf, "Outlet (T, Tw)")
        sh_T["A1"] = "time [s]"
        sh_T["B1"] = "T_out [K]"
        sh_T["C1"] = "Tw_out [K]"
        for i in 1:Nt
            sh_T[i+1, 1] = time_data[i]
            sh_T[i+1, 2] = T_out[i]
            sh_T[i+1, 3] = Tw_out[i]
        end

        # Profiles (T,z)
        sh_Tz = XLSX.addsheet!(xf, "Profiles (T,z)")
        sh_Tz[1,1] = "time [s]"
        for j in 1:Nz
            sh_Tz[1, j+1] = "T(z=$(round(z_obj[j], digits=3)) m) [K]"
        end
        for i in 1:Nt
            sh_Tz[i+1, 1] = time_data[i]
            for j in 1:Nz
                sh_Tz[i+1, j+1] = T_z[i, j]
            end
        end

        # Profiles (Tw,z)
        sh_Twz = XLSX.addsheet!(xf, "Profiles (Tw,z)")
        sh_Twz[1,1] = "time [s]"
        for j in 1:Nz
            sh_Twz[1, j+1] = "Tw(z=$(round(z_obj[j], digits=3)) m) [K]"
        end
        for i in 1:Nt
            sh_Twz[i+1, 1] = time_data[i]
            for j in 1:Nz
                sh_Twz[i+1, j+1] = Tw_z[i, j]
            end
        end

        ## README
        sh_meta = XLSX.addsheet!(xf, "README")
        notes = [
            "Generated by JuDCB (non-isothermal breakthrough)"
            ""
            "Timestamp: " * Dates.format(now(), "yyyy-mm-dd HH:MM:SS")
            ""
            "Sheets:"
            "  - Outlet (y): outlet mole fractions vs. time"
            "  - Outlet (C/C0): normalized outlet concentrations vs. time"
            "  - Outlet (T, Tw): outlet gas temperature and wall temperature vs. time"
            "  - Profiles (T,z): axial gas temperature profiles vs. time"
            "  - Profiles (Tw,z): axial wall temperature profiles vs. time"
        ]
        for (i, line) in enumerate(notes)
            sh_meta["A$(i)"] = line
        end
    end
    return nothing
end

write_nonisothermal_outlet("Julia Breakthrough Sim & Fit/output/Non-isothermal Breakthrough Sim O.xlsx",
                               time_data, y_data, C_C₀_data,
                               T_z, Tw_z, z_obj,
                               T_z[:,end], Tw_z[:,end], Iso_para.Comp_name;
                               overwrite=true)



















