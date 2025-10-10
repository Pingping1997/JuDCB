include("Isotherm.jl")

using .Isotherm
using CairoMakie
using XLSX
using DifferentialEquations
using Evolutionary

const R_universal = 8.31446261815324
Z = 1.0
R = Z * R_universal


######################### Input ###########################################


Iso_para = Extended_Langmuir_1_I!()       # Input 'Isotherm modoel name' + '_I!()'
Iso_model! = Extended_Langmuir_1!         # Input 'Isotherm model name' + '!'


###########################################################################




N_comp = Iso_para.N_comp
∆H = Iso_para.∆H
pr = zeros(N_comp); q⃰ = zeros(N_comp);
k = zeros(N_comp); D_ax = zeros(N_comp);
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
M = zeros(N_comp)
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
    @. r0[:,N_comp + i] = q⃰_init[i]
end
@. r0[:, 2*N_comp + 1] = T_init
@. r0[:, 2*N_comp + 2] = T_w_init



r_inf = zeros(N_cell + 1, 2 * N_comp + 3)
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
        #     c_ghost = r[1,i] + (u_feed * ∆z / D_ax[i]) * (c_feed[i] - r[1,i])
        #     r_inf[1,i] = 0.5 * (c_ghost + r[1,i])
        # end

        # Dirichlet boundary 
        r_inf[1,i] = r_feed[i]

        # Danckwerts boundary
        # c_ghost = r[1,i] + (u_feed * ∆z / D_ax[i]) * (c_feed[i] - r[1,i])
        # r_inf[1,i] = 0.5 * (c_ghost + r[1,i])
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


sheet_params = xf["Fit Parameters"]
fit_params = []
row = 2
while true
    #load the excel 
    try
        cell_value = sheet_params[row, 1]
        
       #check if missing/empty
        if ismissing(cell_value) || 
           (isa(cell_value, String) && isempty(strip(cell_value))) ||
           isnothing(cell_value)
            break
        end
        
        variable_name = string(sheet_params[row, 1])
        initial_val = Float64(sheet_params[row, 2])
        lower_bound = Float64(sheet_params[row, 3])
        upper_bound = Float64(sheet_params[row, 4])

        push!(fit_params, Dict(
            "variable" => variable_name,
            "initial" => initial_val,
            "lower" => lower_bound,
            "upper" => upper_bound
        ))
        
    catch BoundsError
        
        break
    end
    
    row += 1
end

p0 = [param["initial"] for param in fit_params]
lower = [param["lower"] for param in fit_params]
upper = [param["upper"] for param in fit_params]
var_names = [param["variable"] for param in fit_params]

function apply_parameters!(p::AbstractVector{<:Real})
    @assert length(p) == length(var_names)
    for (i, vname) in enumerate(var_names)
        if (m = match(r"^(\w+)\[(\d+)\]$", vname)) !== nothing
            arrsym = Symbol(m.captures[1])
            idx    = parse(Int, m.captures[2])
            arr = getfield(@__MODULE__, arrsym)
            @inbounds arr[idx] = p[i]
        else
            sy = Symbol(vname)
            @eval (@__MODULE__) $(sy) = $(p[i])
        end
    end
    return nothing
end

println("Parameters to fit:")
for param in fit_params
    println("  $(param["variable"]): $(param["initial"]) [$(param["lower"]), $(param["upper"])]")
end

function Breakthrough_fit!(dr, r, p, t)
    
    apply_parameters!(p)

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
        ΣHdq[j] = 0.0
        for i in 1 : N_comp
            
            dr[j,i] = -1/∆z * (r_inf[j+1,2*N_comp+3] * r_inf[j+1,i] - r_inf[j,2*N_comp+3] * r_inf[j,i]) -(1-ε_b)/ε_b * ρ_p * dr[j,N_comp+i] +
                         D_ax[i] * 1/∆z * (r_inf[j+1, N_comp+i] - r_inf[j,N_comp+i])

            dr[j,N_comp+i] = k[i] * (q⃰_im[j,i] - r[j,N_comp+i])

            ΣHdq[j] = ΣHdq[j] + ∆H[i] * dr[j,N_comp+i]
        end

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
prob_fit = ODEProblem(Breakthrough_fit!, r0, tspan, p0)

# solve(prob_fit)
conc_data = Dict()
temp_data = Dict()
const STOPPING = Ref(false)
println("Reading concentration data...")
if "Concentration Data" in XLSX.sheetnames(xf)
    sheet_conc = xf["Concentration Data"]
    
    for comp in 1 : N_comp
        base_col = (comp -1) * 3 + 1
        t_col = base_col
        c_c0_col = base_col + 1 
        y_col = base_col + 2 

        println("  Debug: Component $comp - checking columns: t=$t_col, c_c0=$c_c0_col, y=$y_col")

        # check if have data
        time_data = []
        c_c0_data = []
        y_data = []

        row = 4 
        while true
            try
                t_val = sheet_conc[row, t_col]
                
                
                if row <= 7  
                    println("    Debug: Row $row, t_val = $t_val (type: $(typeof(t_val)))")
                end
                    
                if ismissing(t_val) || 
                    (isa(t_val, String) && isempty(strip(t_val))) ||
                    (isa(t_val, Number) && isnan(t_val))
                    if row <= 7
                        println("    Debug: Breaking at row $row because t_val is empty/missing")
                    end
                    break
                end
                
                push!(time_data, Float64(t_val))

                try
                    c_c0_val = sheet_conc[row, c_c0_col]
                    if !ismissing(c_c0_val) && 
                        !(isa(c_c0_val, String) && isempty(strip(c_c0_val)))
                        push!(c_c0_data, Float64(c_c0_val))
                    else
                        push!(c_c0_data, NaN)
                    end
                catch
                    push!(c_c0_data, NaN)
                end
                try
                    y_val = sheet_conc[row, y_col]
                    if !ismissing(y_val) && 
                        !(isa(y_val, String) && isempty(strip(y_val)))
                        push!(y_data, Float64(y_val))
                    else
                        push!(y_data, NaN)
                    end
                catch
                    push!(y_data, NaN)
                end
                    
                row += 1
                
            catch BoundsError
                println("    Debug: BoundsError at row $row")
                break
            end
        end

        println("  Debug: Component $comp collected $(length(time_data)) time points")

        if !isempty(time_data)
            conc_data[comp] = Dict(
                "time" => time_data,
                "c_c0" => c_c0_data,
                "y" => y_data
            )
                
            n_c_c0 = sum(.!isnan.(c_c0_data))
            n_y = sum(.!isnan.(y_data))
            println("  Component $comp: $(length(time_data)) time points, $n_c_c0 C/C0 values, $n_y y values")
        else
            println("  Component $comp: No data found")
        end
    end 
else
     println("  Warning: 'Concentration Data' sheet not found")
end

println("Reading temperature data...")
if "Temperature Data" in XLSX.sheetnames(xf)
    sheet_temp = xf["Temperature Data"]
    
    pos_idx = 1
    col = 1  
    
    while true
        
        if col > 100
            break
        end
        
        z_frac_val = nothing
        try
            z_frac_val = sheet_temp[3, col] 
        catch BoundsError
            break
        end
        
        if ismissing(z_frac_val) || 
           (isa(z_frac_val, String) && isempty(strip(z_frac_val))) ||
           (isa(z_frac_val, Number) && isnan(z_frac_val))
            break
        end
        
        z_frac = Float64(z_frac_val)
        println("  Reading position $pos_idx: z_frac = $z_frac")
        
        t_col = col + 1  
        T_col = col + 2  
        
        time_data = []
        temp_data_vals = []
        
        row = 3 
        while true

            t_val = nothing
            try
                t_val = sheet_temp[row, t_col]
            catch BoundsError
                break
            end

            if ismissing(t_val) || 
               (isa(t_val, String) && isempty(strip(t_val))) ||
               (isa(t_val, Number) && isnan(t_val))
                break
            end
            
            T_val = nothing
            try
                T_val = sheet_temp[row, T_col]
            catch BoundsError
                break
            end
            
            if ismissing(T_val) || 
               (isa(T_val, String) && isempty(strip(T_val))) ||
               (isa(T_val, Number) && isnan(T_val))
                break
            end
            push!(time_data, Float64(t_val))
            push!(temp_data_vals, Float64(T_val))
            
            row += 1
        end
        if !isempty(time_data)
            temp_data[pos_idx] = Dict(
                "z_frac" => z_frac,
                "time" => time_data,
                "temperature" => temp_data_vals
            )
            
            println("  Position $pos_idx: z_frac = $z_frac ($(round(z_frac*L, digits=3)) m), $(length(time_data)) time points")
            pos_idx += 1
        else
            println("  Position at z_frac = $z_frac: No data found")
        end
        
        col += 3  
    end
    
else
    println("  Warning: 'Temperature Data' sheet not found")
end


println("\n=== Data Reading Summary ===")
println("Concentration data: $(length(conc_data)) components with data")
println("Temperature data: $(length(temp_data)) positions with data")

function prepare_loss_function(conc_data, temp_data)
    loss_components = []
    
   
    for (comp_num, data) in conc_data
        time_exp = data["time"]
        c_c0_exp = data["c_c0"] 
        y_exp = data["y"]
        
     
        c_c0_indices = findall(.!isnan.(c_c0_exp))
        if !isempty(c_c0_indices)
            push!(loss_components, Dict(
                "type" => "c_c0",
                "comp_num" => comp_num,
                "times" => time_exp[c_c0_indices],
                "values" => c_c0_exp[c_c0_indices]
            ))
            println("Found C/C0 data for component $comp_num: $(length(c_c0_indices)) points")
        end
        
   
        y_indices = findall(.!isnan.(y_exp))
        if !isempty(y_indices)
            push!(loss_components, Dict(
                "type" => "y",
                "comp_num" => comp_num,
                "times" => time_exp[y_indices],
                "values" => y_exp[y_indices]
            ))
            println("Found y data for component $comp_num: $(length(y_indices)) points")
        end
    end
    

    if !isempty(temp_data)
      
        z_mesh = collect(range(∆z/2, L - ∆z/2, length=N_cell))
        
        for (pos_num, data) in temp_data
            z_frac = data["z_frac"]
            z_actual = z_frac * L
            
            push!(loss_components, Dict(
                "type" => "temperature",
                "z_frac" => z_frac,
                "z_actual" => z_actual,
                "z_mesh" => z_mesh, 
                "times" => data["time"],
                "values" => data["temperature"]
            ))
            println("Found temperature data at z_frac = $z_frac: $(length(data["time"])) points")
        end
    end
    
    return loss_components
end

function calculate_loss_fast!(p, loss_components)
    # 更新参数
    # eval(Meta.parse(assignment_code))
    apply_parameters!(p)
    # 求解ODE
    sol = solve(prob_fit, Midpoint(), p = p)
    
    total_loss = 0.0
    
    # 遍历预处理的loss组件
    for component in loss_components
        if component["type"] == "c_c0"
            # C/C0 loss: Σ((c_exp - c_sim) / c_exp)^2
            comp_num = component["comp_num"]
            times = component["times"]
            values = component["values"]
            
            for i in 1:length(times)
                sol_at_t = sol(times[i])
                c_sim = sol_at_t[end, comp_num]
                c_c0_sim = c_sim / c_feed[comp_num]
                
                relative_error = (values[i] - c_c0_sim)
                total_loss += relative_error^2
            end
            
        elseif component["type"] == "y"
            # y loss: Σ(y_exp - y_sim)^2
            comp_num = component["comp_num"]
            times = component["times"]
            values = component["values"]
            
            for i in 1:length(times)
                sol_at_t = sol(times[i])
                c_total = sum(sol_at_t[end, 1:N_comp])
                y_sim = sol_at_t[end, comp_num] / c_total
                
                absolute_error = values[i] - y_sim
                total_loss += absolute_error^2
            end
            
        elseif component["type"] == "temperature"
            # 温度 loss: Σ((T_exp - T_sim) / T_exp)^2
            times = component["times"]
            values = component["values"]
            z_mesh = component["z_mesh"]
            z_actual = component["z_actual"]
            
            for i in 1:length(times)
                sol_at_t = sol(times[i])
                T_mesh_t = sol_at_t[:, 2*N_comp+1]
                
    
                T_sim = interpolate_temperature_fast(T_mesh_t, z_mesh, z_actual)
                
                relative_error = (values[i] - T_sim) / values[i]
                total_loss += relative_error^2
            end
        end
    end
    
    return total_loss
end

function interpolate_temperature_fast(T_mesh, z_mesh, z_target)
    if z_target <= z_mesh[1]
        return T_mesh[1]
    elseif z_target >= z_mesh[end]
        return T_mesh[end]
    end
    
   
    i = searchsortedfirst(z_mesh, z_target)
    if i > 1
        i -= 1
    end
    
    if i < length(z_mesh)
        frac = (z_target - z_mesh[i]) / (z_mesh[i+1] - z_mesh[i])
        return T_mesh[i] + frac * (T_mesh[i+1] - T_mesh[i])
    else
        return T_mesh[end]
    end
end

println("Preprocessing experimental data for optimization...")
loss_components = prepare_loss_function(conc_data, temp_data)

function loss_function!(p)
    return calculate_loss_fast!(p, loss_components)
end

mutable struct OptimizationMonitor
    iteration::Int
    loss_history::Vector{Float64}
    param_history::Matrix{Float64}
    current_params::Vector{Float64}
    current_loss::Float64
    
    function OptimizationMonitor(n_params)
        new(0, Float64[], zeros(0, n_params), zeros(n_params), Inf)
    end
end

monitor = OptimizationMonitor(length(fit_params))
function create_monitoring_figure(loss_components, has_temp_data)

    if has_temp_data
        fig = Figure(size=(1400, 1000))
        
 
        ax_breakthrough = Axis(fig[1, 1], 
                              title="Breakthrough Curves",
                              xlabel="Time [s]", 
                              ylabel="C/C₀ [-] or y [-]")
        
        ax_temperature = Axis(fig[1, 2],
                             title="Temperature Profiles", 
                             xlabel="Time [s]",
                             ylabel="Temperature [K]")
        
  
        ax_params = Axis(fig[2, 1:2],
                        title="Parameters & Loss Evolution",
                        xlabel="Iteration",
                        ylabel="")
        
        return fig, ax_breakthrough, ax_temperature, ax_params
    else
        fig = Figure(size=(1000, 800))
        
   
        ax_breakthrough = Axis(fig[1, 1],
                              title="Breakthrough Curves",
                              xlabel="Time [s]",
                              ylabel="C/C₀ [-] or y [-]")
    
        ax_params = Axis(fig[2, 1],
                        title="Parameters & Loss Evolution", 
                        xlabel="Iteration",
                        ylabel="")
        
        return fig, ax_breakthrough, nothing, ax_params
    end
end

function update_monitoring_figure!(fig, ax_breakthrough, ax_temperature, ax_params, 
                                  loss_components, has_temp_data)
    
    empty!(ax_breakthrough)
    if has_temp_data
        empty!(ax_temperature)
    end
    empty!(ax_params)
    

    current_p = monitor.current_params
    

    apply_parameters!(current_p)
    sol = solve(prob_fit, Midpoint(), p = current_p)
    

    plot_breakthrough_curves!(ax_breakthrough, sol, loss_components)

    if has_temp_data
        plot_temperature_profiles!(ax_temperature, sol, loss_components)
    end

    plot_parameters_and_loss!(ax_params)

    fig[0, :] = Label(fig, "Iteration: $(monitor.iteration) | Loss: $(round(monitor.current_loss, digits=6))", 
                     fontsize=16, font="bold")

    # save("optimization_progress_iter_$(monitor.iteration).png", fig)
    display(fig)
end

function plot_breakthrough_curves!(ax, sol, loss_components)
    colors = [:red, :blue, :green, :orange, :purple, :brown]
    
    for component in loss_components
        if component["type"] in ["c_c0", "y"]
            comp_num = component["comp_num"]
            times_exp = component["times"]
            values_exp = component["values"]
            
            if component["type"] == "c_c0"
                scatter!(ax, times_exp, values_exp, 
                        color=colors[comp_num], markersize=8,
                        label="Comp $comp_num C/C₀ (exp)")
                

                t_sim = range(0, sol.t[end], length=100)
                c_c0_sim = [sol(t)[end, comp_num] / c_feed[comp_num] for t in t_sim]
                lines!(ax, t_sim, c_c0_sim, 
                      color=colors[comp_num], linewidth=2,
                      label="Comp $comp_num C/C₀ (sim)")
                
            elseif component["type"] == "y"
                scatter!(ax, times_exp, values_exp,
                        color=colors[comp_num], marker=:diamond, markersize=8,
                        label="Comp $comp_num y (exp)")

                t_sim = range(0, sol.t[end], length=100)
                y_sim = [sol(t)[end, comp_num] / sum(sol(t)[end, 1:N_comp]) for t in t_sim]
                lines!(ax, t_sim, y_sim,
                      color=colors[comp_num], linestyle=:dash, linewidth=2,
                      label="Comp $comp_num y (sim)")
            end
        end
    end
    
    axislegend(ax, position=:rb)
end

function plot_temperature_profiles!(ax, sol, loss_components)
    colors = [:red, :blue, :green, :orange, :purple, :brown]
    z_mesh = collect(range(∆z/2, L - ∆z/2, length=N_cell))
    
    pos_idx = 1
    for component in loss_components
        if component["type"] == "temperature"
            times_exp = component["times"]
            T_exp = component["values"]
            z_actual = component["z_actual"]
            
      
            scatter!(ax, times_exp, T_exp,
                    color=colors[pos_idx], markersize=8,
                    label="z=$(round(z_actual, digits=3))m (exp)")
   
            t_sim = range(0, sol.t[end], length=100)
            T_sim = []
            for t in t_sim
                T_mesh_t = sol(t)[:, 2*N_comp+1]
                T_interp = interpolate_temperature_fast(T_mesh_t, z_mesh, z_actual)
                push!(T_sim, T_interp)
            end
            
            lines!(ax, t_sim, T_sim,
                  color=colors[pos_idx], linewidth=2,
                  label="z=$(round(z_actual, digits=3))m (sim)")
            
            pos_idx += 1
        end
    end
    
    axislegend(ax, position=:rb)
end

function plot_parameters_and_loss!(ax)
    if monitor.iteration < 2
        return
    end
    
    iterations = 1:monitor.iteration
    
    # Left axis: Loss (log scale)
    loss_line = lines!(ax, iterations, monitor.loss_history,
                      color=:red, linewidth=3, label="Loss")
    ax.yscale = log10
    ax.ylabel = "Loss (log scale)"
    ax.yaxisposition = :left

    param_text = "Current Parameters: "
    for (i, param) in enumerate(fit_params)
        current_val = monitor.current_params[i]
        param_text *= "$(param["variable"])=$(round(current_val, digits=6))  "
    end
    
    text!(ax, 0.02, 0.95, text=param_text, space=:relative, 
          fontsize=12, color=:black, align=(:left, :top))
    

    loss_text = "Loss History: Current=$(round(monitor.current_loss, digits=8))"
    if length(monitor.loss_history) > 1
        improvement = (monitor.loss_history[1] - monitor.current_loss) / monitor.loss_history[1] * 100
        loss_text *= "  Improvement=$(round(improvement, digits=2))%"
    end
    
    text!(ax, 0.02, 0.85, text=loss_text, space=:relative,
          fontsize=12, color=:red, align=(:left, :top))
end

function loss_function_with_monitoring!(p)
    monitor.iteration += 1
    current_loss = calculate_loss_fast!(p, loss_components)

    monitor.current_params = copy(p)
    monitor.current_loss = current_loss
    push!(monitor.loss_history, current_loss)
    monitor.param_history = vcat(monitor.param_history, p')

    opt_state.current_params = copy(p)
    opt_state.current_loss = current_loss
    opt_state.current_iteration = monitor.iteration

    if current_loss < opt_state.best_loss
        opt_state.best_loss = current_loss
        opt_state.best_params = copy(p)
    end
    

    update_frequency = 5
    if monitor.iteration % update_frequency == 0
        try
      
            has_temp_data = any(comp["type"] == "temperature" for comp in loss_components)
            fig, ax_breakthrough, ax_temperature, ax_params = 
            create_monitoring_figure(loss_components, has_temp_data)
            update_monitoring_figure!(fig, ax_breakthrough, ax_temperature, ax_params,
                                     loss_components, has_temp_data)
            
            println("Iteration $(monitor.iteration) | Current Loss: $(current_loss) | Best Loss: $(opt_state.best_loss)")
            println("Press Ctrl+C to stop optimization and compare current vs best results")
            
        catch e
            if e isa InterruptException
                rethrow()
            else
                @warn "Monitoring update failed (non-fatal)" exception=(e, catch_backtrace())
            end
        end
    end
    
    return current_loss
end

mutable struct OptimizationState
    should_stop::Bool
    best_params::Vector{Float64}
    best_loss::Float64
    current_params::Vector{Float64}  
    current_loss::Float64          
    current_iteration::Int        
    
    OptimizationState() = new(false, Float64[], Inf, Float64[], Inf, 0)
end

global opt_state = OptimizationState()

function show_interrupt_results()
   
    println("OPTIMIZATION INTERRUPTED BY USER")


    if opt_state.current_iteration == 0 || isempty(opt_state.current_params)
        println("Optimization was stopped before any iterations completed.")
        println("No results to display.")
        println("Try running the optimization again and let it run for a few iterations before stopping.")
        return
    end
    

    println("CURRENT ITERATION (when stopped):")
    println("  Iteration: $(opt_state.current_iteration)")
    println("  Loss: $(opt_state.current_loss)")
    println("  Parameters:")
    for (i, param) in enumerate(fit_params)
        if i <= length(opt_state.current_params)
            println("    $(param["variable"]): $(round(opt_state.current_params[i], digits=6))")
        end
    end
    
    println()
    

    if isempty(opt_state.best_params)
        println("No best parameters found yet.")
        return
    end
    
    println("BEST LOSS FOUND:")
    println("  Loss: $(opt_state.best_loss)")
    println("  Parameters:")
    for (i, param) in enumerate(fit_params)
        if i <= length(opt_state.best_params)
            println("    $(param["variable"]): $(round(opt_state.best_params[i], digits=6))")
        end
    end
    

    if opt_state.best_loss != opt_state.current_loss
        improvement = (opt_state.current_loss - opt_state.best_loss) / opt_state.current_loss * 100
        println()
        println("NOTE: Best loss is $(round(improvement, digits=2))% better than current.")
        println("However, current results might look visually better in the plots!")
    else
        println()
        println("Current iteration has the best loss found!")
    end
    
    println()
    println("AVAILABLE RESULTS:")
    println("1. Current iteration plot: Already displayed above (you can scroll up)")
    println("2. Best loss comparison plot: Will be generated below")
    println("="^80)
end

function create_comparison_plots()
 
    if monitor.iteration == 0 || isempty(monitor.current_params)
        println("No valid data to create comparison plots.")
        println("The optimization was stopped too early.")
        return
    end
    
    println("Generating comparison plots...")
    
  
    has_temp_data = any(comp["type"] == "temperature" for comp in loss_components)
    
    try
       
        println("Creating CURRENT ITERATION plot...")
        temp_params = copy(monitor.current_params)
        
        apply_parameters!(temp_params)
        sol_current = solve(prob_fit, Midpoint(), p = temp_params)
        
        fig_current, ax_b_curr, ax_t_curr, ax_p_curr = create_monitoring_figure(loss_components, has_temp_data)
        fig_current[0, :] = Label(fig_current, 
            "CURRENT ITERATION: $(opt_state.current_iteration) | Loss: $(round(opt_state.current_loss, digits=8))", 
            fontsize=16, font="bold", color=:blue)
        
        update_monitoring_figure_with_solution!(fig_current, ax_b_curr, ax_t_curr, ax_p_curr, 
                                              sol_current, loss_components, has_temp_data)
        
     
        if !isempty(opt_state.best_params)
            println("Creating BEST LOSS plot...")
            old_params = copy(monitor.current_params)
            old_loss = monitor.current_loss
            
            monitor.current_params = copy(opt_state.best_params)
            monitor.current_loss = opt_state.best_loss
            
            
            apply_parameters!(opt_state.best_params)
            sol_best = solve(prob_fit, Midpoint(), p = opt_state.best_params)
            
            fig_best, ax_b_best, ax_t_best, ax_p_best = create_monitoring_figure(loss_components, has_temp_data)
            fig_best[0, :] = Label(fig_best, 
                "BEST LOSS FOUND | Loss: $(round(opt_state.best_loss, digits=8))", 
                fontsize=16, font="bold", color=:red)
            
            update_monitoring_figure_with_solution!(fig_best, ax_b_best, ax_t_best, ax_p_best, 
                                                  sol_best, loss_components, has_temp_data)
            
        
            monitor.current_params = old_params
            monitor.current_loss = old_loss
            
            println("\nGenerated two comparison plots:")
            println("1. CURRENT ITERATION plot (blue title) - what you saw when you pressed Ctrl+C")
            println("2. BEST LOSS plot (red title) - parameters that achieved minimum loss")
        else
            println("\nGenerated one plot:")
            println("1. CURRENT ITERATION plot (blue title) - what you saw when you pressed Ctrl+C")
            println("No best loss plot available (optimization stopped too early)")
        end
        
        println("\nYou can scroll through the plots in VSCode to compare them!")
        println("Choose the parameters from whichever plot looks better to you.")
        
    catch e
        println("Error creating comparison plots: $e")
        println("This might be because the optimization was stopped too early.")
    end
end

function update_monitoring_figure_with_solution!(fig, ax_breakthrough, ax_temperature, ax_params, 
                                               sol, loss_components, has_temp_data)
    

    empty!(ax_breakthrough)
    if has_temp_data
        empty!(ax_temperature)
    end
    empty!(ax_params)
    

    plot_breakthrough_curves!(ax_breakthrough, sol, loss_components)
    
  
    if has_temp_data
        plot_temperature_profiles!(ax_temperature, sol, loss_components)
    end
    
    plot_parameters_and_loss!(ax_params)
    
  
    display(fig)
end

function run_optimization_with_interrupt()

    global opt_state = OptimizationState()
    global monitor = OptimizationMonitor(length(fit_params))


    try
        println("Starting optimization...")
        println("All plots will be displayed in VSCode.")
        println("Press Ctrl+C at any time to stop and compare current vs best results")
        println("You can scroll through all generated plots to choose the best one!")
        
        fit_res = Evolutionary.optimize(loss_function_with_monitoring!, 
                                       BoxConstraints(lower, upper), 
                                       p0, CMAES(),
                                       Evolutionary.Options(show_trace=true
                                                        #    abstol=abstol,
                                                        #    time_limit=Opt_tl
                                                           ))
        
        println("Optimization completed normally!")
        return fit_res
        
    catch e
        if e isa InterruptException
            STOPPING[] = true 
            show_interrupt_results()
            create_comparison_plots()
            return nothing
        else 
            @error "Optimization aborted by an error" exception=(e, catch_backtrace())
            rethrow()
        end 
    end
end

result = run_optimization_with_interrupt()
