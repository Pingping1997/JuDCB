include("Isotherm.jl")

using .Isotherm
using CairoMakie
using XLSX
using DifferentialEquations
using Evolutionary

const R_universal = 8.31446261815324
Z = 1.0
R = Z * R_universal

############################ Input ##########################################


Iso_para = Toth_I!()
Iso_model! = Toth!


###########################################################################

N_comp = Iso_para.N_comp

pr = zeros(N_comp); q⃰ = zeros(N_comp);
k = zeros(N_comp); D_ax = zeros(N_comp)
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
c_init = zeros(N_comp); c_init = pr_init ./ R / T_init
sheet6 = xf["Simulation Parameters"]
N_cell::Int64 = sheet6[2,2]
t_sav::Float64 = sheet6[4,2]
∆z = L / N_cell
r0 = zeros(N_cell, 2 * N_comp)
for i in 1 : N_comp
    ## 1:N_comp for concentration [mol/m³]
    @. r0[:,i] = c_init[i]

    ## N_comp + 1 : 2 * N_comp for solid phase concentration / adsorb amount [mol/kg]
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

sheet_params = xf["Fit Parameters"]
fit_params = []
row = 2
while true
    try
        cell_value = sheet_params[row, 1]
        if ismissing(cell_value) ||
           (isa(cell_value, String) && isempty(strip(cell_value))) ||
           isnothing(cell_value)
            break
        end

        variable_name = string(sheet_params[row, 1])
        initial_val   = Float64(sheet_params[row, 2])
        lower_bound   = Float64(sheet_params[row, 3])
        upper_bound   = Float64(sheet_params[row, 4])

        push!(fit_params, Dict(
            "variable" => variable_name,
            "initial"  => initial_val,
            "lower"    => lower_bound,
            "upper"    => upper_bound
        ))
    catch BoundsError
        break
    end
    row += 1
end
p0     = [param["initial"] for param in fit_params]
lower  = [param["lower"]   for param in fit_params]
upper  = [param["upper"]   for param in fit_params]
var_names = [param["variable"] for param in fit_params]

println("Parameters to fit:")
for param in fit_params
    println("  $(param["variable"]): $(param["initial"]) [$(param["lower"]), $(param["upper"])]")
end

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

function Breakthrough_fit!(dr, r, p, t)

    apply_parameters!(p)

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

        Toth!(pr, T_feed, q⃰, Iso_para)
        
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
prob_fit = ODEProblem(Breakthrough_fit!, r0, tspan, p0)

conc_data = Dict()
println("Reading concentration data (isothermal)...")

if "Concentration Data" in XLSX.sheetnames(xf)
    sheet_conc = xf["Concentration Data"]

    for comp in 1:N_comp
        base_col  = (comp - 1) * 3 + 1
        t_col     = base_col
        c_c0_col  = base_col + 1
        y_col     = base_col + 2

        time_data = Float64[]
        c_c0_data = Float64[]
        y_data    = Float64[]

        row = 4
        while true
            t_val = try
                sheet_conc[row, t_col]
            catch
                break
            end
            if ismissing(t_val) || (isa(t_val, String) && isempty(strip(t_val))) ||
               (isa(t_val, Number) && isnan(t_val))
                break
            end
            push!(time_data, Float64(t_val))

            # C/C0
            c_val = try
                sheet_conc[row, c_c0_col]
            catch
                NaN
            end
            push!(c_c0_data, (ismissing(c_val) || (isa(c_val, String) && isempty(strip(c_val)))) ? NaN : Float64(c_val))

            # y
            yv = try
                sheet_conc[row, y_col]
            catch
                NaN
            end
            push!(y_data, (ismissing(yv) || (isa(yv, String) && isempty(strip(yv)))) ? NaN : Float64(yv))

            row += 1
        end

        if !isempty(time_data)
            conc_data[comp] = Dict(
                "time"  => time_data,
                "c_c0"  => c_c0_data,
                "y"     => y_data
            )
            n1 = sum(.!isnan.(c_c0_data))
            n2 = sum(.!isnan.(y_data))
            println("  Component $comp: $(length(time_data)) time points, $n1 C/C0 values, $n2 y values")
        else
            println("  Component $comp: No data found")
        end
    end
else
    println("  Warning: 'Concentration Data' sheet not found")
end

println("\n=== Data Reading Summary (isothermal) ===")
println("Concentration data: $(length(conc_data)) components with data")

function prepare_loss_components_isothermal(conc_data::Dict)
    loss_components = Vector{Dict{String,Any}}()

    for (comp_num, data) in conc_data
        time_exp = data["time"]
        c_c0_exp = data["c_c0"]
        y_exp    = data["y"]

        idx1 = findall(.!isnan.(c_c0_exp))
        if !isempty(idx1)
            push!(loss_components, Dict(
                "type"     => "c_c0",
                "comp_num" => comp_num,
                "times"    => time_exp[idx1],
                "values"   => c_c0_exp[idx1]
            ))
        end

        idx2 = findall(.!isnan.(y_exp))
        if !isempty(idx2)
            push!(loss_components, Dict(
                "type"     => "y",
                "comp_num" => comp_num,
                "times"    => time_exp[idx2],
                "values"   => y_exp[idx2]
            ))
        end
    end

    return loss_components
end

println("Preprocessing experimental data for optimization (isothermal)...")
loss_components = prepare_loss_components_isothermal(conc_data)

function calculate_loss_fast!(p, loss_components)

    apply_parameters!(p)


    sol = solve(prob_fit, Midpoint(); p=p)

    total_loss = 0.0
    for component in loss_components
        comp_num = get(component, "comp_num", nothing)
        times    = component["times"]
        values   = component["values"]

        if component["type"] == "c_c0"
            for i in eachindex(times)
                sol_t  = sol(times[i])
                c_sim  = sol_t[end, comp_num]
                c_c0_s = c_sim / c_feed[comp_num]
                relerr = (values[i] - c_c0_s)
                total_loss += relerr^2
            end

        elseif component["type"] == "y"
            for i in eachindex(times)
                sol_t   = sol(times[i])
                c_tot   = sum(sol_t[end, 1:N_comp])
                y_sim   = sol_t[end, comp_num] / c_tot
                abserr  = values[i] - y_sim
                total_loss += abserr^2
            end
        end
    end

    return total_loss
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
const STOPPING = Ref(false)

function create_monitoring_figure_isothermal()
    fig = Figure(size = (1200, 600))  # 注意用 size= 而不是 resolution

    ax_left  = Axis(fig[1, 1];
        title = "Breakthrough Curves",
        xlabel = "Time [s]",
        ylabel = "C/C₀ [-] or y [-]"
    )

    ax_right = Axis(fig[1, 2];
        title = "Parameters & Loss",
        xlabel = "Iteration",
        ylabel = ""
    )

    return fig, ax_left, ax_right
end

function plot_breakthrough_curves!(ax, sol, loss_components)
    colors = [:red, :blue, :green, :orange, :purple, :brown]

    for comp in loss_components
        if comp["type"] in ["c_c0", "y"]
            comp_num = comp["comp_num"]
            t_exp    = comp["times"]
            v_exp    = comp["values"]

            if comp["type"] == "c_c0"
                scatter!(ax, t_exp, v_exp; color=colors[comp_num], markersize=8,
                         label="Comp $comp_num C/C₀ (exp)")
                t_sim = range(0, sol.t[end], length=100)
                ccs   = [sol(t)[end, comp_num] / c_feed[comp_num] for t in t_sim]
                lines!(ax, t_sim, ccs; color=colors[comp_num], linewidth=2,
                       label="Comp $comp_num C/C₀ (sim)")

            elseif comp["type"] == "y"
                scatter!(ax, t_exp, v_exp; color=colors[comp_num], marker=:diamond,
                         markersize=8, label="Comp $comp_num y (exp)")
                t_sim = range(0, sol.t[end], length=100)
                ys    = [let st = sol(t); st[end, comp_num] / sum(st[end, 1:N_comp]) end for t in t_sim]
                lines!(ax, t_sim, ys; color=colors[comp_num], linestyle=:dash, linewidth=2,
                       label="Comp $comp_num y (sim)")
            end
        end
    end

    axislegend(ax, position = :rb)
end

function plot_parameters_and_loss!(ax)
    if monitor.iteration < 2
        return
    end

    its = 1:monitor.iteration
    lines!(ax, its, monitor.loss_history; color=:red, linewidth=3, label="Loss")
    ax.yscale = log10
    ax.ylabel = "Loss (log scale)"
    ax.yaxisposition = :left

    # 文本：当前参数
    param_text = "Current Parameters: "
    for (i, param) in enumerate(fit_params)
        v = monitor.current_params[i]
        param_text *= "$(param["variable"])=$(round(v, digits=6))  "
    end
    text!(ax, 0.02, 0.95; text=param_text, space=:relative, fontsize=12,
          color=:black, align=(:left, :top))

    loss_text = "Loss: $(round(monitor.current_loss, digits=8))"
    if length(monitor.loss_history) > 1
        improvement = (monitor.loss_history[1] - monitor.current_loss) / monitor.loss_history[1] * 100
        loss_text *= "  Improvement=$(round(improvement, digits=2))%"
    end
    text!(ax, 0.02, 0.87; text=loss_text, space=:relative, fontsize=12,
          color=:red, align=(:left, :top))
end

function update_monitoring_figure_isothermal!(fig, ax_left, ax_right)
    empty!(ax_left); empty!(ax_right)

    current_p = monitor.current_params
    apply_parameters!(current_p)
    sol = solve(prob_fit, Midpoint(); p=current_p)

    plot_breakthrough_curves!(ax_left, sol, loss_components)
    plot_parameters_and_loss!(ax_right)

    fig[0, :] = Label(fig, "Iteration: $(monitor.iteration) | Loss: $(round(monitor.current_loss, digits=6))",
                      fontsize=16, font="bold")
    display(fig)
end

function loss_function_with_monitoring!(p)
    monitor.iteration += 1
    current_loss = calculate_loss_fast!(p, loss_components)

    monitor.current_params = copy(p)
    monitor.current_loss   = current_loss
    push!(monitor.loss_history, current_loss)
    monitor.param_history = vcat(monitor.param_history, p')

    opt_state.current_params = copy(p)
    opt_state.current_loss   = current_loss
    opt_state.current_iteration = monitor.iteration

    if current_loss < opt_state.best_loss
        opt_state.best_loss  = current_loss
        opt_state.best_params = copy(p)
    end

    update_frequency = 2
    if monitor.iteration % update_frequency == 0 && !STOPPING[]
        try
            fig, ax_left, ax_right = create_monitoring_figure_isothermal()
            update_monitoring_figure_isothermal!(fig, ax_left, ax_right)
            println("Iteration $(monitor.iteration) | Current Loss: $(monitor.current_loss) | Best Loss: $(opt_state.best_loss)")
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

function show_interrupt_results_isothermal()
    println("\n" * "="^66)
    println("OPTIMIZATION INTERRUPTED BY USER")
    println("="^66)

    if opt_state.current_iteration == 0 || isempty(opt_state.current_params)
        println("Optimization was stopped before any iterations completed.")
        println("No results to display.")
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
    else
        println()
        println("Current iteration has the best loss found!")
    end

    println()
    println("AVAILABLE RESULTS:")
    println("1. Current iteration plot: Already displayed above (scroll up)")
    println("2. Best loss comparison plot: Will be generated below")
    println("="^66)
end

function create_comparison_plots_isothermal()
    if monitor.iteration == 0 || isempty(monitor.current_params)
        println("No valid data to create comparison plots.")
        return
    end

    println("Generating comparison plots...")

    try
        
        println("Creating CURRENT ITERATION plot...")
        p_curr = copy(monitor.current_params)
        apply_parameters!(p_curr)
        sol_curr = solve(prob_fit, Midpoint(); p=p_curr)

        fig1, axL1, axR1 = create_monitoring_figure_isothermal()
        fig1[0, :] = Label(fig1,
            "CURRENT ITERATION: $(opt_state.current_iteration) | Loss: $(round(opt_state.current_loss, digits=8))",
            fontsize=16, font="bold", color=:blue)
        empty!(axL1); empty!(axR1)
        plot_breakthrough_curves!(axL1, sol_curr, loss_components)
        plot_parameters_and_loss!(axR1)
        display(fig1)

        
        if !isempty(opt_state.best_params)
            println("Creating BEST LOSS plot...")
            p_best = copy(opt_state.best_params)
            apply_parameters!(p_best)
            sol_best = solve(prob_fit, Midpoint(); p=p_best)

            old_params, old_loss = monitor.current_params, monitor.current_loss
            monitor.current_params, monitor.current_loss = p_best, opt_state.best_loss

            fig2, axL2, axR2 = create_monitoring_figure_isothermal()
            fig2[0, :] = Label(fig2,
                "BEST LOSS FOUND | Loss: $(round(opt_state.best_loss, digits=8))",
                fontsize=16, font="bold", color=:red)
            empty!(axL2); empty!(axR2)
            plot_breakthrough_curves!(axL2, sol_best, loss_components)
            plot_parameters_and_loss!(axR2)
            display(fig2)

            
            monitor.current_params, monitor.current_loss = old_params, old_loss
        end

        println("\nComparison plots generated.")
    catch e
        println("Error creating comparison plots: $e")
    end
end

function run_optimization_with_interrupt_isothermal()
    global opt_state = OptimizationState()
    global monitor   = OptimizationMonitor(length(fit_params))
    STOPPING[] = false

    try
        println("Starting optimization (isothermal)...")
        println("Press Ctrl+C at any time to stop and compare current vs best results")

        fit_res = Evolutionary.optimize(
            loss_function_with_monitoring!,
            BoxConstraints(lower, upper),
            p0, CMAES(),
            Evolutionary.Options(show_trace = true)
        )

        println("Optimization completed normally!")
        return fit_res
    catch e
        if e isa InterruptException
            STOPPING[] = true
            show_interrupt_results_isothermal()
            create_comparison_plots_isothermal()
            return nothing
        else
            @error "Optimization aborted by an error" exception=(e, catch_backtrace())
            rethrow()
        end
    end
end

result = run_optimization_with_interrupt_isothermal()
# 
[0.04816283077156728, 0.0001]