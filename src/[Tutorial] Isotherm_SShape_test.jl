include("Isotherm.jl")
using .Isotherm
using CairoMakie

######################### Input ###########################################

Iso_para = SShape_I!()   # Input 'Isotherm modoel name' + '_I!()'
Iso_model! = SShape!     # Input 'Isotherm model name' + '!'
p_lb = 0.0                          # pressure lower bound [Pa]
p_ub = 100e3               # pressure upper bound [Pa]
T::Float64 = 40+273.15                    # Temperature [K]

###########################################################################

N_comp = Iso_para.N_comp
pr = zeros(N_comp); q⃰ = zeros(N_comp);


# Pressure Range and Step number
p_grid = LinRange(p_lb, p_ub, 1000)         # [Pa]

# Initialization the result equilibrium adsorption amount
q_matrix = zeros(N_comp, length(p_grid))      # [mol/kg]

# Generate the data matrix
for i in eachindex(p_grid)

    for j in 1 : N_comp

        @. pr = 0.0
        pr[j] = p_grid[i]
        Iso_model!(pr, T, q⃰, Iso_para)

        q_matrix[j,i] = q⃰[j]

    end
end

q_matrix[1,:]
Isotherm_figure = Figure(size = (400,300));
ax = Axis(Isotherm_figure[1,1],
            title = "Adsorption Isotherm at $(T) K",
            xlabel = "p  [Pa]",
            ylabel = "q⃰  [mol/kg]",
            xgridcolor = :transparent,
            ygridcolor = :transparent,
            xscale = log10
           )

xlims!(ax, 10,100e3)
ylims!(ax, 0.0,0.8/0.018015)
for i in 1 : N_comp
    lines!(p_grid, q_matrix[i,:], label = "$(Iso_para.Comp_name[i])")
end
leg = Legend(Isotherm_figure[1,2], ax)
Isotherm_figure
save("Figure 2 Isotherm test.png",Isotherm_figure)