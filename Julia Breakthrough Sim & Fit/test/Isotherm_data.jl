CO2_data = [190.80892233270606, 0.9749768580728002,
297.7843470990472, 1.249305742184002,
405.20768013377506, 1.5540923885454934,
557.7950968974887, 1.930036728478008,
693.5859535967036, 2.1638149840246053,
814.8197915733524, 2.407715966436741,
904.1028397384218, 2.4789632416614413,
1264.519693033533, 2.9873092657290456,
1295.8732718205981, 3.1193526232494255,
1369.852787482457, 3.149959688255845,
2101.3616411358953, 3.89256173668966,
2310.833407984712, 4.136641882409149,
2771.507062020364, 4.462450356833587,
3128.78855743677, 4.757592045149154,
3854.623906357312, 5.114395771745947,
4240.7208337065895, 5.36898683149691,
5083.310937919914, 5.665113918002927,
6148.138194631072, 6.073367374361731,
7092.627429902355, 6.298635372808983]

CO2_x = zeros(Int(length(CO2_data)/2))
CO2_y = zeros(Int(length(CO2_data)/2))

function transData(data, x, y)
    N = length(data)
    for i in 1 : Int(N/2)
        x[i] = data[2*i - 1] * 133.322
        y[i] = data[2*i]
    end
end


CH4_data = [482.2479022962764, 0.792827495595569,
899.8477111887485, 1.1896145002836755,
1316.5517035444475, 1.5254859804712,
1702.4993281375976, 1.7699244528053981,
2117.8595956881363, 2.0144226462420507,
2606.45286511989, 2.238764967601303,
3272.1192033204925, 2.5040759652423192,
3700.842067544567, 2.657230732479322,
4262.220430589148, 2.8309594195108847,
4912.135328018155, 3.0251724446833297,
5561.602317178776, 3.188927707605483,
6092.970826241453, 3.321986323867539,
6845.232762996806, 3.4757980232315098]

CH4_x = zeros(Int(length(CH4_data)/2))
CH4_y = zeros(Int(length(CH4_data)/2))

CO_data = [44.86547821672775, 0.050822658186270964,
163.7104720953148, 0.132282241930187,
311.81880617516185, 0.203648959359791,
549.2101884200786, 0.3462629520140945,
889.5458210158561, 0.48908596852697883,
1377.5418794230943, 0.6728179402191756,
1909.8062050225446, 0.8667920809818161,
2190.420735166771, 0.9485801307892148,
2603.989369643764, 1.0712472752247013]

CO_x = zeros(Int(length(CO_data)/2))
CO_y = zeros(Int(length(CO_data)/2))

H2_data = [676.9386962883334, 0.031801487055451716,
676.9386962883334, 0.031801487055451716,
1088.8650004479084, 0.04279016990653606,
1353.5787870644092, 0.04332765982860032,
2045.5224103436951, 0.0954940428200306,
2383.767804353669, 0.09618083549822298,
3311.1618740481945, 0.15897757472603047,
4503.120427603094, 0.2121592164591366,
6901.594553435456, 0.30839977305981137,
9344.336946460033, 0.4148824987309272
]

H2_x = zeros(Int(length(H2_data)/2))
H2_y = zeros(Int(length(H2_data)/2))

transData(H2_data, H2_x, H2_y)
transData(CO2_data, CO2_x, CO2_y)
transData(CH4_data, CH4_x, CH4_y)
transData(CO_data, CO_x, CO_y)


using CairoMakie

# Set visual style
set_theme!(Theme(
    fontsize = 14,
    font = "Arial",
    Axis = (
        xlabelsize = 14,
        ylabelsize = 14,
        xticklabelsize = 12,
        yticklabelsize = 12,
    )
))

# Define component styles
color_styles = Dict(
    "CO2" => ("#777fe7", "#9198eb", :circle),      # (scatter, line, marker)
    "CH4" => ("#d86452", "#e18476", :rect),
    "CO"  => ("#16b82a", "#47c2a2", :utriangle),
    "H2"  => ("#ac75e7", "#be91eb", :dtriangle)
)

scaling_factor = 1e5  # Convert Pa to bar

fig = Figure(size = (500, 400))
ax = Axis(fig[1, 1],
    title = "Adsorption Isotherm at $(T) K",
    xlabel = "p [bar]",
    ylabel = "q* [mol/kg]",
    xgridcolor = :transparent,
    ygridcolor = :transparent,
)

xlims!(ax, 0.0, 1.5e6 / scaling_factor)
ylims!(ax, 0.0, 7.0)

for i in 1:N_comp
    comp = Iso_para.Comp_name[i]
    scatter_color, line_color, marker = color_styles[comp]

    x_exp = eval(Symbol("$(comp)_x")) ./ scaling_factor
    x_model = p_grid ./ scaling_factor

    # Experimental points
    scatter!(ax, x_exp, eval(Symbol("$(comp)_y"));
        color = scatter_color,
        marker = marker,
        markersize = 10,
        label = comp
    )

    # Model fit line (lighter)
    lines!(ax, x_model, q_matrix[i, :]; color = line_color, linewidth = 2)
end

# Legend inside, slightly lower than top-right
axislegend(ax;
position = (0.9, 0.85),  # move legend down with extra vertical padding
    framevisible = false
)

fig
save("isotherm.svg", fig)