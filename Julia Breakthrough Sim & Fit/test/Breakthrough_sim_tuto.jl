

using CairoMakie

# === Styling ===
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

# === Component color map ===
line_colors = Dict(
    "CO2" => "#9198eb",
    "CH4" => "#e18476",
    "CO"  => "#47c2a2",
    "H2"  => "#be91eb"
)

# === Create the figure ===
BF_y_t = Figure(size = (500, 400))

ax_y_t = Axis(BF_y_t[1, 1];
    title = "Breakthrough curve",
    xlabel = "Time [s]",
    ylabel = "Mole fraction y [-]",
    ygridcolor = :transparent,
    yticks = 0.0:0.2:1.0,
    xgridcolor = :transparent
)

# === Plot lines with colors ===
for i in 1:N_comp
    comp = Iso_para.Comp_name[i]
    line_color = line_colors[comp]  # Get the specific color
    lines!(ax_y_t, time_data, y_data[end, i, :]; color = line_color, linewidth = 2, label = comp)
end

# === Add legend inside with transparent background ===
axislegend(ax_y_t;
position = (0.9, 0.5),
    framevisible = false
)

BF_y_t

save("breakthrough.svg", BF_y_t)