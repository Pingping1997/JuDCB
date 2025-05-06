using CairoMakie
using XLSX

xf = XLSX.readxlsx("discussion data 2.xlsx")
sheet1 = xf["Std"]; sheet2 = xf["313.15 K"]; sheet3 = xf["333.15 K"];

t1 = zeros(1601); t2 = zeros(1601); t3 = zeros(1601);
y1_CO = zeros(1601); y2_CO = zeros(1601); y3_CO = zeros(1601);
y1_H2 = zeros(1601); y2_H2 = zeros(1601); y3_H2 = zeros(1601);
y1_CH4 = zeros(1601); y2_CH4 = zeros(1601); y3_CH4 = zeros(1601);

T1_75 = zeros(1601); T1_30 = zeros(1601); T1_50 = zeros(1601);
T2_75 = zeros(1601); T2_30 = zeros(1601); T2_50 = zeros(1601);
T3_75 = zeros(1601); T3_30 = zeros(1601); T3_50 = zeros(1601);

for i in 1 : 1601
    t1[i] = sheet1[i+1, 3]
    t2[i] = sheet2[i+1, 3]
    t3[i] = sheet3[i+1, 3]

    y1_CO[i] = sheet1[i+1,6]
    y2_CO[i] = sheet2[i+1,6]
    y3_CO[i] = sheet3[i+1,6]

    y1_H2[i] = sheet1[i+1,4]
    y2_H2[i] = sheet2[i+1,4]
    y3_H2[i] = sheet3[i+1,4]

    y1_CH4[i] = sheet1[i+1,5]
    y2_CH4[i] = sheet2[i+1,5]
    y3_CH4[i] = sheet3[i+1,5]

    T1_30[i] = sheet1[i+1,8]
    T2_30[i] = sheet2[i+1,8]
    T3_30[i] = sheet3[i+1,8]

    T1_50[i] = sheet1[i+1,9]
    T2_50[i] = sheet2[i+1,9]
    T3_50[i] = sheet3[i+1,9]

    T1_75[i] = sheet1[i+1,10]
    T2_75[i] = sheet2[i+1,10]
    T3_75[i] = sheet3[i+1,10]
end

P1 = 9.8
P2 = 25
P3 = 35

f = Figure(size = (400,300));
ax = Axis(f[1,1],
        #   title = "Breakthrough curve",
          xlabel = "time [s]",
          ylabel = "mole fraction [-]", 
          xgridcolor = :transparent,
          ygridcolor = :transparent
          );
xlims!(ax, [0,1600])
ylims!(ax, [-0.1,1.1])

lt1_CO= lines!(ax, t1, y1_CO, color = :tomato, label = "289.1 K"); 
lt1_H2 = lines!(ax, t1, y1_H2, color = :tomato);
lt1_CH4 = lines!(ax, t1, y1_CH4, color = :tomato);

lt2_CO= lines!(ax, t2, y2_CO, color = :goldenrod, label = "313.1 K"); 
lt2_H2 = lines!(ax, t2, y2_H2, color = :goldenrod);
lt2_CH4 = lines!(ax, t2, y2_CH4, color = :goldenrod);

lt3_CO= lines!(ax, t3, y3_CO, color = :blue, label = "333.1 K"); 
lt3_H2 = lines!(ax, t3, y3_H2, color = :blue);
lt3_CH4 = lines!(ax, t3, y3_CH4, color = :blue);
axislegend(ax,labelsize = 10, 
# position=:lc
)

f
# Legend(f[1,2], [lt1_CO2, lt2_CO2, lt3_CO2], ["15 bar", "25 bar", "35 bar"], height = 80, width = 80)

f1 = Figure(size = (400,300));
ax2 = Axis(f1[1,1],
        #    title = "Temperature profiles",
           xlabel = "time [s]",
           ylabel = "temperature [K]",
           xgridcolor = :transparent,
           ygridcolor = :transparent
           );

xlims!(ax2, [0,1600])
# ylims!(ax2, [280,400])


lb1_30 = lines!(ax2, t1, T1_30, color = :tomato, label = "9.8 bar");
lb2_30 = lines!(ax2, t2, T2_30, color = :goldenrod, label = "15 bar");
lb3_30 = lines!(ax2, t3, T3_30, color = :blue, label = "25 bar");


axislegend(ax2,labelsize = 10, 
# position=:lc
)
f1

f2 = Figure(size = (400,300));
ax2 = Axis(f2[1,1],
        #    title = "Temperature profiles",
           xlabel = "time [s]",
           ylabel = "temperature [K]",
           xgridcolor = :transparent,
           ygridcolor = :transparent
           );

xlims!(ax2, [0,1600])
# ylims!(ax2, [280,330])
lb1_50 = lines!(ax2, t1, T1_50, color = :tomato,label = "289.1 K");
lb2_50 = lines!(ax2, t2, T2_50, color = :goldenrod,label = "313.1 K");
lb3_50 = lines!(ax2, t3, T3_50, color = :blue,label = "333.1");
axislegend(ax2,labelsize = 10, )
f2


lb1_110 = lines!(ax2, t1, T1_110, color = :tomato,linestyle = :dot);



lb2_110 = lines!(ax2, t2, T2_110, color = :goldenrod,linestyle = :dot);



lb3_110 = lines!(ax2, t3, T3_110, color = :blue,linestyle = :dot);

# Legend(f[2,2], [lb1_10, lb1_60, lb1_110], ["10 cm", "60 cm", "110 cm"],height = 80, width = 80)

f