using QuadGK
using DataFrames
using Serialization
using Statistics
using Optim
using CairoMakie
include("D:/Scripts/Rini/src/viscotemp.jl")

path_properties="D:/Scripts/Rini/dev/zugversuch/Results/UP4-DAT-0053-02-parylene-properties.jls";
df_properties= deserialize(path_properties);

path_curves="D:/Scripts/Rini/dev/zugversuch/Results/UP4-DAT-0053-01-parylene-curves.jls"
df_curves= deserialize(path_curves)


#### Viscoelastic model

σ_exp=[]
ϵ_exp=[]
dϵdt=[]


range=[0.1 0.9]
for i in [1 4]

    df_curve=filter_range(df_curves[i], "Strain",range[1],range[2])

    push!(σ_exp,df_curve[!,:Stress]*1e6)
    push!(ϵ_exp,df_curve[!,:Strain]*1e-2)
    push!(dϵdt,df_properties[i," Strain Rate[%/min]"]*1e-2/60)
end


ParyModel0=ViscoModel(3e9, 2e9, 0.001) # Prony

lower_bounds=[1e8, 1e8,1e-3]
upper_bounds=[1e11,1e11,1e2]
iterations_max=100

ParyModel_fit,error=main(ParyModel0, σ_exp, ϵ_exp, dϵdt,lower_bounds,upper_bounds,iterations_max) # Find the best adjusment

### Validation 

σ_exp=[]
ϵ_exp=[]
dϵdt=[]
T=[]

range=[0 1]
for i in [1 2 3 4]

    df_curve=filter_range(df_curves[i], "Strain",range[1],range[2])

    push!(σ_exp,df_curve[!,:Stress]*1e6)
    push!(ϵ_exp,df_curve[!,:Strain]*1e-2)
    push!(dϵdt,df_properties[i," Strain Rate[%/min]"]*1e-2/60)

    push!(T,df_curve[!,:Temperature][1])
end

σ_sim=[]
for i in 1:length(ϵ_exp)
    push!(σ_sim,simulate_stress(ParyModel_fit,ϵ_exp[i],dϵdt[i]))
end

σ_sim



# Plot the first curve with lines and markers
fig1 = Figure(resolution = (1500, 600));

font=24
ax1_1 = Axis(fig1[1,1],
    xlabel = L"\epsilon (%)",
    ylabel = L"\sigma (MPa)",
    xlabelsize = font,
    ylabelsize = font,
    xticklabelsize = font - 2,
    yticklabelsize = font - 2,
    xgridstyle = :dash,        # dashed grid
    ygridstyle = :dash,
    xgridvisible = false,
    ygridvisible = false
)

ax1_2 = Axis(fig1[1,2],
    xlabel = L"\epsilon (%)",
    ylabel = L"\sigma (MPa)",
    xlabelsize = font,
    ylabelsize = font,
    xticklabelsize = font - 2,
    yticklabelsize = font - 2,
    xgridstyle = :dash,        # dashed grid
    ygridstyle = :dash,
    xgridvisible = false,
    ygridvisible = false
)

ax1_3 = Axis(fig1[1,3],
    xlabel = L"\epsilon (%)",
    ylabel = L"\sigma (MPa)",
    xlabelsize = font,
    ylabelsize = font,
    xticklabelsize = font - 2,
    yticklabelsize = font - 2,
    xgridstyle = :dash,        # dashed grid
    ygridstyle = :dash,
    xgridvisible = false,
    ygridvisible = false
)

ax1_4 = Axis(fig1[1,4],
    xlabel = L"\epsilon (%)",
    ylabel = L"\sigma (MPa)",
    xlabelsize = font,
    ylabelsize = font,
    xticklabelsize = font - 2,
    yticklabelsize = font - 2,
    xgridstyle = :dash,        # dashed grid
    ygridstyle = :dash,
    xgridvisible = false,
    ygridvisible = false
)



## Fig1

##########
    Makie.scatter!(ax1_1,ϵ_exp[1]*100,σ_exp[1]/1e6;
     label = " Exp $(round(dϵdt[1]*60*100, digits=3)) [%/min], T $(T[1])",
     marker = :utriangle,
      markersize = 14,
      color = :orange)

    Makie.lines!(ax1_1,ϵ_exp[1]*100,σ_sim[1]/1e6;
     linewidth = 4, 
     label = "Model $(round(dϵdt[1]*60*100, digits=3)) [%/min],T $(T[1])",
     color = :black)
     axislegend(ax1_1, labelsize=font-10, framevisible=false,position = :rb)
##########
    Makie.scatter!(ax1_2,ϵ_exp[2]*100,σ_exp[2]/1e6; 
    markersize=14, 
    label = " Exp $(round(dϵdt[2]*60*100, digits=3)) [%/min],T $(T[2])",
      marker = :rect,
      color = :red)

    Makie.lines!(ax1_2,ϵ_exp[2]*100,σ_sim[2]/1e6;
      label = "Model $(round(dϵdt[2]*60*100, digits=3)) [%/min],T $(T[2])",
      linewidth = 4, 
      color = :black,
      linestyle = :dash)
    axislegend(ax1_2, labelsize=font-10, framevisible=false,position = :rb)

##########
    Makie.scatter!(ax1_3,ϵ_exp[3]*100,σ_exp[3]/1e6; 
    markersize=14, 
    label = " Exp $(round(dϵdt[3]*60*100, digits=3)) [%/min],T $(T[3])",
      marker = :rect,
      color = :blue)
    Makie.lines!(ax1_3,ϵ_exp[3]*100,σ_sim[3]/1e6;
      label = "Model $(round(dϵdt[3]*60*100, digits=3)) [%/min],T $(T[3])",
      linewidth = 4, 
      color = :black,
      linestyle = :dash)
    axislegend(ax1_3, labelsize=font-10, framevisible=false,position = :rb)


##########
    Makie.scatter!(ax1_4,ϵ_exp[4]*100,σ_exp[4]/1e6; 
    markersize=14, 
    label = " Exp $(round(dϵdt[4]*60*100, digits=3)) [%/min],T $(T[4])",
      marker = :rect,
      color = :yellow)
    Makie.lines!(ax1_4,ϵ_exp[4]*100,σ_sim[4]/1e6;
      label = "Model $(round(dϵdt[4]*60*100, digits=3)) [%/min],T $(T[4])",
      linewidth = 4, 
      color = :black,
      linestyle = :dash)
    axislegend(ax1_4, labelsize=font-10, framevisible=false,position = :rb)

fig1