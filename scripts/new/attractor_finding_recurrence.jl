using Revise
using DynamicalSystems
using AttentionDynamics
using OrdinaryDiffEq
using DelimitedFiles
using StatsBase
using Plots,LaTeXStrings #,GLMakie
#plotly()
cd(@__DIR__)
include("../../plotting/plot_functions/orbit_diagrams.jl")
include("../../plotting/paper_fig_plotters/defaults.jl")
include("bif_floq_od_method_parameters.jl")
figs_dir = "../../paper_figs_reproduced/"
mkpath(figs_dir)

#parameters from phase diagram 
gs_N10 = vec(readdlm("../../plotting/data/N=10.0_gvalues.txt"))
gs = gs_N10 ./(10-1)
g_N = gs[30]

#--------------------parameters for attractor finding via recurrences---------------
grid_size = 200 #phase space grid cell size
T_test = 1000 #test trajectory for grid edges 
#Ttr = 10000 #transient time
cons_recurrences = 500 #nr of recurrences 
locate_steps = 10000 #nr of steps after detection
max_ensemble = 50 #nr of initial conditions



#-------------------------N=3 smaller systems-------------------------------
#system parameters
#N = 4 
N = 3 
g = g_N * (N-1) 
#g = 5.0
#critical values
wc1 = (N-1)/g
wc2 = (N-1)/N
ws = [wc1+0.02:0.01:wc2-0.01;] 
w = wc1 + (wc2-wc1)/2 
w = 0.55
diffeq = (alg = Rodas5(),dt = 1e-3,adaptive=true,reltol = 1e-8, abstol = 1e-10,maxiters=1e15)
#diffeq = (alg = Tsit5(),dt = 1e-3,adaptive=true,maxiters=1e15)
ds = create_ds(rand(2N),[g,w,N];diffeq=diffeq)

#---------------------find two attractors to show as examples----------------------------

#test trajectory for efficient phase space grid choice
traj,_ = trajectory(ds,T_test;Ttr=Ttr,Δt=1e-3)
Plots.plot(traj[:,1],traj[:,2])
#need max finding along each dim
max_values = maximum(Matrix(traj);dims=1) #ugly max finding

grid = Tuple([range(0.0,max_values[i];length=grid_size) for i in 1:2N])

mapper = AttractorsViaRecurrences(ds, grid;Ttr=Ttr,
    consecutive_recurrences = cons_recurrences, 
    attractor_locate_steps = locate_steps)

u1 = generate_initial_condition(N)
u2 = generate_initial_condition(N)
u2[1] = 2.0; u2[3] = 1.0
mapper(u1)
mapper(u2)

attractors = extract_attractors(mapper)
#plot_attractors(attractors,access=[1,3],framestyle=:auto)
atr1 = attractors[1]
atr2 = attractors[2]

#plot attractors
pp = Plots.plot(atr1[:,1],atr1[:,3];lw=2,lc=:purple,markershape=:circle,
    ms=8,mc=:purple,markerstrokewidth=0.0,xlabel=L"x_1",ylabel=L"x_2",label="limit cycle " * L"1",DEFAULTS...)
Plots.plot!(pp,atr2[:,1],atr2[:,3],lw=2,lc=:blue,markershape=:utriangle,label="limit cycle " * L"2",
    ms=8,mc=:blue,markerstrokewidth=0.0,leftmargin=8Plots.mm)

#plot time series
traj1,t1 = trajectory(ds,100,u1;Ttr=1000)
traj2,t2 = trajectory(ds,100,u2;Ttr=1000)

ts1 = Plots.plot(t1[1:1:100],Matrix(traj1[1:1:100,[1,3,5]]);lc=:purple,lw=5,markershape=:circle,
    ms=0,mc=:purple,markerstrokewidth=0.0,ylabel=L"x_i",
    ls=:solid,xformatter=:none,la=[1.0 0.5 0.2],
    labels=[L"x_1" L"x_2" L"x_3"],DEFAULTS...)
#ls=[:solid :dash :dot]
#plot attractor markers
plot!(ts1,t1[1:5:100],Matrix(traj1[1:5:100,[1,3,5]]);st=:scatter,markershape=:circle,
    ms=8,mc=:purple,markerstrokewidth=0.0,label="",ma=[1.0 0.5 0.2])

ts2 = Plots.plot(t2[1:1:100],Matrix(traj2[1:1:100,[1,3,5]]);lc=:blue,
    lw=5,markershape=:utriangle,
    ms=0,mc=:blue,markerstrokewidth=0.0,
    labels=[L"x_1" L"x_2" L"x_3"],la=[1.0 0.5 0.2],
    xlabel=L"t",ylabel=L"x_i",DEFAULTS...)

#ls=[:solid :dash :dot]
#plot attractor markers
plot!(ts2,t2[1:5:100],Matrix(traj2[1:5:100,[1,3,5]]),st=:scatter,markershape=:utriangle,
    ms=8,mc=:blue,markerstrokewidth=0.0,label="",ma=[1.0 0.5 0.2])

pl_ts = Plots.plot(ts1,ts2,layout=(2,1))
pl = Plots.plot(pp,pl_ts,layout=(1,2),size=fig_size,bottom_margin=5Plots.mm)
savefig(pl,figs_dir*"N3_multistable.png")