using Plots
using LaTeXStrings
using AttentionDynamics
using DelimitedFiles
using DynamicalSystems
using OrdinaryDiffEq
using LinearAlgebra, StatsBase
cd(@__DIR__)

#-------------------------read transient time files-------------------------------

data_dir_root = "../../data/transient_lifetimes/"
data_dir = data_dir_root * "transient_lifetimes_from_ensembles_logdiffparams_N10_g45_nens1000_Tmax1e5_merged_recalc_end_Tmax1e6/"
#data_dir = "../../data/transient_lifetimes_from_ensembles/"
escape_time_files_all = readdir(data_dir)
escape_time_files = reverse(escape_time_files_all[2:end-2])
nr_par = length(escape_time_files)
nr_par_all = 60
#--------------------------make escape number curves----------------------------
Δt_bin = 1.0
N0 = 1e3
@info "Making transient escape number curves..."
#loop over transient (escape) time files 
transient_curves = []
curve_slopes_interc = []
nr_infs = [] 
plots_slopes = []
for i in 1:nr_par

    #readfile
    file = escape_time_files[i]
    transient_times = readdlm(data_dir*file)

    #count infs for validation
    cnt_infs = count(t -> isinf(t), transient_times)
    push!(nr_infs, cnt_infs)

    #make curve by binning
    Ne, ts = transient_decay_curve(transient_times; Δt=Δt_bin)
    push!(transient_curves, (Ne, ts))

    #adaptive line fitting interval 
    slope_measuring_interval = round(Int, 0.05 * length(ts)):round(Int, 0.5 * length(ts))
    #@show slope_measuring_interval
    #linear regression to decay curve
    b, a = linreg(ts[slope_measuring_interval], log10.(Ne[slope_measuring_interval]))
    push!(curve_slopes_interc,(a,b))

    #check slopes by plotting
    pl = plot(ts[1:end-1], Ne[1:end-1], lc=:gray10, yscale=:log10)
    plot!(pl, ts, 10^(b) .* 10 .^ (ts .* a), ls=:dash, lc=:red, yscale=:log10)
    push!(plots_slopes,pl)
end
valid_runs = nr_infs .< 100
transient_curves_valid = transient_curves[valid_runs]
curve_slopes_interc_valid = curve_slopes_interc[valid_runs]
slopes = [curve_slopes_interc[i][1] for i in 1:nr_par]
escape_times = [-1/s for s in slopes] #from fitting
 
#-----------------------------------plot------------------------------------

#cutoff 
cutoff_idx = 10

#w_vals = readdlm(data_dir_root * "w_vals_transients_N10_g45_nens1000_Tmax1e5.txt")
w_vals = reverse(readdlm(data_dir * escape_time_files_all[end-1])[1:nr_par])
w_vals_valid = w_vals[valid_runs]
Δws = readdlm(data_dir * escape_time_files_all[end])[nr_par_all-nr_par+1:end] #more saved than computed

w_NS = 0.329206866618409


#Δws = w_vals_valid .- w_NS
#Δlog_ws = log10.(w_vals_valid) .- log10(w_NS)


#plot escape time scaling
pl_esc = plot(Δws[cutoff_idx:end], escape_times[cutoff_idx:end];
    xlabel=L"\Delta w", ylabel=L" \langle \tau_\mathrm{tr} \rangle", 
    xformatter=:auto,guidefontsize=20, widen=true,st=:scatter,
    ms=3, legend_columns=2,label="",yscale=:log10,xscale=:log10,
    mc=:gray20, markerstrokewidth=0.0, xlims=(0.001, 0.30),
    ylims=(1e2, 2*1e5),yticks = [1e2,1e3,1e4,1e5], legend=:bottomright,
    tickfontsize=10, xticks=[1e-4, 1e-3, 1e-2, 1e-1],legendfontsize=12)


#=
#plot escape time scaling
pl_esc = plot(Δlog_ws, log10.(escape_times);
    xlabel=L"\log w - \log w_{NS}", ylabel=L" \log(\langle \tau_\mathrm{tr} \rangle)",
    xformatter=:auto, guidefontsize=20, widen=true, st=:scatter,
    ms=2, legend_columns=2, legend=false, ylims=(2,5),xlims=(-0.07,0.16),
    mc=:gray20, markerstrokewidth=0.0,tickfontsize=10)
=#

#-----------------------plot transient decay examples---------------------------
#from individual parameters 
idxs_param_example = [30,35,40]
Ne1, ts_e1 = transient_curves[idxs_param_example[1]]
Ne2, ts_e2 = transient_curves[idxs_param_example[2]]
Ne3, ts_e3 = transient_curves[idxs_param_example[3]]
@show w_vals[idxs_param_example]

plot!(inset=(1, bbox(0.17, 0.45, 0.35, 0.35)), subplot=2)
plot!(pl_esc[2], ts_e1[1:end-1], Ne1[1:end-1], lc=:blue, yscale=:log10, legend=false,
    ylabel=L"N_s(t)", xlabel=L"t", guidefontsize=15,yticks=[1e1,1e3,1e5], xticks=[0, 20000 ,50000])
plot!(pl_esc[2], ts_e2[1:end-1], Ne2[1:end-1], lc=:orange, yscale=:log10)
plot!(pl_esc[2], ts_e3[1:end-1], Ne3[1:end-1], lc=:green, yscale=:log10)

#replot example points with colors 
plot!(pl_esc[1], [Δws[idxs_param_example[1]]], [escape_times[idxs_param_example[1]]],
    st=:scatter,mc=:blue,ms=8,markershape=:diamond,label="")

plot!(pl_esc[1], [Δws[idxs_param_example[2]]], [escape_times[idxs_param_example[2]]],
    st=:scatter, mc=:orange, ms=6, markershape=:rect,label="")

plot!(pl_esc[1], [Δws[idxs_param_example[3]]], [escape_times[idxs_param_example[3]]],
    st=:scatter, mc=:green, ms=6, markershape=:utriangle,label="")


#add fit line with offset
b, a = linreg(log10.(Δws[35:end]), log10.(escape_times[35:end]))
plot!(pl_esc[1], Δws[35:end], 10 .^ (b) .* Δws[35:end] .^ (-3.0), 
    ls=:dash, lc=:red, label=L"\Delta w ^{-3}", legendfontsize=12)


#--------------------------plot timeseries transition point--------------------------
#inset 2
N=10
w_example_ts = w_vals[idxs_param_example[3]]

p = [45, w_example_ts, N]
u0 = rand(2N)

diffeq = (alg=Tsit5(), dt=1e-3, dtmax=1e-3, adaptive=true, maxiters=1e8)
#u0 = rand(2N)
u0 = zeros(2N)
u0[1:2:end] = [0.1:0.1:1.0;] 
ds = create_ds(u0, p; diffeq=diffeq)

τ_tr = simple_transient_time(ds, u0; Tmax=4000, threshold=1.0,period_tol=1e-3,max_tol=1e-3)
traj, t = trajectory(ds, τ_tr+100, u0; Ttr=0, Δt=1e-2)

#plot time series 
trajm = Matrix(traj)[:,1:2:end]
plot!(pl_esc, inset=(1, bbox(0.56, 0.07, 0.4, 0.2)), subplot=3)
plot!(pl_esc[3], t, trajm, legend=false, lw=0.5, xlims=(τ_tr-120, τ_tr+10), ylims=(0, 40),
    ylabel="", xlabel=L"t", yticks=[0,20,40], guidefontsize=15)

#adjust limits
#plot!(pl_esc[3],xlims=(100,300))

#add annotation
annotate!(pl_esc[3], τ_tr - 155, 20, text(L"x_i", :gray10, :center, 18))


#test ftle vs. bennettin for Ap.3
#=
ws_test = w_vals[1:5:end]
lyaps_ftle_avgs = []
lyaps_ben_avgs = []
Δt_ftle = 10.0
d0 = 1e-9
Ttr = 1000

u0 = rand(20)
set_parameter!(ds, 2, 0.3)
traj_init, t = trajectory(ds, 1000, ; Ttr=Ttr, Δt=1e-2) #trajectory to sample from

for w in ws_test 
    @show w
    set_parameter!(ds,2,w)

    lyaps_ftle = []
    lyaps_ben = []

    #loop over ensemble 
    for i in 1:50
        
        u0_init = traj_init[rand(1:length(traj_init))]
        pds = ParallelDynamicalSystem(deepcopy(ds), [u0_init, u0_init .+ d0 .* rand(20)])

        for _ in 1:Ttr
            step!(pds,1.0,true)
            
            u1 = current_states(pds)[1]
            u2 = current_states(pds)[2]
            d = norm(u2 .- u1)
            reinit!(pds, [u1, u1 .+ (u2 .- u1) .* d0/d]) #reorient 
        end


        @show current_time(pds)
        #ftle for a single traj pair
        d_t0 = norm(current_states(pds)[2] .- current_states(pds)[1])
        @show d_t0
        step!(pds, Δt_ftle, true)
        @show current_time(pds)
        d_Δt = norm(current_states(pds)[2] .- current_states(pds)[1])
        @show d_Δt
        Λ_ftle = 1/Δt_ftle * log(d_Δt/d_t0)
        @show Λ_ftle
        push!(lyaps_ftle, Λ_ftle)

        #benettin (short)
        Λ_ben = lyapunov(ds, Δt_ftle, u0=u0_init, Ttr = Ttr, Δt=1.0)
        push!(lyaps_ben, Λ_ben)
    end
    lyap_ftle_avg =  mean(lyaps_ftle)
    lyap_ben_avg = mean(lyaps_ben)
    @show lyap_ftle_avg, lyap_ben_avg
    push!(lyaps_ftle_avgs, lyap_ftle_avg)
    push!(lyaps_ben_avgs, lyap_ben_avg)
end

plot(ws_test, lyaps_ftle_avgs, lc=:red,
    markershape=:circle,mc=:red,
    label="FTLE, " * L"\Delta t = %$(Δt_ftle)", xlabel=L"w",
    ylabel=L"\Lambda_{FTLE}, \Lambda_b",
    legendfontsize=12, guidefontsize=15, tickfontsize=10)
plot!(ws_test, lyaps_ben_avgs, lc=:gray10, label="Benettin, " * L"T = %$(Δt_ftle)",
    markershape=:circle, mc=:gray10)
=#