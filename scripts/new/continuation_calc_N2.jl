using Revise
using BifurcationKit
const BK=BifurcationKit
using Plots,LaTeXStrings
using AttentionDynamics
using DifferentialEquations
using LinearAlgebra
using DelimitedFiles
#using DynamicalSystems
using ChaosTools
cd(@__DIR__)

#---------------------parameters--------------------
Ttr = 200 #transient time 
T = 25 #saved time

#--------------continuation parameters---------------
w_min = 0.2
w_cent = 0.3
w_max = 0.49

#---------------systems parameters-------------------
N = 2
g = 5.0

wc1 = (N-1)/g
wc2 = (N-1)/N

#cont_dir = "../../data/bifkit_data_g5_N2_trap/"
cont_dir = "../../data/bifkit_continuation_results/test_reprod/bifkit_data_gN5_2/"

mkpath(cont_dir)

global_params = [N, g]
#save params that apply to every system size
writedlm(cont_dir * "global_params_Ns_g.txt", global_params)

isunity(z) = isapprox(real(z),1.0;atol=1e-1) && isapprox(imag(z),0.0;atol=1e-1)
iszero_approx(z) = isapprox(real(z),0.0;atol=1e-3) && isapprox(imag(z),0.0;atol=1e-3)

#---------------------define system-----------------------
#general so dimension can be changed

function F_ad(u,p)
    dim = length(u)
    N = dim/2
    du = Real[]
    for i in 1:2:(dim)
        dxi = p[1]*u[i]*(1 - (1 - p[2])*u[i+1] - p[2]/(N-1)*skipsum(u,i))
        dyi = u[i] - u[i+1]
        push!(du,dxi,dyi)
    end
    du
end

#-------------------helper recording and plotter functions---------------------

funcs_po = (record_from_solution = (x, p; k...) -> begin
		xtt = get_periodic_orbit(p.prob, x, p.p)
		return (max = maximum(xtt[1,:]),
				min = minimum(xtt[1,:]),
				period = getperiod(p.prob, x, p.p))
	end,
	plot_solution = (x, p; k...) -> begin
		xtt = get_periodic_orbit(p.prob, x, p.p)
		plot!(xtt.t, xtt[1,:]; label = "x", k...)
		plot!(xtt.t, xtt[2,:]; label = "y", k...)
		# plot!(br; subplot = 1, putspecialptlegend = false)
	end)

#----------define some local parameters------------

#dir for cont result
#cont_dir = "../../bifkit_data_gN5_210/"  
#mkpath(cont_dir)

Δt = 1e-3 #lim cycle sol sampling
dsmax = 0.01 #max step size along bif curve
ds = 0.001 #initial step along bif curve
detect_bifurcation = 2 #detection level
max_steps = 250 #max nr of continuation steps
M = 350 #discretization for trapezoid method

#nev (nr of eigs) needs to be set every time? to 2N

#--------------------------------continuation for each N-----------------------------
#loop through N values

wc1 = (N-1)/g
wc2 = (N-1)/N

#-----------------coexistence fixed point continuation-----------------
#follow coex fp up until the loss of stability (high d Hopf)
fp_guess = ones(2N) #coexistence fp     

p = [g,w_min,N]

#def problem 
prob = BifurcationProblem(F_ad,
        fp_guess, # initial condition x0
        p, # set of parameters
        2,     # parameter index for continuation
        record_from_solution = (x, p; k...) -> x[1])


#p_min = 0.1, p_max = wc1+0.01
opts_fp_cont = ContinuationPar(p_min = w_min, p_max = w_max, ds = ds,
    newton_options = NewtonPar(;eigsolver=DefaultEig(;which=real)), save_to_file=false,
    save_eigenvectors=false,save_sol_every_step=100,save_eig_every_step = 1,
    dsmax = dsmax,detect_bifurcation=detect_bifurcation, max_steps = max_steps, tol_stability = 1e-10)

brfp = continuation(prob, PALC(), opts_fp_cont; 
verbosity = 3 ,plot = false)

#-------------------extract data from continuation res-------------------------
#solution info: x1 of the solution for each param 
params = brfp.branch.param 
x = brfp.branch.x
stability = brfp.stable 

writedlm(cont_dir*"contres_fp_sols_N$N"*".txt",hcat(params,x,stability))

#bifurcation point info:
bifpoints = []
for bp in brfp.specialpoint
    push!(bifpoints,[bp.type,bp.param,bp.idx])
end
writedlm(cont_dir*"contres_fp_bifp_N$N"*".txt",bifpoints)

#------------------solve for a lim cycle---------------
#take lim cycle closer to wc2

#params for continuation
p = [g,w_cent,N]
u0 = rand(2N)

#transient
prob_de = ODEProblem(att_din!, u0, (0,Ttr), p;saveat=[Ttr])
sol = DifferentialEquations.solve(prob_de, Rodas5())

#higher precision, shorter traj (couple of periods)
prob_de = ODEProblem(att_din!, sol.u[end], (0,T), p, reltol = 1e-8, abstol = 1e-10)
sol = DifferentialEquations.solve(prob_de, Rodas5(),saveat=Δt)
#display(plot(sol))

#approximate period 
x1_ts = [sol.u[i][1] for i in 1:length(sol)]
display(plot(sol.t,x1_ts,label="N=$N"))
T_period = estimate_period(x1_ts,:ac,sol.t;L=length(x1_ts)÷2,ϵ=0.5)
@show T_period

#setup for periodic orbit (lim cycle) continuation

#trapezoid method continuation 
prob_orbit, orbit_guess = generate_ci_problem(PeriodicOrbitTrapProblem(M=M), prob, sol, T_period)

#collocation method continuation 
#prob_orbit, orbit_guess = generate_ci_problem(PeriodicOrbitOCollProblem(30, 5; meshadapt=true),
#    prob, sol, T_period)

#save max of x1
#perform continuation w_cent -> w_min direction (backwards)
#------periodic orbit continuation parameters---------
opts_po_cont = ContinuationPar(p_min=w_min, p_max=w_cent, ds=-ds,
    newton_options=NewtonPar(; eigsolver=DefaultEig(; which=abs)), save_to_file=false,
    save_eigenvectors=false, save_sol_every_step=100, save_eig_every_step=1, nev=2N,
    dsmax=dsmax, detect_bifurcation=detect_bifurcation, max_steps=max_steps, tol_stability=1e-10)

brpo1 = continuation(prob_orbit, orbit_guess, PALC(), opts_po_cont, ;
verbosity = 3,filename=cont_dir*"limit_cycle_branch_N$N" ,plot = false,funcs_po...)

#perform continuation w_cent -> w_max direction (forwards)
opts_po_cont = ContinuationPar(p_min=w_cent, p_max=w_max, ds=ds,
    newton_options=NewtonPar(; eigsolver=DefaultEig(; which=abs)), save_to_file=false,
    save_eigenvectors=false, save_sol_every_step=100, save_eig_every_step=1, nev=2N,
    dsmax=dsmax, detect_bifurcation=detect_bifurcation, max_steps=max_steps, tol_stability=1e-10)

brpo2 = continuation(prob_orbit, orbit_guess, PALC(), opts_po_cont, ;
    verbosity=3, filename=cont_dir * "limit_cycle_branch_N$N", plot=false, funcs_po...)

#-------------------extract data from continuation res-------------------------

for (i,brpo) in enumerate([brpo1,brpo2])
    #solution info: maxs,mins of x1 of the solution for each param 
    params = brpo.branch.param 
    mins = brpo.branch.min
    maxs = brpo.branch.max
    periods = brpo.branch.period
    stability = brpo.stable 

    writedlm(cont_dir*"contres_po_sols$(i)_N$N"*".txt",hcat(params,mins,maxs,periods,stability))



    #bifurcation point info:
    bifpoints = []
    for bp in brpo.specialpoint
        push!(bifpoints,[bp.type,bp.param,bp.idx])
    end
    writedlm(cont_dir*"contres_po_bifp$(i)_N$N" * ".txt", bifpoints)
end

#save the two parts of the continuation solution into one file 

writedlm(cont_dir*"contres_po_sols_N2_merged.txt",vcat(reverse(hcat(brpo2.branch.param,brpo2.branch.min,brpo2.branch.max,brpo2.branch.period,brpo2.stable);dims=1),
                                                            hcat(brpo1.branch.param,brpo1.branch.min,brpo1.branch.max,brpo1.branch.period,brpo1.stable)))


#eig info: max of real parts of floquet exps
#floq_exps = [brpo.eig[i].eigenvals for i in 1:length(brpo.eig)]
#floq_mult = [exp.(floq_exps[i] .* periods[i]) for i in 1:length(floq_exps)]

#=
#filter out zero exponents
floq_exps_no_zero = [filter(μ -> !(iszero_approx(μ)),floq_exps[i]) for i in 1:length(floq_exps)]

@show length(floq_exps_no_zero)

real_floq_exps = []
imag_floq_exps = []
for i in 1:length(floq_exps_no_zero)
    if length(floq_exps_no_zero[i]) != 0
        push!(real_floq_exps,real(floq_exps_no_zero[i]))
        push!(imag_floq_exps,imag(floq_exps_no_zero[i]))
    end
end

maxreal_floq_exps = maximum.(real_floq_exps)
maximag_floq_exps = minimum.(imag_floq_exps)
=#

#@show length.(floq_exps)
#writedlm(cont_dir*"contres_po_eig_maxfloq_N$N"*".txt",hcat(maxreal_floq_exps,maximag_floq_exps))
#writedlm(cont_dir*"contres_po_eig_allfloq_N$N"*".txt",hcat(stack(real.(floq_exps))',stack(imag.(floq_exps))'))
