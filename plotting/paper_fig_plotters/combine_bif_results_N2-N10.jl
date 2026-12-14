cd(@__DIR__)
include("plot_bif_floq_od.jl")
include("plot_small_system_bif.jl")

figs_dir = "../../paper_figs_reproduced/"
pl_bif = plot(pl_bifN2, pl_bifN310, layout=grid(1,2, widths=(9/20,11/20)),size=(1200,400))

#configure spacing 
plot!(pl_bif[1],bottom_margin=8Plots.mm,left_margin=10Plots.mm,right_margin=10Plots.mm)
plot!(pl_bif[5],bottom_margin=-5Plots.mm)
plot!(pl_bif[12],bottom_margin=5Plots.mm)
plot!(pl_bif[13],bottom_margin=5Plots.mm)
plot!(pl_bif[14],bottom_margin=5Plots.mm)

#add plot label annotation 
annotate!(pl_bif[1], 0.03, 4.5, text(L"(a)", :gray10, :center, 18))
annotate!(pl_bif[6], 0.06, 1.2, text(L"(b)", :gray10, :center, 18))

#savefig(pl_bif,figs_dir*"combined_fig_test.png")
savefig(pl_bif,figs_dir*"combined_fig_test_from_reprod_data.pdf")
