# AttentionDynamics.jl
Source code for dynamics of collective attention based on the paper Lorenz-Spreen et al. (2019).
Functionality includes:

* numerical integration of the high-dimensional Lotka-Volterra system in various forms
* evaluation of Lyapunov exponents
* charting statistics: definition of popularity lifetimes from trajectories
* plotting scripts for figures

WIP, stay tuned for fully organised, documented version

## Installation
Download and install automatically to your local/global `julia` environment with:
```julia
] add https://github.com/rusandris/AttentionDynamics.jl.git
using AttentionDynamics
```

Or download a local copy, go to the directory and use the package in REPL:
```julia
] activate .
using AttentionDynamics
```

# Scripts and plotters

| Fig     | script                                                       | plotter (`/paper_fig_plotters` )                             |
| ------- | ------------------------------------------------------------ | ------------------------------------------------------------ |
| Fig.1   | `phase_diagram_transient.jl`                                 | `plot_phase_diag_N10.jl`<br />`plot_delay_timeseries_example.jl`<br />`combine_phasediag_N10_and_timeseries_examples.jl` |
| Fig.2   | `lyapunovs_phase_diag_N300`<br />`generate_batches_phasediag_N300.jl`<br />`lyapunovs_size_effect_logsys.jl` | `plot_phase_diag_N300.jl`<br />`plot_lyap_curves_largesys.jl`<br />`combine_phase_diag_N300_lyap_curves.jl` |
| Fig.3   | `lyapunovs_phase_diag_N300`<br />`generate_batches_phasediag_N300.jl`<br />`lyapunovs_size_effect_logsys.jl` | `plot_phase_diag_N300.jl`                                    |
| Fig.4   | `chart_stats_master_N300.jl`                                 | `plot_lifetime_distributions_curve_B2B4.jl`<br />`combine_chart_lifetime_distributions` <br />`combine_chart_lifetime_distributions_and_fitparams.jl` |
| Fig.5   | ``chart_stats_master_N300.jl``                               | `plot_timeseries_to_chart_lifetimes.jl` <br />`combine_chart_lifetime_distributions.jl`<br />`combine_chart_lifetime_distributions_and_timeseries.jl` |
| Fig.6A  | `plot_multistability.jl`,<br />`attractor_finding_N3N4N5.jl` | `plot_multistability.jl`,<br />`plot_attractor_finding.jl`,<br />`plot_combine_multistability.jl` |
| Fig.7A  | `limcycles_and_scaling_N2_supp.jl`                           | `limcycles_and_scaling_N2_supp.jl`                           |
| Fig.8A  | `continuation_calc.jl`,<br />`continuation_calc_N2.jl`       | `plot_bif_floq_od.jl`,<br />`plot_small_system_bif.jl`,<br />`combine_bif_results_N2-N10.jl` |
| Fig.9A  | `transient_lifetimes_ensemble_calc.jl`<br />`lyap_curves_benettin.jl` | `plot_ensemble_average_lyapunov.jl`<br />`plot_N10_escape_lifetimes.jl` <br />`combine_plots_N10_transient_lifetimes_ens_lyap.jl` |
| Fig.10A | `noisy_equations_test.jl`                                    | `noisy_equations_test.jl`                                    |
| Fig.11A | `verify_maximal_lyap_dataset_params.jl`                      | `plot_lyap_curves_datasets.jl`                               |
| Fig.12A | `chart_stats_master_N300.jl` <br />`precompute_trajectories_alpha_curve.sh`<br /> `precompute_trajectories_alpha_curve.jl` | `plot_lifetime_distributions_curve_B2B4.jl`                  |



# References

Lorenz-Spreen, P., Mønsted, B.M., Hövel, P. et al. Accelerating dynamics of collective attention. Nat Commun 10, 1759 (2019). https://doi.org/10.1038/s41467-019-09311-w
