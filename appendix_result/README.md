# Reproducing Experimental Results in the Appendix


```text
.
├── figure
├── log
├── simulation_data
├── simulation_result
├── App_compar_method_HSC.R
├── App_compar_method_MasP.R
├── App_compar_method_MkP.R
├── App_compar_method_NeuP.R
├── App_construct_GRN_HSC.m
├── App_construct_GRN_MasP.m
├── App_construct_GRN_MkP.m
├── App_construct_GRN_NeuP.m
├── App_construct_GRN_with_single_HSC.m
├── App_construct_GRN_with_single_MasP.m
├── App_construct_GRN_with_single_MkP.m
├── App_construct_GRN_with_single_NeuP.m
├── App_convergence_analysis_bf_m3.m
├── App_convergence_analysis_bl_m3.m
├── App_convergence_analysis.m
├── App_modality_num.m
├── App_parameter_dim_with_obj_DB.m
├── App_parameter_dim_with_obj.m
├── App_parameter_lambda_bf_m3.m
├── App_parameter_lambda_bl_m3.m
├── App_parameter_lambda.m
├── App_parameter_noise_bf_m3.m
├── App_parameter_noise_bl_m3.m
├── App_parameter_noise.m
├── App_parameter_structure_density_bf_m3.m
├── App_parameter_structure_density_bl_m3.m
├── App_parameter_structure_density.m
├── App_plot_convergence_bf_m3.m
├── App_plot_convergence_bl_m3.m
├── App_plot_convergence.m
├── App_plot_modality_num.m
├── App_plot_parameter_dim_bf_node_20.m
├── App_plot_parameter_dim_bf_node_30.m
├── App_plot_parameter_dim_bl_node_20.m
├── App_plot_parameter_dim_bl_node_30.m
├── App_plot_parameter_dim.m
├── App_plot_parameter_lambda_bf_m3.m
├── App_plot_parameter_lambda_bl_m3.m
├── App_plot_parameter_lambda.m
├── App_plot_parameter_noise_bf_m3.m
├── App_plot_parameter_noise_bl_m3.m
├── App_plot_parameter_noise.m
├── App_plot_sample_size_bf_m3.m
├── App_plot_sample_size_bl_m3.m
├── App_plot_sample_size.m
├── App_plot_structure_density_bf_m3.m
├── App_plot_structure_density_bl_m3.m
├── App_plot_structure_density.m
├── App_sample_size_bf_m3.m
├── App_sample_size_bl_m3.m
├── App_sample_size.m
└── README.md
```


Due to the long runtime of the code, we provide two options:
[directly viewing the precomputed results](#directly-viewing-experimental-results) or
[rerunning the experiments to regenerate the results](#rerunning-the-code-to-generate-experimental-results).

## Directly Viewing Experimental Results
For convenience, we provide the final results obtained from our experiments.
By sequentially executing the following scripts in the MATLAB command window, the experimental results will be directly displayed.
All generated figures will be saved in the `figure/` directory.
``` matlab
App_plot_structure_density          % Plot Figure A.1(a)
plot_parameter_noise            % Plot Figure 1(b)
plot_parameter_lambda           % Plot Figure 1(c)
plot_sample_size                % Plot Figure 2(a)
plot_modality_num               % Plot Figure 2(b)
plot_parameter_dim              % Plot Figure 2(c)
plot_convergence                % Plot Figure 3
plot_fit_curv                   % Plot Figure 4
plot_constructing_graph         % Plot Figure 5
```

## Rerunning the Code to Generate Experimental Results