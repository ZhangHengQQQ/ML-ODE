# Reproducing Experimental Results in the Appendix

This directory contains all experimental procedures and results presented in the appendix. The structure of the folder is as follows:

```text
.
├── figure                                      # Stores all figures of experimental results in the appendices
├── log                                         # Stores log files generated during program execution
├── simulation_data                             # Stores generated simulation datasets
├── simulation_result                           # Stores experimental results corresponding to the simulation data
├── App_compar_method_HSC.R                     # Accuracy of comparative methods for GRN construction on HSC cell type
├── App_compar_method_MasP.R                    # Accuracy of comparative methods for GRN construction on MasP cell type
├── App_compar_method_MkP.R                     # Accuracy of comparative methods for GRN construction on MkP cell type
├── App_compar_method_NeuP.R                    # Accuracy of comparative methods for GRN construction on NeuP cell type
├── App_construct_GRN_HSC.m                     # Accuracy of the proposed method for GRN construction on HSC cell type
├── App_construct_GRN_MasP.m                    # Accuracy of the proposed method for GRN construction on MasP cell type
├── App_construct_GRN_MkP.m                     # Accuracy of the proposed method for GRN construction on MkP cell type
├── App_construct_GRN_NeuP.m                    # Accuracy of the proposed method for GRN construction on NeuP cell type
├── App_construct_GRN_with_single_HSC.m         # GRN construction accuracy using a single modality on HSC cell type
├── App_construct_GRN_with_single_MasP.m        # GRN construction accuracy using a single modality on MasP cell type
├── App_construct_GRN_with_single_MkP.m         # GRN construction accuracy using a single modality on MkP cell type
├── App_construct_GRN_with_single_NeuP.m        # GRN construction accuracy using a single modality on NeuP cell type
├── App_convergence_analysis_bf_m3.m            # Convergence analysis of the algorithm
├── App_convergence_analysis_bl_m3.m            # Convergence analysis of the algorithm
├── App_convergence_analysis.m                  # Convergence analysis of the algorithm
├── App_modality_num.m                          # Effect of the number of modalities on sample size
├── App_parameter_dim_with_obj_DB.m             # Effect of the number of basis functions on model performance
├── App_parameter_dim_with_obj.m                # Effect of the number of basis functions on model performance
├── App_parameter_lambda_bf_m3.m                # Effect of regularization parameter on model performance
├── App_parameter_lambda_bl_m3.m                # Effect of regularization parameter on model performance
├── App_parameter_lambda.m                      # Effect of regularization parameter on model performance
├── App_parameter_noise_bf_m3.m                 # Effect of data noise on model performance
├── App_parameter_noise_bl_m3.m                 # Effect of data noise on model performance
├── App_parameter_noise.m                       # Effect of data noise on model performance
├── App_parameter_structure_density_bf_m3.m     # Effect of network structure density on model performance
├── App_parameter_structure_density_bl_m3.m     # Effect of network structure density on model performance
├── App_parameter_structure_density.m           # Effect of network structure density on model performance
├── App_plot_convergence_bf_m3.m                # Plot convergence curves of the algorithm
├── App_plot_convergence_bl_m3.m                # Plot convergence curves of the algorithm
├── App_plot_convergence.m                      # Plot convergence curves of the algorithm
├── App_plot_modality_num.m                     # Plot the effect of the number of modalities on sample size
├── App_plot_parameter_dim_bf_node_20.m         # Plot the effect of the number of basis functions on model performance
├── App_plot_parameter_dim_bf_node_30.m         # Plot the effect of the number of basis functions on model performance
├── App_plot_parameter_dim_bl_node_20.m         # Plot the effect of the number of basis functions on model performance
├── App_plot_parameter_dim_bl_node_30.m         # Plot the effect of the number of basis functions on model performance
├── App_plot_parameter_dim.m                    # Plot the effect of the number of basis functions on model performance
├── App_plot_parameter_lambda_bf_m3.m           # Plot the effect of regularization parameters on model performance
├── App_plot_parameter_lambda_bl_m3.m           # Plot the effect of regularization parameters on model performance
├── App_plot_parameter_lambda.m                 # Plot the effect of regularization parameters on model performance
├── App_plot_parameter_noise_bf_m3.m            # Plot the effect of data noise on model performance
├── App_plot_parameter_noise_bl_m3.m            # Plot the effect of data noise on model performance
├── App_plot_parameter_noise.m                  # Plot the effect of data noise on model performance
├── App_plot_sample_size_bf_m3.m                # Plot the effect of sample size on model performance
├── App_plot_sample_size_bl_m3.m                # Plot the effect of sample size on model performance
├── App_plot_sample_size.m                      # Plot the effect of sample size on model performance
├── App_plot_structure_density_bf_m3.m          # Plot the effect of network structure density on model performance
├── App_plot_structure_density_bl_m3.m          # Plot the effect of network structure density on model performance
├── App_plot_structure_density.m                # Plot the effect of network structure density on model performance
├── App_sample_size_bf_m3.m                     # Analyze the effect of sample size on model performance
├── App_sample_size_bl_m3.m                     # Analyze the effect of sample size on model performance
├── App_sample_size.m                           # Analyze the effect of sample size on model performance
├── download_app_results.sh                     # Download precomputed results
└── README.md                                   # Documentation file

```
**Note:** Due to the long runtime of the code, we provide two options: [directly viewing the precomputed results](#directly-viewing-experimental-results) or [rerunning the code to regenerate the results](#rerunning-the-code-to-generate-experimental-results).

## Directly Viewing Experimental Results
For convenience, we provide the final results obtained from our experiments.

First, please run `bash download_app_results.sh` in the current directory. (**Note:** This script depends on the `gdown` Python package; please install it via `pip install gdown`. If the script fails, you can manually download `app_results.zip` from [this Google Drive link](https://drive.google.com/drive/folders/1IjVVZAlwqhJy9Mzeeve6rO7Lqym9tvEG?usp=sharing), unzip it in the current directory.)

By sequentially executing the following scripts in the MATLAB command window, the experimental results will be directly displayed.
All generated figures will be saved in the `figure/` directory.
``` matlab
App_plot_structure_density          % Plot Figure A.1(a)
App_plot_parameter_noise            % Plot Figure A.1(b)
App_plot_parameter_lambda           % Plot Figure A.1(c)
App_plot_sample_size                % Plot Figure A.2(a)
App_plot_modality_num               % Plot Figure A.2(b)
App_plot_parameter_dim              % Plot Figure A.2(c)
App_plot_convergence                % Plot Figure A.3
App_plot_parameter_dim_bl_node_20   % Plot Figure A.4(a)
App_plot_parameter_dim_bl_node_30   % Plot Figure A.4(b)
App_plot_parameter_dim_bf_node_20   % Plot Figure A.5(a)
App_plot_parameter_dim_bf_node_30   % Plot Figure A.5(b)
App_plot_structure_density_bl_m3    % Plot Figure A.6(a)
App_plot_parameter_noise_bl_m3      % Plot Figure A.6(b)
App_plot_parameter_lambda_bl_m3     % Plot Figure A.6(c)
App_plot_structure_density_bf_m3    % Plot Figure A.7(a)
App_plot_parameter_noise_bf_m3      % Plot Figure A.7(b)
App_plot_parameter_lambda_bf_m3     % Plot Figure A.7(c)
App_plot_sample_size_bl_m3          % Plot Figure A.8(a)
App_plot_sample_size_bf_m3          % Plot Figure A.8(b)
App_plot_convergence_bl_m3          % Plot Figure A.9
App_plot_convergence_bf_m3          % Plot Figure A.10
```

## Rerunning the Code to Generate Experimental Results
The following code requires MATLAB R2025a and the Parallel Computing Toolbox to run.

By following the steps below, the experimental results reported in the appendix can be reproduced individually, one by one.

Run the following code with the current directory set to `ml-ode-code/appendix_result`.
### Figure A.1(a)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_structure_density         % Compute experimental results
App_plot_structure_density              % Plot Figure A.1(a)
```
### Figure A.1(b)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_noise                     % Compute experimental results
App_plot_parameter_noise                % Plot Figure A.1(b)
```
### Figure A.1(c)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_lambda                    % Compute experimental results
App_plot_parameter_lambda               % Plot Figure A.1(c)
```
### Figure A.2(a)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_sample_size                         % Compute experimental results
App_plot_sample_size                    % Plot Figure A.2(a)
```
### Figure A.2(b)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_modality_num                        % Compute experimental results ((this script may take a long time))
App_plot_modality_num                   % Plot Figure A.2(b)
```
### Figure A.2(c)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_dim_with_obj_DB           % Compute experimental results ((this script may take a long time))
App_parameter_dim_with_obj              % Compute experimental results ((this script may take a long time))
App_plot_parameter_dim                  % Plot Figure A.2(c)
```
### Figure A.3
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_convergence_analysis                % Compute experimental results
App_plot_convergence                    % Plot Figure A.3
```
### Figure A.4(a)
The corresponding experimental results have already been generated when running `../parameter_dim_with_obj_DB` and `/parameter_dim_with_obj`, so you can directly run the following code in the MATLAB command window:
``` matlab
App_plot_parameter_dim_bl_node_20       % Plot Figure A.4(a)
```
### Figure A.4(b)
The corresponding experimental results have already been generated when running `../parameter_dim_with_obj_DB` and `/parameter_dim_with_obj`, so you can directly run the following code in the MATLAB command window:
``` matlab
App_plot_parameter_dim_bl_node_30       % Plot Figure A.4(b)
```
### Figure A.5(a)
The corresponding experimental results have already been generated when running `../parameter_dim_with_obj_DB` and `/parameter_dim_with_obj`, so you can directly run the following code in the MATLAB command window:
``` matlab
App_plot_parameter_dim_bf_node_20       % Plot Figure A.5(a)
```
### Figure A.5(b)
The corresponding experimental results have already been generated when running `App_parameter_dim_with_obj_DB` and `App_parameter_dim_with_obj`, so you can directly run the following code in the MATLAB command window:
``` matlab
App_plot_parameter_dim_bf_node_30       % Plot Figure A.5(b)
```
### Figure A.6(a)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_structure_density_bl_m3   % Compute experimental results
App_plot_structure_density_bl_m3        % Plot Figure A.6(a)
```
### Figure A.6(b)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_noise_bl_m3               % Compute experimental results
App_plot_parameter_noise_bl_m3          % Plot Figure A.6(b)
```
### Figure A.6(c)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_lambda_bl_m3              % Compute experimental results
App_plot_parameter_lambda_bl_m3         % Plot Figure A.6(c)
```
### Figure A.7(a)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_structure_density_bf_m3   % Compute experimental results
App_plot_structure_density_bf_m3        % Plot Figure A.7(a)
```
### Figure A.7(b)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_noise_bf_m3               % Compute experimental results
App_plot_parameter_noise_bf_m3          % Plot Figure A.7(b)
```
### Figure A.7(c)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_parameter_lambda_bf_m3              % Compute experimental results
App_plot_parameter_lambda_bf_m3         % Plot Figure A.7(c)
```
### Figure A.8(a)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_sample_size_bl_m3                   % Compute experimental results
App_plot_sample_size_bl_m3              % Plot Figure A.8(a)
```
### Figure A.8(b)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_sample_size_bf_m3                   % Compute experimental results
App_plot_sample_size_bf_m3              % Plot Figure A.8(b)
```
### Figure A.9
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_convergence_analysis_bl_m3          % Compute experimental results
App_plot_convergence_bl_m3              % Plot Figure A.9
```
### Figure A.10
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
App_convergence_analysis_bf_m3          % Compute experimental results
App_plot_convergence_bf_m3              % Plot Figure A.10
```
### Table A.2
Before processing the data, please configure the R interpreter with the following dependencies:
#### Environment
- R: `4.4.1`
#### Dependencies
```text
R.matlab=3.7.0
splines=4.4.1
pROC=1.19.0.1
fda=6.3.0
gglasso=1.6
MASS=7.3.65
igraph=2.2.1
grplasso=0.4.7
locfit=1.5.9.12
```
Since some algorithms involve random initialization, the results may differ slightly from those reported in the manuscript. Therefore, it is recommended to run the experiments multiple times.

For the row corresponding to the cell type **MasP** in Table A.2, run the following MATLAB code and R code respectively. The results will be printed in the command window.

```matlab
App_construct_GRN_with_single_MasP                      % Corresponds to the results of MLODE-1 and MLODE-2
App_construct_GRN_MasP                                  % Corresponds to the results of MLODE
```
```R
source("App_compar_method_MasP.R", encoding = "UTF-8")  # Corresponds to the results of CSIEF, SAODE, and SCODE
```


For the row corresponding to the cell type **MkP** in Table A.2, run the following MATLAB code and R code respectively. The results will be printed in the command window.
``` matlab
App_construct_GRN_with_single_MkP                       % Corresponds to the results of MLODE-1 and MLODE-2
App_construct_GRN_MkP                                   % Corresponds to the results of MLODE
```
```R
source("App_compar_method_MkP.R", encoding = "UTF-8")   # Corresponds to the results of CSIEF, SAODE, and SCODE
```


For the row corresponding to the cell type **NeuP** in Table A.2, run the following MATLAB code and R code respectively. The results will be printed in the command window.
``` matlab
App_construct_GRN_with_single_NeuP                      % Corresponds to the results of MLODE-1 and MLODE-2
App_construct_GRN_NeuP                                  % Corresponds to the results of MLODE
```
```R
source("App_compar_method_NeuP.R", encoding = "UTF-8")  # Corresponds to the results of CSIEF, SAODE, and SCODE
```


For the row corresponding to the cell type **HSC** in Table A.2, run the following MATLAB code and R code respectively. The results will be printed in the command window.
``` matlab
App_construct_GRN_with_single_HSC                       % Corresponds to the results of MLODE-1 and MLODE-2
App_construct_GRN_HSC                                   % Corresponds to the results of MLODE
```
```R
source("App_compar_method_HSC.R", encoding = "UTF-8")   # Corresponds to the results of CSIEF, SAODE, and SCODE
```