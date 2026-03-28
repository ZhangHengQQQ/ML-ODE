# Project Structure Overview

This project contains the source code for all numerical experiments presented in the paper *Multilinear Ordinary Differential Equations for Inferring Gene Regulatory Network from Multimodal Functional Data*. 

The folder structure is as follows:

```text
.
├── appendix_result                 # Experimental results reported in the appendix
├── figure                          # Figures corresponding to experimental results in the main text
├── function                        # Functions required for running the code
├── log                             # Log files generated during execution
├── real_data                       # Files related to real-world datasets
├── simulation_data                 # Generated simulation data
├── simulation_result               # Experimental results corresponding to simulation data
├── construct_GRN_HSC.m             # Construct GRN for HSC cell type
├── convergence_analysis.m          # Convergence analysis of the algorithm
├── download_main_results.sh        # Download precomputed results
├── modality_num.m                  # Investigate the effect of the number of modalities
├── parameter_dim_with_obj_DB.m     # Investigate the effect of the number of basis functions
├── parameter_dim_with_obj.m        # Investigate the effect of the number of basis functions
├── parameter_lambda.m              # Investigate the effect of the hyperparameter $\lambda$
├── parameter_noise.m               # Investigate the effect of data noise
├── parameter_structure_density.m   # Investigate the effect of structural density
├── sample_size.m                   # Investigate the effect of sample size
├── plot_constructing_graph.m       # Plot the constructed GRN
├── plot_convergence.m              # Plot convergence curves
├── plot_fit_curv.m                 # Plot examples of real data fitting
├── plot_modality_num.m             # Plot the effect of the number of modalities
├── plot_parameter_dim.m            # Plot the effect of the number of basis functions
├── plot_parameter_lambda.m         # Plot the effect of the hyperparameter $\lambda$
├── plot_parameter_noise.m          # Plot the effect of data noise
├── plot_sample_size.m              # Plot the effect of sample size
├── plot_structure_density.m        # Plot the effect of structural density
└── README.md                       # README
```

# Reproducing Experimental Results in the Main Text
**Note:** Due to the long runtime of the code, we provide two options:
[directly viewing the precomputed results](#directly-viewing-experimental-results) or
[rerunning the experiments to regenerate the results](#rerunning-the-code-to-generate-experimental-results).

## Directly Viewing Experimental Results
For convenience, we provide the final results obtained from our experiments.

First, please run `bash download_main_results.sh` in the current directory. (**Note:** This script depends on the `gdown` Python package; please install it via `pip install gdown`. If the script fails, you can manually download `main_results.zip` from [this Google Drive link](https://drive.google.com/drive/folders/1IjVVZAlwqhJy9Mzeeve6rO7Lqym9tvEG?usp=sharing), unzip it in the current directory.)

Then, by sequentially executing the following scripts in the MATLAB command window, the experimental results will be directly displayed.
All generated figures will be saved in the `figure/` directory.
``` matlab
plot_structure_density          % Plot Figure 1(a)
plot_parameter_noise            % Plot Figure 1(b)
plot_parameter_lambda           % Plot Figure 1(c)
plot_sample_size                % Plot Figure 1(d)
plot_modality_num               % Plot Figure 1(e)
plot_parameter_dim              % Plot Figure 1(f)
plot_convergence                % Plot Figure 2
plot_fit_curv                   % Plot Figure 3
plot_constructing_graph         % Plot Figure 4
```

## Rerunning the Code to Generate Experimental Results
The following code requires MATLAB R2025a and the Parallel Computing Toolbox to run.

By following the steps below, the experimental results reported in the mian text can be reproduced individually, one by one.

Run the following code with the current directory set to `ml-ode-code-jasa`.
### Figure 1(a)
Sequentially execute the following scripts in the MATLAB command window:
``` matlab
parameter_structure_density     % Compute experimental results
plot_structure_density          % Plot Figure 1(a)
```
### Figure 1(b)
Sequentially execute the following scripts in the MATLAB command window:
```matlab
parameter_noise                 % Compute experimental results
plot_parameter_noise            % Plot Figure 1(b)
```
### Figure 1(c)
Sequentially execute the following scripts in the MATLAB command window:
```matlab
parameter_lambda                % Compute experimental results
plot_parameter_lambda           % Plot Figure 1(c)
```
### Figure 1(d)
Sequentially execute the following scripts in the MATLAB command window:
```matlab
sample_size                     % Compute experimental results
plot_sample_size                % Plot Figure 1(d)
```
### Figure 1(e)
Sequentially execute the following scripts in the MATLAB command window:
```matlab
modality_num                    % Compute experimental results (this script may take a long time)
plot_modality_num               % Plot Figure 1(e)
```
### Figure 1(f)
Sequentially execute the following scripts in the MATLAB command window:
```matlab
parameter_dim_with_obj_DB       % Compute experimental results (this script may take a long time)
parameter_dim_with_obj          % Compute experimental results (this script may take a long time)
plot_parameter_dim              % Plot Figure 1(f)
```
### Figure 2
Sequentially execute the following scripts in the MATLAB command window:
```matlab
convergence_analysis            % Compute experimental results
plot_convergence                % Plot Figure 2
```
### Figure 3
Execute the following script in the MATLAB command window.
```matlab
plot_fit_curv                   % Plot Figure 3
```
### Figure 4
Sequentially execute the following scripts in the MATLAB command window:
```matlab
construct_GRN_HSC               % Compute experimental results
plot_constructing_graph         % Plot Figure 4
```

# Reproducing Experimental Results in the Appendix
The procedures for reproducing the experimental results in the appendix are provided in the `appendix_result\`.
Please refer to [`appendix_result\README.md`](appendix_result/README.md) for detailed instructions.