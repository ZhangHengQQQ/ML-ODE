Note: This project depends on the MATLAB toolboxes Tensor Toolbox and FDA (Functional Data Analysis). They are included as Git submodules, so please clone the repository with submodules:

`git clone --recurse-submodules https://gitee.com/zhanghengqqq/ml-ode-code.git`

If you have already cloned the repo, run the following in the project root to initialize and update submodules:

`git submodule update --init --recursive`


sample_size

`matlab -nodisplay -nosplash -nodesktop -r "generate_simulation_data(2,[3,5],20000,10,0.1,3,0.1,'fourier'); exit;"`
`matlab -nodisplay -nosplash -nodesktop -r "generate_simulation_data(2,[3,5],20000,20,0.1,3,0.1,'fourier'); exit;"`
`matlab -nodisplay -nosplash -nodesktop -r "generate_simulation_data(2,[3,5],20000,30,0.1,3,0.1,'fourier'); exit;"`

`matlab -nodisplay -nosplash -nodesktop -r "generate_simulation_data(2,[3,5],20000,10,0.1,3,0.1,'legendre'); exit;"`
`matlab -nodisplay -nosplash -nodesktop -r "generate_simulation_data(2,[3,5],20000,20,0.1,3,0.1,'legendre'); exit;"`
`matlab -nodisplay -nosplash -nodesktop -r "generate_simulation_data(2,[3,5],20000,30,0.1,3,0.1,'legendre'); exit;"`
