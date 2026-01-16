# Reproducing Experimental Results in the Appendix

该文件夹存放了所有附录中的实验过程及结果，其结构如下：

```text
.
├── figure          # 该文件存放所有附录中所有实验结果的图片
├── log# 该文件夹存放了运行程序时产生的日志
├── simulation_data# 该文件夹存放生成的模拟数据
├── simulation_result# 该文件夹存放模拟数据对应的实验结果
├── App_compar_method_HSC.R# 对比方法在HSC细胞类型上构建GRN的准确度
├── App_compar_method_MasP.R# 对比方法在MasP细胞类型上构建GRN的准确度
├── App_compar_method_MkP.R# 对比方法在MkP细胞类型上构建GRN的准确度
├── App_compar_method_NeuP.R# 对比方法在NeuP细胞类型上构建GRN的准确度
├── App_construct_GRN_HSC.m# 提出的方法在HSC细胞类型上构建GRN的准确度
├── App_construct_GRN_MasP.m# 提出的方法在MasP细胞类型上构建GRN的准确度
├── App_construct_GRN_MkP.m# 提出的方法在MkP细胞类型上构建GRN的准确度
├── App_construct_GRN_NeuP.m# 提出的方法在NeuP细胞类型上构建GRN的准确度
├── App_construct_GRN_with_single_HSC.m# 提出的方法在HSC细胞类型上仅使用单个模态构建GRN的准确度
├── App_construct_GRN_with_single_MasP.m# 提出的方法在MasP细胞类型上仅使用单个模态构建GRN的准确度
├── App_construct_GRN_with_single_MkP.m# 提出的方法在MkP细胞类型上仅使用单个模态构建GRN的准确度
├── App_construct_GRN_with_single_NeuP.m# 提出的方法在NeuP细胞类型上仅使用单个模态构建GRN的准确度
├── App_convergence_analysis_bf_m3.m# 探究算法的收敛性
├── App_convergence_analysis_bl_m3.m# 探究算法的收敛性
├── App_convergence_analysis.m# 探究算法的收敛性 
├── App_modality_num.m# 探究模态个数对样本个数的影响 
├── App_parameter_dim_with_obj_DB.m# 探究基函数个数对模型性能的影响
├── App_parameter_dim_with_obj.m# 探究基函数个数对模型性能的影响
├── App_parameter_lambda_bf_m3.m# 探究正则化参数对模型性能的影响
├── App_parameter_lambda_bl_m3.m# 探究正则化参数对模型性能的影响
├── App_parameter_lambda.m# 探究正则化参数对模型性能的影响
├── App_parameter_noise_bf_m3.m# 探究数据噪声对模型性能的影响
├── App_parameter_noise_bl_m3.m# 探究数据噪声对模型性能的影响
├── App_parameter_noise.m# 探究数据噪声对模型性能的影响
├── App_parameter_structure_density_bf_m3.m# 探究结构密度对模型性能的影响
├── App_parameter_structure_density_bl_m3.m# 探究结构密度对模型性能的影响
├── App_parameter_structure_density.m# 探究结构密度对模型性能的影响
├── App_plot_convergence_bf_m3.m# 绘制算法的收敛曲线
├── App_plot_convergence_bl_m3.m# 绘制算法的收敛曲线
├── App_plot_convergence.m# 绘制算法的收敛曲线
├── App_plot_modality_num.m# 绘制模态个数对样本个数的影响
├── App_plot_parameter_dim_bf_node_20.m# 绘制基函数个数对模型性能的影响
├── App_plot_parameter_dim_bf_node_30.m# 绘制基函数个数对模型性能的影响
├── App_plot_parameter_dim_bl_node_20.m# 绘制基函数个数对模型性能的影响
├── App_plot_parameter_dim_bl_node_30.m# 绘制基函数个数对模型性能的影响
├── App_plot_parameter_dim.m# 绘制基函数个数对模型性能的影响
├── App_plot_parameter_lambda_bf_m3.m# 绘制超参数对模型性能的影响
├── App_plot_parameter_lambda_bl_m3.m# 绘制超参数对模型性能的影响
├── App_plot_parameter_lambda.m# 绘制超参数对模型性能的影响
├── App_plot_parameter_noise_bf_m3.m# 绘制数据噪声对模型性能的影响
├── App_plot_parameter_noise_bl_m3.m# 绘制数据噪声对模型性能的影响
├── App_plot_parameter_noise.m# 绘制数据噪声对模型性能的影响
├── App_plot_sample_size_bf_m3.m# 绘制样本个数对模型性能的影响
├── App_plot_sample_size_bl_m3.m# 绘制样本个数对模型性能的影响
├── App_plot_sample_size.m# 绘制样本个数对模型性能的影响
├── App_plot_structure_density_bf_m3.m# 绘制结构密度对模型性能的影响
├── App_plot_structure_density_bl_m3.m# 绘制结构密度对模型性能的影响
├── App_plot_structure_density.m# 绘制结构密度对模型性能的影响
├── App_sample_size_bf_m3.m# 探究样本个数对模型性能的影响
├── App_sample_size_bl_m3.m# 探究样本个数对模型性能的影响
├── App_sample_size.m# 探究样本个数对模型性能的影响
└── README.md#README.md
```
**Note:** Due to the long runtime of the code, we provide two options:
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