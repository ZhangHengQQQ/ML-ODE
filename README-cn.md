
# 项目结构简介
本项目包含论文《Multilinear Ordinary Differential Equations for Inferring Gene Regulatory Network from Multimodal Functional Data》中的所有数值实验的源代码。其文件夹结构如下
```text
.
├── appendix_results                # 该文件夹存放了附录中的实验结果
├── figure                          # 该文件夹存放了正文中实验结果的图
├── function                        # 该文件夹存放了代码运行时必要的函数
├── log                             # 该文件夹存放了代码运行时产生的日志文件
├── real_data                       # 该文件夹存放了真实数据集相关的文件
├── simulation_data                 # 该文件夹存放了生成的模拟数据
├── simulation_result               # 该文件夹存放了模拟数据对应的实验结果
├── construct_GRN_HSC.m             # 针对HSC细胞类型构建GRN
├── convergence_analysis.m          # 算法的收敛性验证
├── modality_num.m                  # 探究模态个数对模型性能的影响
├── parameter_dim_with_obj_DB.m     # 探究基函数个数对模型的影响
├── parameter_dim_with_obj.m        # 探究基函数个数对模型的影响
├── parameter_lambda.m              # 探究超参数$\lambda$对模型性能的影响
├── parameter_noise.m               # 探究数据噪声对模型性能的影响
├── parameter_structure_density.m   # 探究结构密度对模型性能的影响
├── sample_size.m                   # 探究样本个数对模型性能的影响
├── plot_constructing_graph.m       # 绘制构建的GRN
├── plot_convergence.m              # 绘制收敛性曲线
├── plot_fit_curv.m                 # 绘制真实数据的示例
├── plot_modality_num.m             # 绘制模态个数对模型性能的影响
├── plot_parameter_dim.m            # 绘制基函数个数对模型性能的影响
├── plot_parameter_lambda.m         # 绘制超参数$\lambda$对模型性能的影响
├── plot_parameter_noise.m          # 绘制数据噪声对模型性能的影响
├── plot_sample_size.m              # 绘制样本个数对模型性能的影响
├── plot_structure_density.m        # 绘制结构密度对模型性能的影响
└── README.md                       # README
```

# 复现论文正文中的实验结果
考虑到代码运行时间太长，因此我们提供了两种形式，即，直接[查看已经运行好的结果](#直接查看实验结果)和[重新运行实验过程](#重新执行代码产生实验结果)
## 直接查看实验结果
为方面查看我们提供了运行的最终结果，可在MATLAB命令行依次执行以下命令文件，这将直接展示我们的实验结果，其产生的所有的figure都将存放在文件夹`figure/`中。
``` matlab
plot_structure_density          % 绘制Figure 1(a)
plot_parameter_noise            % 绘制Figure 1(b)
plot_parameter_lambda           % 绘制Figure 1(c)
plot_sample_size                % 绘制Figure 2(a)
plot_modality_num               % 绘制Figure 2(b)
plot_parameter_dim              % 绘制Figure 2(c)
plot_convergence                % 绘制Figure 3
plot_fit_curv                   % 绘制Figure 4
plot_constructing_graph         % 绘制Figure 5
```

## 重新执行代码产生实验结果
### Figure 1(a)
在MATLAB命令行中依次执行以下脚本文件
``` matlab
parameter_structure_density     % 计算实验结果
plot_structure_density          % 绘制Figure 1(a)
```
### Figure 1(b)
在MATLAB命令行中依次执行以下脚本文件
```matlab
parameter_noise                 % 计算实验结果
plot_parameter_noise            % 绘制Figure 1(b)
```
### Figure 1(c)
在MATLAB命令行中依次执行以下脚本文件
```matlab
parameter_lambda                % 计算实验结果
plot_parameter_lambda           % 绘制Figure 1(c)
```
### Figure 2(a)
在MATLAB命令行中依次执行以下脚本文件
```matlab
sample_size                     % 计算实验结果
plot_sample_size                % 绘制Figure 2(a)
```
### Figure 2(b)
在MATLAB命令行中依次执行以下脚本文件
```matlab
modality_num                    % 计算实验结果（此脚本运行时间较长）
plot_modality_num               % 绘制Figure 2(b)
```
### Figure 2(c)
在MATLAB命令行中依次执行以下脚本文件
```matlab
parameter_dim_with_obj_DB       % 计算实验结果（此脚本运行时间较长）
parameter_dim_with_obj          %计算实验结果
plot_parameter_dim              % 绘制Figure 2(c)
```
### Figure 3
在MATLAB命令行中依次执行以下脚本文件
```matlab
convergence_analysis            % 计算实验结果
plot_convergence                % 绘制Figure 3
```
### Figure 4
在MATLAB命令行中执行以下脚本文件
```matlab
plot_fit_curv                   % 绘制Figure 4
```
### Figure 5
在MATLAB命令行中依次执行以下脚本文件
```matlab
construct_GRN_HSC               % 构建基因调控网络
plot_constructing_graph         % 绘制Figure 5
```

# 复现论文附录中的实验结果
附录中的实验结果的复现过程均存放在`appendix_results\`，参照`appendix_results\README.md`实现。