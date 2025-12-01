% This code is used to plot the effect of noise parameters $\xi$ on model performance.
%% load data
clear

%% Set the necessary parameters
noise = 0.1; % Noise coefficient $\xi$
num_samples = 500; % Number of samples
num_basis = [3, 5]; % Number of basis functions for each modal
num_nodes_set = [10, 20, 30]; % Set the number of variables to 10, 20, 30
edge_density_set = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre
lambda = 0.1;
%% 
color_set = {[255, 127, 14]/255; [44, 160, 44]/255; [31, 119, 180]/225};
marker_set = {'square', '>', 'o'};
figure;
hold on;
for j= 1:length(num_nodes_set)
    num_nodes = num_nodes_set(j);
    result_path = 'result\';
    str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
    file_name = sprintf('simulation_result/synth_edge_density_result_nodes_%d_samples_%d_noise_%0.1f_num_basis_%s_basis_type_%s.mat',...
        num_nodes, num_samples,  noise, str, basis_type);
    load(file_name)
    auc_val = cell2mat(AUC');
    auc_mean = mean(auc_val);
    auc_std = std(auc_val);
    h_plot(j) = plot(edge_density_set, auc_mean,  'Color', color_set{j}, 'MarkerSize',6,...
        'Marker',marker_set{j}, LineWidth=1.5);
    fill([edge_density_set fliplr(edge_density_set)], [auc_mean+auc_std fliplr(auc_mean-auc_std)], ...
        color_set{j}, 'FaceAlpha', 0.1, 'EdgeColor', 'none');
end
legend(h_plot, {'$p=10$','$p=20$','$p=30$'}, 'Interpreter','latex','Location','southwest');
% xlim([1,length(noise_set)])
xlim([edge_density_set(1), edge_density_set(end)])
ylim([0.5,1])
% xticks(x)
xlabel('$\rho$','Interpreter','latex');
ylabel('AUC');

grid on
hold off;
set(gca, 'FontName','Times New Roman','FontSize',18,'FontWeight','bold');
set(gcf,'PaperUnits','inches',...
      'PaperSize',[7 5],...           % PDF 页面大小
      'PaperPosition',[0 0 7 5],...   % 零边距铺满
      'PaperPositionMode','manual');
print(gcf, 'figure/figure_edge_density.pdf', '-dpdf', '-vector');  % 矢量输出
