% This code is used to show the effect of the number of samples on the performance of the model.
clear
close all
%%
samples_set = 200:200:4000; % Set the number of samples to vary from 50 to 1000 in steps of 50.
noise = 0.1; % Noise coefficient $\xi$
num_samples = 4000; % Number of samples
num_basis = [3, 5, 7]; % Number of basis functions for each modal
num_nodes_set = [10, 20, 30]; % Set the number of variables to 10, 20, 30
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 3; % Number of common space basis functions
basis_type = "fourier"; % fourier or legendre
%% 
color_set = {[255, 127, 14]/255; [44, 160, 44]/255; [31, 119, 180]/225};
marker_set = {'square', '>', 'o'};
figure;
hold on;
for j= 1:length(num_nodes_set)
    num_nodes = num_nodes_set(j);
    result_path = 'result\';
    str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
    file_name = sprintf('simulation_result/synth_sample_size_result_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s.mat',...
        num_nodes, num_samples, edge_density, noise, str, basis_type);
    load(file_name,'AUC')
    auc_val = cell2mat(AUC');
    auc_mean = mean(auc_val);
    auc_std = std(auc_val);
    h_plot(j) = plot(samples_set, auc_mean,  'Color', color_set{j}, 'MarkerSize',8,...
        'Marker',marker_set{j}, LineWidth=2);
    fill([samples_set fliplr(samples_set)], [auc_mean+auc_std fliplr(auc_mean-auc_std)], ...
        color_set{j}, 'FaceAlpha', 0.1, 'EdgeColor', 'none');

end
legend(h_plot, {'$p=10$','$p=20$','$p=30$'}, 'Interpreter','latex','Location','southeast');
xlim([samples_set(1), samples_set(end)])
ylim([0.5,1])
xlabel('$n$','Interpreter','latex');
ylabel('AUC');
grid on
hold off;
set(gca,'FontName','Times New Roman','FontSize',24,'FontWeight','bold');

set(gcf,'Units','inches', 'Position',[1 1 7 5]);
exportgraphics(gcf, 'figure/App_figure_sample_size_bf_m3.pdf', 'ContentType', 'vector'); 


