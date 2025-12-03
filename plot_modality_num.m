% This code is used to show the effect of the number of modality on the performance of the model.
clear
%%
samples_set = 5000:1000:10000; % Set the number of samples to vary from 100 to 2000 in steps of 100.
noise = 0.1; % Noise coefficient $\xi$
num_samples = 10000; % Number of samples
num_basis_set = {[3, 3],[3, 3, 3],[3, 3, 3, 3],[3, 3, 3, 3, 3],[3, 3, 3, 3, 3, 3]}; % Number of basis functions for each modal
x = 1:length(num_basis_set);
num_nodes = 10; % Set the number of variables to 10, 20, 30
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre
lambda = 0.1;
%% 
color_set = {[255, 127, 14]/255, [44, 160, 44]/255, [31, 119, 180]/225, [1 0 0], ...
    [0 1 0], [0 0 1], [0 1 1], [1 0 1], [1 1 0], [0 0 0]};
marker_set = {'square', '>', 'o', '+', '*', '-', 'x'};
figure;
hold on;
legend_set = cell(1,length(num_basis_set));
for j= 1:length(num_basis_set)
    num_basis = num_basis_set{j};
    result_path = 'result\';
    str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
    file_name = sprintf('simulation_result/synth_modality_num_result_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s.mat',...
        num_nodes, num_samples, edge_density, noise, str, basis_type);
    load(file_name)
    auc_val = cell2mat(AUC');
    % auc_mean = mean(auc_val);
    auc_mean = auc_val;
    auc_std = std(auc_val);
    h_plot(j) = plot(samples_set, auc_mean,  'Color', color_set{j}, 'MarkerSize',6,...
        'Marker',marker_set{j}, LineWidth=1.5);
    fill([samples_set fliplr(samples_set)], [auc_mean+auc_std fliplr(auc_mean-auc_std)], ...
        color_set{j}, 'FaceAlpha', 0.1, 'EdgeColor', 'none');
    legend_set{j} = ['$m=',num2str(length(num_basis)),'$'];

end
legend(h_plot, legend_set, 'Interpreter','latex','Location','southeast');
xlim([samples_set(1), samples_set(end)])
ylim([0.5,1])
xlabel('$n$','Interpreter','latex');
ylabel('AUC');
set(gca,'FontName','Times New Roman','FontSize',18,'FontWeight','bold');
grid on
% show legend
hold off;
% saveas(gcf, 'myfigure.png'); 

