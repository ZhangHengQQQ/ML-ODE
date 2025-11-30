% This code is used to plot the effect of noise parameters $\xi$ on model performance.
%% load data
clear

%% Set the necessary parameters
noise_set = [0,0.2,0.4,0.6,0.8,1,1.2,1.4,1.6,1.8,2,2.2,2.4,2.6,2.8,3]; % Set of the noise parameters $\xi$.
x = 1:length(noise_set);
num_samples = 500; % Number of samples
num_basis = [3, 5]; % Number of basis functions for each modal
num_nodes_set = [10, 20, 30]; % Set the number of variables to 10, 20, 30
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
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
    file_name = sprintf('simulation_result/synth_noise_result_nodes_%d_samples_%d_density_%0.1f_num_basis_%s_basis_type_%s.mat',...
        num_nodes, num_samples, edge_density, str, basis_type);
    load(file_name)
    auc_val = cell2mat(AUC');
    auc_mean = mean(auc_val);
    auc_std = std(auc_val);
    h_plot(j) = plot(x, auc_mean,  'Color', color_set{j}, 'MarkerSize',6,...
        'Marker',marker_set{j}, LineWidth=1.5);
    fill([x fliplr(x)], [auc_mean+auc_std fliplr(auc_mean-auc_std)], ...
        color_set{j}, 'FaceAlpha', 0.1, 'EdgeColor', 'none');
end
legend(h_plot, {'$p=10$','$p=20$','$p=30$'}, 'Interpreter','latex','Location','southwest');
xlim([1,length(noise_set)])
ylim([0.5,1])
xlabel('$\xi$','Interpreter','latex');
ylabel('AUC');
set(gca,'FontName','Times New Roman','FontSize',18,'FontWeight','bold',...
    'XTickLabel',{'0','0.2','0.4','0.6','0.8','1'});
grid on
hold off;

% 
% path = 'result\';
% name = 'synth_main_myzh_all_node_noise_binahua_result.mat';
% load([path, name])
% mean_AUC(:,end) = [];
% std_AUC(:,end) = [];
% noise_set(end) = [];
% x = 1:length(noise_set);
% y1 = mean_AUC(1, :);
% y2 = mean_AUC(2, :); 
% y3 = mean_AUC(3, :); 
% error1 = std_AUC(1, :); 
% error2 = std_AUC(2, :); 
% error3 = std_AUC(3, :); 
% %% plot
% figure;
% hold on;
% plot(x, y1,  'Color', [255, 127, 14]/255, 'MarkerSize',6,'Marker','square', LineWidth=1.5);
% plot(x, y2, 'Color', [44, 160, 44]/255, 'MarkerSize',6,'Marker','>', LineWidth=1.5);
% plot(x, y3, 'Color', [31, 119, 180]/225, 'MarkerSize',6,'Marker','o', LineWidth=1.5);
% fill([x fliplr(x)], [y1+error1 fliplr(y1-error1)], [255, 127, 14]/255, 'FaceAlpha', 0.1, 'EdgeColor', 'none');
% fill([x fliplr(x)], [y2+error2 fliplr(y2-error2)], [44, 160, 44]/255, 'FaceAlpha', 0.1, 'EdgeColor', 'none');
% fill([x fliplr(x)], [y3+error3 fliplr(y3-error3)], [31, 119, 180]/225, 'FaceAlpha', 0.1, 'EdgeColor', 'none');
% 
% xlim([1,length(noise_set)])
% ylim([0.5,1])
% xlabel('$\xi$','Interpreter','latex');
% ylabel('AUC');
% set(gca,'FontName','Times New Roman','FontSize',18,'FontWeight','bold',...
%     'XTickLabel',{'0','0.2','0.4','0.6','0.8','1'});
% grid on
% legend('$p=10$','$p=20$','$p=30$','Interpreter','latex');
% hold off;

