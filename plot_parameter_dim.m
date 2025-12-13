% This code is used to explore the effect of basis number on model performance.
clear
close all
addpath('function/')
%% Set the necessary parameters
% noise = 0.1; % Set of the noise parameters $\xi$.
% num_samples = 500; % Number of samples
% % num_basis_set = 1:6; % Number of basis functions for each modal
% num_nodes_set = [10, 20, 30]; % Set the number of variables to 10, 20, 30
% edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
% % obj_num_basis = 3; % Number of common space basis functions
% basis_type = "legendre"; % fourier or legendre
% lambda = 0.1;
% num_basis = [5, 6];
% obj_num_basis = min(num_basis);
% num_basis_set={1:num_basis(1), 1:num_basis(2)};
% num_nodes = num_nodes_set(3);
% load_path = sprintf('simulation_result/synth_dim_with_obj_result_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_basis_type_%s.mat',...
%         num_nodes, num_samples, edge_density, noise, basis_type);
% load(load_path)
% 
% AUC_mean = zeros(length(num_basis_set{1}), length(num_basis_set{2}));
% for i = 1:length(AUC)
%     AUC_mean = AUC_mean + AUC{i};
% end
% AUC_mean = AUC_mean/length(AUC);
% AUC_mean = AUC_mean+AUC_mean';

AUC_mean = randn(5,5);
AUC_mean2 = randn(5,5);


figL = figure('Units','inches','Position',[30 0 10 10],'Color','w');
ax = axes(figL, 'Visible', 'off');

% 在指定坐标轴 ax 上画 upper=circle, lower=number 的 corrplot-like 图
n = size(AUC_mean,1)+1;
% --- 对角线替换为第二小 unique 值 ---
u = unique(AUC_mean(:));
u = sort(u);
second_smallest = u(2);
AUC_mean(1:n+1:end) = second_smallest;
% --- 色条范围 ---
color_lim = [min(AUC_mean(:))*0.8, max(AUC_mean(:))*1.2];
% --- col1: orange-white-green ---
% c_orange = [255,127,14]/255;
% c_white  = [1,1,1];
% c_green  = [44,160,44]/255;
% 
% t = linspace(0,1,100)';
% cmap = zeros(100,3);
% for k = 1:100
%     if t(k) <= 0.5
%         a = t(k)/0.5;
%         cmap(k,:) = (1-a)*c_orange + a*c_white;
%     else
%         a = (t(k)-0.5)/0.5;
%         cmap(k,:) = (1-a)*c_white + a*c_green;
%     end
% end
t  = linspace(0,1,100)';
cmap_r_s1 = [1,1,1];   % 起点色
cmap_r_s2 = [230,98,84]/255;    % 终点色（绿）
cmap_r = (1-t).*cmap_r_s1 + t.*cmap_r_s2;   % n×3 的两色渐变色盘
cmap_r = cmap_r(10:90,:);

cmap_l_s1 = [1,1,1];   % 起点色
cmap_l_s2 = [230,98,84]/255;    % 终点色（绿）
cmap_l = (1-t).*cmap_l_s1 + t.*cmap_l_s2;   % n×3 的两色渐变色盘
cmap_l = cmap_l(10:90,:);

hold(ax,'on');
colormap(ax, cmap_r);
clim(ax, color_lim);
axis(ax,'ij');
axis(ax,[0.5 n+0.5 0.5 n+0.5]);
axis(ax,'square');
set(ax, 'XTick',[],'YTick',[]);
% --- 灰色网格 ---
for k = 0.5:1:n+0.5
    plot(ax,[0.5 n+0.5],[k k],'Color',[0.82 0.82 0.82],'LineWidth',1.0);
    plot(ax,[k k],[0.5 n+0.5],'Color',[0.82 0.82 0.82],'LineWidth',1.0);
end
% --- 下三角圆 ---
vmin = min(AUC_mean(:)); vmax = max(AUC_mean(:));
minS = 150; maxS = 3000;  % 子图里圆稍微缩小
for i = 1:n-1
    for j = i:n-1
        val = AUC_mean(i,j);
        a = (val - vmin)/(vmax - vmin + eps);
        Sarea = minS + a*(maxS-minS);
        scatter(ax, j+1, n-i+1, maxS, val, 'filled', ...
            'MarkerEdgeColor','none','MarkerFaceAlpha',0.9);
        text(ax, j+1, n-i+1, sprintf('%.2f', AUC_mean(i,j)), ...
            'HorizontalAlignment','center', ...
            'FontSize',24,'FontWeight','bold', ...
            'FontName','Times New Roman','Color','k');
    end
end
% --- 上三角方块 ---
for i = 1:n-1
    for j = i:n-1
        val = AUC_mean(i,j);
        a = (val - vmin)/(vmax - vmin + eps);
        Sarea = minS + a*(maxS-minS);
        scatter(ax, i, n-j, maxS, val, 's', 'filled', ...
            'MarkerEdgeColor','none','MarkerFaceAlpha',0.9);
        text(ax, i, n-j, sprintf('%.2f', AUC_mean(i,j)), ...
            'HorizontalAlignment','center', ...
            'FontSize',24,'FontWeight','bold', ...
            'FontName','Times New Roman','Color','k');
    end
end
label=1:n;
for i = 1:n
    text(ax, i, i, num2str(label(i)), ...
        'HorizontalAlignment','center', ...
        'FontSize',16,'FontWeight','bold', ...
        'FontName','Times New Roman');
end
% title(ax, ttl, 'FontSize',28,'FontWeight','bold','FontName','Times New Roman');
colorbar(ax, 'FontWeight','bold','FontName','Times New Roman','FontSize',14);
