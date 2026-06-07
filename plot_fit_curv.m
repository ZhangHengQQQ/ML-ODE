% This code is used to plot the fitted curves for the two modal data.
clear
close all
addpath('function')
addpath('function/fda/')
addpath('function/tensor_toolbox/')
%% load data
file_name = 'real_data/data/RNA_ATAC_HSC_real_data.mat';
load(file_name)
time_series_data = RNA_ATAC_data_time;
time = double(time);
times =  2 * (time - min(time)) / (max(time) - min(time)) - 1;
gene_name = strtrim(string(gene_name));
%% parameter
num_basis = [4, 4];
basis_type = "legendre"; % fourier or legendre
[num_samples, num_nodes, ~, num_omics] = size(time_series_data);
% str = num2str([num_basis, obj_num_basis]); str = str(~isspace(str));
num_M = 2;
%%
% R = [11,5,6,4];
% R = [15,50,26,35];
% R = [15,53,26,35];
% R = [15,57,26,35];
% R = [15,58,26,35];
% R = [15,58,61,35];
R = 1:4;
gene_name_set = ["PDAP1", "SNRPB", "ZNF730", "DDOST"];
for i =1:length(R)
    R(i) = find(gene_name==gene_name_set(i));
end
% R=[2, 4, 22,7];
sample_idx = 12;
gene_name_set = gene_name(R);
Marker_set = {"hexagram", "diamond", "square", "pentagram"};
Color_set = [[255, 127, 14]/255; [44, 160, 44]/255; [31, 119, 180]/225; [0.5 0 0.5]];
title_set = {'mRNA', 'ATAC'};
basis = cell(1, 2);
for i = 1:num_M
    basis{i} = create_basis(num_basis(i), basis_type, times);
end
x0 = -1:0.01:1;
basis_curv = cell(1, 2);
for i = 1:num_M
    basis_curv{i} = create_basis(num_basis(i), basis_type, x0);
end
%% plot point and curv
for omics_idx = 1:2
    figure_handle = figure('Units','inches','Position',[1 1 10 5],'Color','w');
    tlo = tiledlayout(1,2,'Padding','tight','TileSpacing','tight');
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');
    coefficient = zeros(num_basis(omics_idx), length(R));
    for fi = 1:length(R)
        % point = log(squeeze(RNA_ATAC_data_time(sample_idx, R(fi), :, omics_idx))'+1);
        point = squeeze(RNA_ATAC_data_time(sample_idx, R(fi), :, omics_idx))';
        coefficient(:,fi) = basis{omics_idx}\point';
        curv = basis_curv{omics_idx} * coefficient(:,fi);
        plot(ax1, times, point, 'MarkerSize',10,'Marker',Marker_set{fi}, ...
            'Color', Color_set(fi,:), 'LineWidth',2,'LineStyle','none', ...
            'DisplayName', strjoin(['Gene:', gene_name(R(fi)), ' data points']));
        plot(ax1, x0, curv, 'LineStyle','-','Color', Color_set(fi,:), ...
            'LineWidth',2, 'DisplayName', strjoin(['Gene:', gene_name(R(fi)), ' fitting curve']));
    end
    xlabel(ax1, 'Time');
    set(ax1,'XTick',[-1,-0.5,0,0.5,1],'FontName','Times New Roman','FontSize',26,'FontWeight','bold');
    distanceMatrix=zeros(length(R), length(R));
    for i1 = 1:length(R)
        for j1 = 1:length(R)
            distanceMatrix(i1,j1,omics_idx) = norm(coefficient(:,i1) - coefficient(:,j1));
        end
    end
    ax2 = nexttile(tlo,2);
    plot_corr_like(ax2, distanceMatrix(:,:,omics_idx), gene_name_set, Color_set);
    xlabel(ax2, 'Distance Matrix', 'FontWeight','bold','FontName','Times New Roman');    
    set(ax2,'FontName','Times New Roman','FontSize',26,'FontWeight','bold');
    ax2.XLabel.Position(2)=5.03;
    % title(tlo, title_set{omics_idx}, 'FontSize',28,'FontWeight','bold','FontName','Times New Roman');
    exportgraphics(gcf, sprintf('figure/fit_curv%d.pdf', omics_idx), 'ContentType', 'vector'); 
end
%% plot lengend
figL = figure('Units','inches','Position',[1 1 20 2],'Color','w');
ax3 = axes(figL, 'Visible', 'off');
hold(ax3, 'on');
for fi = 1:4
    % point = log(squeeze(RNA_ATAC_data_time(sample_idx, R(fi), :, omics_idx))'+1);
    point = squeeze(RNA_ATAC_data_time(sample_idx, R(fi), :, omics_idx))';
    coefficient(:,fi) = basis{omics_idx}\point';
    curv = basis_curv{omics_idx} * coefficient(:,fi);
    plot(ax3, NaN, NaN, 'MarkerSize',10,'Marker',Marker_set{fi}, ...
        'Color', Color_set(fi,:), 'LineWidth',2,'LineStyle','none', ...
        'DisplayName', sprintf('Gene: %s data points\t', gene_name(R(fi))));
    plot(ax3, NaN, NaN, 'LineStyle','-','Color', Color_set(fi,:), ...
        'LineWidth',2, 'DisplayName', sprintf('Gene: %s fitting curve\t', gene_name(R(fi))));
end
set(ax3,'FontName','Times New Roman','FontSize',22,'FontWeight','bold');
leg = legend(ax3,'show', 'NumColumns',4, 'Box','off', 'IconColumnWidth', 40);
exportgraphics(gcf, 'figure/fit_curv_legend.pdf', 'ContentType', 'vector'); 
%% 
function plot_corr_like(ax, dis1, labels, Color_set)
% 在指定坐标轴 ax 上画 upper=circle, lower=number 的 corrplot-like 图
n = size(dis1,1);
% --- 对角线替换为第二小 unique 值 ---
u = unique(dis1(:));
u = sort(u);
second_smallest = u(2);
dis1(1:n+1:end) = second_smallest;
% --- 色条范围 ---
color_lim = [min(dis1(:))*0.8, max(dis1(:))*1.2];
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
c1 = [1,1,1];   % 起点色
c2 = [230,98,84]/255;    % 终点色（绿）
t  = linspace(0,1,100)';
cmap = (1-t).*c1 + t.*c2;   % n×3 的两色渐变色盘
cmap = cmap(10:90,:);
hold(ax,'on');
colormap(ax, cmap);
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
% --- 上三角圆 ---
vmin = min(dis1(:)); vmax = max(dis1(:));
minS = 150; maxS = 3000;  % 子图里圆稍微缩小
for i = 1:n
    for j = i+1:n
        val = dis1(i,j);
        a = (val - vmin)/(vmax - vmin + eps);
        Sarea = minS + a*(maxS-minS);
        scatter(ax, j, i, Sarea, val, 'filled', ...
            'MarkerEdgeColor','none','MarkerFaceAlpha',0.9);
    end
end
% --- 下三角数字 ---
for i = 2:n
    for j = 1:i-1
        text(ax, j, i, sprintf('%.2f', dis1(i,j)), ...
            'HorizontalAlignment','center', ...
            'FontSize',24,'FontWeight','bold', ...
            'FontName','Times New Roman','Color','k');
    end
end
% --- 对角线红字 ---
for i = 1:n
    text(ax, i, i, labels(i), ...
        'HorizontalAlignment','center', ...
        'FontSize',16,'FontWeight','bold', ...
        'FontName','Times New Roman','Color',Color_set(i,:));
end
% title(ax, ttl, 'FontSize',28,'FontWeight','bold','FontName','Times New Roman');
colorbar(ax, 'FontWeight','bold','FontName','Times New Roman','FontSize',14);
end
