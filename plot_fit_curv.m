% This code is used to plot the fitted curves for the three modal data.
%%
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
R = [11,5,6,4];
sample_idx = 12;
Marker_set = {"hexagram", "diamond", "square", "pentagram"};
Color_set = [[255, 127, 14]/255; [44, 160, 44]/255; [31, 119, 180]/225; [0.5 0 0.5]];
title_set = {'mRNA', 'ATAC'};
basis = cell(1, 2);
for i = 1:num_M
    basis{i} = create_basis(num_basis(i), basis_type, times);
end
x0 = -1:0.01:1;
for i = 1:num_M
    basis_curv{i} = create_basis(num_basis(i), basis_type, x0);
end
for omics_idx = 1:1
    figure;
    hold on
    for fi = 1:4
        point = log(squeeze(RNA_ATAC_data_time(sample_idx, R(fi), :, omics_idx))'+1);
        coefficient(:,fi) = basis{omics_idx}\point';

        curv = basis_curv{omics_idx} * coefficient(:,fi);
        plot(times, point, 'MarkerSize',10,'Marker',Marker_set{fi},'Color', Color_set(fi,:), 'LineWidth',2,...
            'LineStyle','none', 'DisplayName',strjoin(['Gene:', gene_name(R(fi)), 'data points']));  % 原始数据
        plot(x0, curv, 'LineStyle', '-', 'Color', Color_set(fi,:), 'LineWidth',2, 'DisplayName',strjoin(['Gene:', gene_name(R(fi)), 'fitting curve']));  % 拟合曲线
    end
    
    title(title_set{omics_idx}, 'FontWeight','bold','FontName','Times New Roman')
    xlabel('Time (day)', 'FontWeight','bold','FontName','Times New Roman');
    set(gca,'FontName','Times New Roman','FontSize',26,'FontWeight','bold');
    % legend("show")
    for i1 = 1:4
        for j1 = 1:4
            distanceMatrix(i1, j1, omics_idx) = norm(coefficient(:, i1) - coefficient(:, j1));  % 计算欧氏距离
        end
    end
end

% plot_distance_heatmap.m
% 等价于你那段 R corrplot 代码

% 读取 mat 文件
% S = load("result/fit_curv.mat");           % 里面应含 distanceMatrix
dis = distanceMatrix;                   % 4x4x3

labels = {"CD83","ITGAE","FAS","HLA-E"};
title_set = {"mRNA","ATAC","Protein"};

[n,~,K] = size(dis);

for dis_idx = 1:K
    dis1 = dis(:,:,dis_idx);

    % --------- 对角线替换为第二小 unique 值（对应 R 逻辑） ----------
    u = unique(dis1(:));
    u = sort(u);
    second_smallest = u(2);
    dis1(1:n+1:end) = second_smallest;

    % --------- 颜色与色条范围（对应 col.lim） ----------
    clim = [min(dis1(:))*0.8, max(dis1(:))*1.2];

    % --------- col1: #FF7F0E -> white -> #2CA02C (10级) ----------
    c_orange = [255,127,14]/255;
    c_white  = [1,1,1];
    c_green  = [44,160,44]/255;

    t = linspace(0,1,10)';
    cmap = zeros(10,3);
    for k = 1:10
        if t(k) <= 0.5
            a = t(k)/0.5;
            cmap(k,:) = (1-a)*c_orange + a*c_white;
        else
            a = (t(k)-0.5)/0.5;
            cmap(k,:) = (1-a)*c_white + a*c_green;
        end
    end

    % --------- 画布 ----------
    fig = figure('Units','inches','Position',[1 1 20 18],'Color','w');
    ax = axes(fig); hold(ax,'on');

    colormap(ax, cmap);
    caxis(ax, clim);

    % 坐标系设置：让(1,1)在左上角，符合 R corrplot
    axis(ax,'ij');
    axis(ax,[0.5 n+0.5 0.5 n+0.5]);
    axis(ax,'square');

    set(ax, 'XTick',[],'YTick',[]);

    % --------- 灰色网格（每个 cell 一个方框） ----------
    for k = 0.5:1:n+0.5
        plot(ax,[0.5 n+0.5],[k k],'Color',[0.82 0.82 0.82],'LineWidth',1.2);
        plot(ax,[k k],[0.5 n+0.5],'Color',[0.82 0.82 0.82],'LineWidth',1.2);
    end

    % --------- 上三角：圆（颜色+大小） ----------
    % 模拟 corrplot circle：圆面积 ~ 数值的归一化
    vmin = min(dis1(:));
    vmax = max(dis1(:));

    minS = 800;    % 最小圆面积（可调）
    maxS = 18000;  % 最大圆面积（可调）

    for i = 1:n
        for j = i+1:n
            val = dis1(i,j);
            % 归一化到[0,1]
            a = (val - vmin) / (vmax - vmin + eps);
            Sarea = minS + a*(maxS-minS);

            scatter(ax, j, i, Sarea, val, ...
                'filled','MarkerEdgeColor','none', ...
                'MarkerFaceAlpha',0.9);
        end
    end

    % --------- 下三角：数字 ----------
    for i = 2:n
        for j = 1:i-1
            text(ax, j, i, sprintf('%.2f', dis1(i,j)), ...
                'HorizontalAlignment','center', ...
                'FontSize',40,'FontWeight','bold', ...
                'FontName','Times New Roman', ...
                'Color','k');
        end
    end
    % --------- 对角线：红色基因名 ----------
    for i = 1:n
        text(ax, i, i, labels{i}, ...
            'HorizontalAlignment','center', ...
            'FontSize',40,'FontWeight','bold', ...
            'FontName','Times New Roman', ...
            'Color','r');
    end

    % --------- 标题 ----------
    title(ax, title_set{dis_idx}, ...
        'FontSize',48,'FontWeight','bold', ...
        'FontName','Times New Roman');

    % --------- 右侧色条 ----------
    cb = colorbar(ax,'eastoutside');
    cb.FontSize = 20;
    cb.FontName = 'Times New Roman';

    % --------- 导出 PDF（矢量） ----------
    exportgraphics(fig, sprintf("heatmap%d.pdf", dis_idx), ...
        "ContentType","vector");
    % close(fig);
end