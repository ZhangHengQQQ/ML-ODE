clear
close all
%% Set the necessary parameters
noise = 0.1; % Set of the noise parameters $\xi$.

num_basis_set = 2:8; % Number of basis functions for each modal
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre
lambda = 0.1;
num_nodes=10;
%%
num_samples = 100; % Number of samples
load_path = sprintf(['simulation_result/synth_dim_with_obj_result_nodes_%d' ...
    '_samples_%d_density_%0.1f_noise_%0.1f_basis_type_%s.mat'],...
        num_nodes, num_samples, edge_density, noise, basis_type);
load(load_path, "AUC")
AUC_mean_noDB = zeros(length(num_basis_set), length(num_basis_set));
for i = 1:length(AUC)
    AUC_mean_noDB = AUC_mean_noDB + AUC{i};
end
AUC_mean_noDB = AUC_mean_noDB/length(AUC);
%%
num_samples = 500; % Number of samples
load_path = sprintf(['simulation_result/synth_dim_with_obj_DB_result_nodes_%d' ...
    '_samples_%d_density_%0.1f_noise_%0.1f_basis_type_%s.mat'],...
        num_nodes, num_samples, edge_density, noise, basis_type);
load(load_path, "AUC")
AUC_mean_DB = zeros(length(num_basis_set), length(num_basis_set));
for i = 1:length(AUC)
    AUC_mean_DB = AUC_mean_DB + AUC{i};
end
AUC_mean_DB = AUC_mean_DB/length(AUC);




% AUC_mean_noDB  = randn(6,6);
% AUC_mean_DB = randn(6,6);

figL = figure('Units','inches','Position',[0 0 7 7],'Color','w');

% ====== 基本尺寸 ======
m = size(AUC_mean_noDB,1);
AUC_mean_noDB = AUC_mean_noDB(1:m-1, 2:m);
AUC_mean_DB = AUC_mean_DB(1:m-1, 2:m);
m = size(AUC_mean_noDB,1);
n = m + 1;                 % 你原来的布局（左上留一行/一列做label）

% ====== 对角线处理（修正步长）======
% u = sort(unique(AUC_mean_noDB(:)));
% second_smallest = u(max(2,1));         % 防止 unique 太少
% AUC_mean_noDB(1:m+1:end)  = second_smallest;

% u2 = sort(unique(AUC_mean_DB(:)));
% second_smallest2 = u2(max(2,1));
% AUC_mean_DB(1:m+1:end) = second_smallest2;

% ====== 两套 colormap ======
t  = linspace(0,1,100)';
cmap_r = (1-t).*[1 1 1] + t.*([31, 119, 180]/225);  % 圆：白->红
cmap_r = cmap_r(5:80,:);

cmap_l = (1-t).*[1 1 1] + t.*([44,160,44]/255); % 方：白->绿（示例）
cmap_l = cmap_l(5:100,:);

% ====== 各自色条范围（各用各的）======
% color_lim_r = [min(AUC_mean_noDB(:))*0.8,  max(AUC_mean_noDB(:))*1.2];
% color_lim_l = [min(AUC_mean_DB(:))*0.8, max(AUC_mean_DB(:))*1.2];
color_lim_r = [0.5, 1];
color_lim_l = [0.5, 1];

% ====== 三层 axes：圆层/方层/网格文字层 ======
axPos = [0.08 0.08 0.72 0.84];  % 留右侧空间放两个colorbar（可调）

axC = axes(figL,'Position',axPos,'Color','none','Visible','off'); % 圆
axS = axes(figL,'Position',axPos,'Color','none','Visible','off'); % 方
axT = axes(figL,'Position',axPos,'Color','none'); % 网格+文字（最上层）

% 统一坐标系
axs = [axC,axS,axT];
for ax = axs
    hold(ax,'on');
    axis(ax,'ij');
    axis(ax,[0.5 n+0.5 0.5 n+0.5]);
    axis(ax,'square');
    set(ax,'XTick',[],'YTick',[]);
end

% ====== 分别设置 colormap/clim ======
colormap(axC, cmap_r);  
clim(axC, color_lim_r);
colormap(axS, cmap_l);  
clim(axS, color_lim_l);

% ====== 网格（画到最上层 axT）======
for k = 0.5:1:n+0.5
    plot(axT,[0.5 n+0.5],[k k],'Color',[0.82 0.82 0.82],'LineWidth',1.0);
    plot(axT,[k k],[0.5 n+0.5],'Color',[0.82 0.82 0.82],'LineWidth',1.0);
end

% ====== 点大小映射（可统一，也可分别）======
vmin = min([AUC_mean_noDB(:);AUC_mean_DB(:)]);
vmax = max([AUC_mean_noDB(:);AUC_mean_DB(:)]);
minS = 150; maxS = 800;

% 每个大格子内：左上方块 + 右下圆 的偏移
dx = 0.23;  dy = 0.23;

for i = 1:m
    for j = i:m
        % 你原布局的格子中心（保留：x=j+1, y=n-i+1）
        xc = i;
        yc = n - j;
        
        % --- 右下圆：用 AUC_mean + cmap_r（画到 axC）---
        valC = AUC_mean_noDB(i,j);
        aC = (valC - vmin)/(vmax - vmin + eps);
        scatter(axC, xc, yc, maxS, valC, 'filled', ...
            'MarkerEdgeColor','none','MarkerFaceAlpha',0.9);

        % text(axT, xc, yc, sprintf('%.2f', valC), ...
        %     'HorizontalAlignment','center', ...
        %     'FontSize',18,'FontWeight','bold', ...
        %     'FontName','Times New Roman','Color','k');

        % % --- 左上方块：用 AUC_mean2 + cmap_l（画到 axS）---
        xs = j + 1;
        ys = n - i + 1;
        valS = AUC_mean_DB(i,j);
        scatter(axS, xs, ys, maxS, valS, 's', 'filled', ...
            'MarkerEdgeColor','none','MarkerFaceAlpha',0.9);

        % text(axT, xs, ys, sprintf('%.2f', valS), ...
        %     'HorizontalAlignment','center', ...
        %     'FontSize',18,'FontWeight','bold', ...
        %     'FontName','Times New Roman','Color','k');
    end
end

% ====== 对角 label（画到 axT）======
label = 1:n;
for k = 1:n
    text(axT, k, n-k+1, num2str(label(k)), ...
        'HorizontalAlignment','center', ...
        'FontSize',34,'FontWeight','bold', ...
        'FontName','Times New Roman', 'Color', [255, 127, 14]/255);
end
% ==============
xlabel(axT, '$d_1$','Interpreter','latex', 'FontSize', 34, 'FontWeight', 'bold', 'Color', [255, 127, 14]/255);
ylabel(axT, '$d_2$','Interpreter','latex', 'FontSize', 34, 'FontWeight', 'bold', 'Color', [255, 127, 14]/255);

% ====== 两个 colorbar（分别挂在各自 axes 上）======
colorbar(axC, 'Location', 'northoutside', 'FontWeight','bold', ...
    'FontName','Times New Roman','FontSize',30, 'Ticks', 0.5:0.1:1);
colorbar(axS, 'Location', 'eastoutside', 'FontWeight','bold', ...
    'FontName','Times New Roman','FontSize',30, 'Ticks', 0.5:0.1:1);
axC.Position = axPos;
axS.Position = axPos;
% cbC.FontWeight='bold'; cbC.FontName='Times New Roman'; cbC.FontSize=14;
% cbC.Label.String = 'Circle (AUC\_mean)';

% cbS = colorbar(axS);
% cbS.FontWeight='bold'; cbS.FontName='Times New Roman'; cbS.FontSize=14;
% cbS.Label.String = 'Square (AUC\_mean2)';
% 
% % 调整两个 colorbar 位置，避免重叠（放右侧并排）
% pC = cbC.Position;
% cbC.Position = [pC(1)+0.02, pC(2), pC(3), pC(4)];
% cbS.Position = [pC(1)+0.07, pC(2), pC(3), pC(4)];

% 让网格文字层在最上面
uistack(axT,'top');
exportgraphics(gcf, 'figure/figure_dim.pdf', 'ContentType', 'vector'); 
exportgraphics(gcf, 'E:\\博士的论文及文件\\调控网络\\论文\\修改\\ML-ODE_jasa-修改\\images\\figure_dim.pdf', 'ContentType', 'vector'); 


