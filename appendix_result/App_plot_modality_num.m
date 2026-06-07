% This code is used to plot the effect of the number of modalities on performance
clear
close all
%%
% samples_set = 50:50:30000; % Set the number of samples to vary from 100 to 2000 in steps of 100.
samples_set_m = {[50:50:10000, 40000], [50:50:10000, 40000], [50:50:10000, 40000], ...
    500:500:40000, 1000:1000:40000};
noise = 0.1; % Noise coefficient $\xi$
num_samples = 40000; % Number of samples
num_basis_set = {[3, 3],[3, 3, 3],[3, 3, 3, 3],[3, 3, 3, 3, 3],[3, 3, 3, 3, 3, 3]}; % Number of basis functions for each modal
x = 1:length(num_basis_set);
num_nodes = 10; % Set the number of variables to 10, 20, 30
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 3; % Number of common space basis functions
basis_type = "fourier"; % fourier or legendre
lambda = 0.1;
samples_set = 50:50:40000;
mean_AUC_all = zeros(length(num_basis_set), length(samples_set));
num_modality = 1:length(num_basis_set);
for i =1:length(num_basis_set)
    num_basis = num_basis_set{i};
    num_modality(i) = length(num_basis);
    samples_set_c = samples_set_m{i};
    str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
    load_path = sprintf(['simulation_result/synth_modality_num_result_nodes_%d' ...
        '_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s.mat'],...
        num_nodes, num_samples, edge_density, noise, str, basis_type);
    load(load_path, 'AUC')
    all_AUC = cell2mat(AUC');
    mean_AUC = mean(all_AUC);
    var_AUC = var(all_AUC);

    if length(samples_set_c) ~= length(samples_set)
        mean_AUC = interp1(samples_set_c, mean_AUC, samples_set, 'linear', 'extrap');
    end
    mean_AUC_all(i, :) = mean_AUC;
end

mean_AUC_all = mean_AUC_all';
mean_AUC_all(mean_AUC_all<0.5) = 0.5;
thr = 0.9;   % 阈值
% ====== 计算块的尺寸（保证有空隙）======
% x 方向：相邻模态默认间隔 1
barW = 0.2;  % 小柱块宽度（<1 就有空隙）

% y 方向：用样本数间距决定高度（不等间距也能跑）
if numel(samples_set) >= 2
    dy = min(diff(samples_set));        % 最小间距
    barH = dy;           % 高度小于间距 -> 有空隙
else
    barH = 1;                  % 只有一个点时随便给
end

% ====== 画图：用 rectangle 画"等高柱块"，FaceColor 由 AUC 决定 ======
figure('Units','inches','Position',[0 0 7 5]); ax = axes; hold(ax,'on'); box(ax,'on');
t  = linspace(0,1,100)';
cmap = (1-t).*[44, 160, 44]/255 + t.*([1 1 1]);
% cmap=cmap(1:99,:);
colormap(ax, cmap);
cmin = min(mean_AUC_all(:)); cmax = max(mean_AUC_all(:));
clim(ax, [cmin cmax]);
cb = colorbar(ax); cb.Label.String = 'AUC';

for j = 1:length(num_basis_set)
    x = j;
    xEdges = [x - barW/2, x + barW/2];
    yEdges = [samples_set(1) , ...
              samples_set(end)];
    image(ax, xEdges, yEdges, mean_AUC_all(:,j), 'CDataMapping','scaled');
end

set(ax, 'YDir', 'normal');

% 坐标轴设置
xlim([0.5, numel(num_modality)+0.5]);
ylim([0, samples_set(end)]);
xticks(ax, 1:numel(num_modality));
xticklabels(string(num_modality));
xlabel('$m$','Interpreter','latex');
yticks(0:5000:samples_set(end));
ylabel('$n$','Interpreter','latex');

% ====== 找每个模态下：从下往上第一个 AUC > thr 的样本数，并连线 ======
xLine = nan(1, numel(num_modality));
yLine = nan(1, numel(num_modality));

for j = 1:numel(num_modality)
    idx = find(mean_AUC_all(:,j) > thr, 1, 'first');  % "从下往上"首个
    if ~isempty(idx)
        xLine(j) = j;
        yLine(j) = samples_set(idx);

        % plot(ax, xLine(j), yLine(j), 'o', 'MarkerFaceColor',[44, 160, 44]/255, 'MarkerSize',7);
        text(ax, xLine(j), yLine(j), sprintf('%d', samples_set(idx)), ...
            'VerticalAlignment','bottom', 'HorizontalAlignment', 'right', 'FontSize',18,'FontWeight','bold', ...
        'FontName','Times New Roman', 'Color',[255, 127, 14]/255);
    end
end

valid = ~isnan(xLine);
plot(ax, xLine(valid), yLine(valid), '*-', 'MarkerSize', 10, 'LineWidth', 2, ...
    'Color', [255, 127, 14]/255);
% legend(, 'Required sample size for AUC > 0.98')
legend(ax, "Minimum sample size" + newline + "for AUC = "+num2str(thr), 'Location', 'northwest')
set(ax, 'FontSize',24,'FontWeight','bold', ...
        'FontName','Times New Roman', 'Layer', 'top')

ax2 = axes('Position', [0.25 0.4 0.25 0.25]);
plot(num_modality, log(yLine), '-o', 'LineWidth', 1.5, 'Color', [31, 119, 180]/225)
xlabel("$m$", 'Interpreter','latex')
ylabel("$\log(n)$", 'Interpreter','latex')
xticklabels(string(num_modality));
grid on
set(ax2, 'FontSize', 14, 'FontWeight','bold', ...
        'FontName','Times New Roman')

exportgraphics(gcf, 'figure/App_figure_modality_num.pdf', 'ContentType', 'vector'); 
% exportgraphics(gcf, ['E:\\博士的论文及文件\\调控网络\\论文\\修改\\' ...
%     'ML-ODE_jasa-修改\\images\\App_figure_modality_num.pdf'], 'ContentType', 'vector'); 



