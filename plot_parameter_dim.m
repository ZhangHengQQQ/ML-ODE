% This code is used to plot the effect of the number of basis functions on performance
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
%% load data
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
%% load data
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

%% set figure
figL = figure('Units','inches','Position',[0 0 7 7],'Color','w');
% ====== size ======
m = size(AUC_mean_noDB,1);
AUC_mean_noDB = AUC_mean_noDB(1:m-1, 2:m);
AUC_mean_DB = AUC_mean_DB(1:m-1, 2:m);
m = size(AUC_mean_noDB,1);
n = m + 1;                 

% ====== set colormap ======
t  = linspace(0,1,100)';
cmap_r = (1-t).*[1 1 1] + t.*([31, 119, 180]/225);  
cmap_r = cmap_r(5:80,:);

cmap_l = (1-t).*[1 1 1] + t.*([44,160,44]/255); 
cmap_l = cmap_l(5:100,:);

% ====== ======
% color_lim_r = [min(AUC_mean_noDB(:))*0.8,  max(AUC_mean_noDB(:))*1.2];
% color_lim_l = [min(AUC_mean_DB(:))*0.8, max(AUC_mean_DB(:))*1.2];
color_lim_r = [0.5, 1];
color_lim_l = [0.5, 1];

% ====== set axes======
axPos = [0.08 0.08 0.72 0.84];  

axC = axes(figL,'Position',axPos,'Color','none','Visible','off'); 
axS = axes(figL,'Position',axPos,'Color','none','Visible','off'); 
axT = axes(figL,'Position',axPos,'Color','none'); 


axs = [axC,axS,axT];
for ax = axs
    hold(ax,'on');
    axis(ax,'ij');
    axis(ax,[0.5 n+0.5 0.5 n+0.5]);
    axis(ax,'square');
    set(ax,'XTick',[],'YTick',[]);
end

% ====== set colormap/clim ======
colormap(axC, cmap_r);  
clim(axC, color_lim_r);
colormap(axS, cmap_l);  
clim(axS, color_lim_l);

% ====== ======
for k = 0.5:1:n+0.5
    plot(axT,[0.5 n+0.5],[k k],'Color',[0.82 0.82 0.82],'LineWidth',1.0);
    plot(axT,[k k],[0.5 n+0.5],'Color',[0.82 0.82 0.82],'LineWidth',1.0);
end

% ====== ======
vmin = min([AUC_mean_noDB(:);AUC_mean_DB(:)]);
vmax = max([AUC_mean_noDB(:);AUC_mean_DB(:)]);
minS = 150; maxS = 800;
% 
dx = 0.23;  dy = 0.23;
for i = 1:m
    for j = i:m
        xc = i;
        yc = n - j;
        valC = AUC_mean_noDB(i,j);
        aC = (valC - vmin)/(vmax - vmin + eps);
        scatter(axC, xc, yc, maxS, valC, 'filled', ...
            'MarkerEdgeColor','none','MarkerFaceAlpha',0.9);

        % text(axT, xc, yc, sprintf('%.2f', valC), ...
        %     'HorizontalAlignment','center', ...
        %     'FontSize',18,'FontWeight','bold', ...
        %     'FontName','Times New Roman','Color','k');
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

% ====== ======
label = 1:n;
for k = 1:n
    text(axT, k, n-k+1, num2str(label(k)), ...
        'HorizontalAlignment','center', ...
        'FontSize',36,'FontWeight','bold', ...
        'FontName','Times New Roman', 'Color', [255, 127, 14]/255);
end
% ==============
xlabel(axT, '$d_1$','Interpreter','latex', 'FontSize', 36, 'FontWeight', 'bold', 'Color', [255, 127, 14]/255);
ylabel(axT, '$d_2$','Interpreter','latex', 'FontSize', 36, 'FontWeight', 'bold', 'Color', [255, 127, 14]/255);
% ====== ======
cc = colorbar(axC, 'Location', 'northoutside', 'FontWeight','bold', ...
    'FontName','Times New Roman','FontSize',26, 'Ticks', 0.5:0.1:1);
cc.Label.String = 'AUC';
cs = colorbar(axS, 'Location', 'eastoutside', 'FontWeight','bold', ...
    'FontName','Times New Roman','FontSize',26, 'Ticks', 0.5:0.1:1);
cs.Label.String = 'AUC';
axC.Position = axPos;
axS.Position = axPos;

%% export
uistack(axT,'top');
exportgraphics(gcf, 'figure/figure_dim.pdf', 'ContentType', 'vector'); 

