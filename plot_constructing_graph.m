clear
close all
load('real_data/result/RNA_ATAC_HSC_real_data_result_graph.mat')
data = RNet';
gene_name = string(gene_name);
% data(data<0.4) = 0;
data(data~=0)=1;
node_idx = findIsolatedVertices(data);
data(node_idx, :) = [];
data(:, node_idx) = [];
gene_name(node_idx) = [];
gene_name = strtrim(gene_name);
writematrix(gene_name, 'real_data/result/high_degrees_gene_name.csv');
G = digraph(data, gene_name);
nodeDegrees = outdegree(G)+indegree(G);
figure1 = figure('Units','inches','Position',[0 0 18 7]);
axes1 = axes('Parent',figure1,...
    'Position',[0 0 1 1]);
rng(1)
h = plot(G, 'NodeFontName','Times New Roman',...
    'NodeFontSize',20,...
    'NodeColor',[255, 127, 14]/255,...
    'ShowArrows','on',...
    'LineWidth',2,...
    'EdgeColor',[0.65,0.65,0.65]*1.1,...
    'EdgeLabel',{},...
    'NodeLabelMode','auto',...
    'Layout',...
    'force', ...
    'ArrowSize',15, ...
    'ArrowPosition', 0.95, ...
    'LineWidth', 2, ...
    MarkerSize = 20+nodeDegrees);
% edgeWeights = abs(G.Edges.Weight);
% lw = 1 + 5 * (edgeWeights - min(edgeWeights)) / ...
%           (max(edgeWeights) - min(edgeWeights) + eps);
% h.LineWidth = lw;
set(axes1, 'Visible', 'off') 
% h.EdgeAlpha = 0.5;
% h.LineStyle(:) = '-';
% h.LineStyle(edgeWeights < 0) = "--";
% scatter(NaN, NaN, 50, 'filled', 'ColorVariable', [255, 127, 14]/255, 'DisplayName', 'Gene node');
% legend('show', 'Location','southeast');
exportgraphics(gcf, 'figure/figure_constructing_graph.pdf', 'ContentType', 'vector'); 
exportgraphics(gcf, 'E:\\博士的论文及文件\\调控网络\\论文\\修改\ML-ODE_jasa-修改\\images\\figure_constructing_graph.pdf', 'ContentType', 'vector'); 
function isolated = findIsolatedVertices(adjMatrix)
    outDegrees = sum(adjMatrix, 2); 
    inDegrees = sum(adjMatrix, 1); 
    % isolated = find(outDegrees == 0 & inDegrees' == 0);
    isolated = outDegrees+inDegrees' < 3;
end
writetable(G.Edges, 'C:\\Users\\16394\\Desktop\\graph.csv')

