% This code is used to demonstrate the convergence of the Algorithm 1.
clear
close all

%% Set the parameters
noise = 0.1; % Noise coefficient $\xi$
num_samples = 1000; % Number of samples
num_basis = [3, 5, 7]; % Set the number of basis functions for each modality to 5 7, respectively.
num_nodes = 10; % Set the number of variables to 10, 20, 30
edge_density = 0.1;
obj_num_basis = 3; % Number of common space basis functions
basis_type = "fourier"; % fourier or legendre
lambda = 0.1;
str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
save_path = sprintf('simulation_result/synth_convergence_result_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s.mat',...
    num_nodes, num_samples, edge_density, noise, str, basis_type);
load(save_path)
figure;
t = tiledlayout(1,5);    
t.TileSpacing = 'tight';   
t.Padding = 'tight';    
numiter = max_iter;
x = 1:numiter;
LineWidth = 2.5;
FontSize = 22;

nexttile;
plot(x, fval, 'LineWidth', LineWidth, 'Color',[255, 127, 14]/255);
legend('Obj. val. (15)', 'Interpreter','latex', 'EdgeColor', 'none');
set(gca,'FontName','Times New Roman','FontSize',FontSize, 'FontWeight','bold');
grid on

nexttile;
plot(x, kkt_B, 'LineWidth', LineWidth, 'Color',[44, 160, 44]/255);
legend('KKT viol. $B$','Interpreter','latex', 'EdgeColor', 'none');
set(gca,'FontName','Times New Roman','FontSize',FontSize,'FontWeight','bold');
grid on

nexttile;
plot(x, mean(kkt_B_ij), 'LineWidth', LineWidth, 'Color',[31, 119, 180]/255);
legend('KKT viol. $B_{j}$','Interpreter','latex', 'EdgeColor', 'none');
set(gca,'FontName','Times New Roman','FontSize',FontSize,'FontWeight','bold');
grid on

nexttile;
plot(x, err_B, 'LineWidth', LineWidth, 'Color',[0.5 0 0.5]);
legend('$\|B^{t+1}-B^{t}\|_F$', 'Interpreter','latex', 'EdgeColor', 'none');
set(gca,'FontName','Times New Roman','FontSize',FontSize,'FontWeight','bold');
grid on

nexttile;
plot(x, err_B_ij, 'LineWidth', LineWidth, 'Color',[230,98,84]/255);
leg = legend('$\|B^{t+1}_j-B^{t}_j\|_F$', 'Interpreter','latex', 'EdgeColor', 'none');
set(gca,'FontName','Times New Roman','FontSize',FontSize,'FontWeight','bold');
grid on

% title(t, 'Numerical Verification of the Convergence of Algorithm 1', ...
%     'FontName','Times New Roman','FontSize',20,'FontWeight','bold'); 
xlabel(t, 'Number of iterations', 'FontName','Times New Roman','FontSize',20,'FontWeight','bold')


set(gcf,'Units','inches', 'Position',[1 1 17 2.7]);
exportgraphics(gcf, 'figure/App_figure_convergence_bf_m3.pdf', 'ContentType', 'vector');

