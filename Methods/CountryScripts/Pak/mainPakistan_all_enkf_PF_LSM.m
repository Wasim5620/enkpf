% Portable path/output adaptation; algorithm and numerical settings retained.
close all; clear; clc;
rng('default');
addpath(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))),'Function'));

resultsDir = github_country_output('Pak','Results_PF_LSM');
if ~exist(resultsDir,'dir')
    mkdir(resultsDir);
end

figDIR = fullfile(github_country_output('Pak','Legacy_Figures'),'Figures_PF_LSM');
% Create figures directory if it doesn't exist
if ~exist(figDIR, 'dir')
    mkdir(figDIR);
end

%% === Load Data (same for both methods) ===
Data = readtable(fullfile(github_inputs_root(),'Data','Case_Data','covid_data-pak1.xlsx'));

% Extract 1st Peak (20:230)
Data_peak1 = Data(20:230,:);
Active1 = Data_peak1{:,"Active_cases"};
RecoverdAcc1 = Data_peak1{:,"RecAcc"};
Date1 = Data_peak1{:,"date"};

% Extract 2nd Peak (230:375)
Data_peak2 = Data(230:375,:);
Active2 = Data_peak2{:,"Active_cases"};
RecoverdAcc2 = Data_peak2{:,"RecAcc"};
Date2 = Data_peak2{:,"date"};

% Extract 3rd Peak (375:480)
Data_peak3 = Data(375:480,:);
Active3 = Data_peak3{:,"Active_cases"};
RecoverdAcc3 = Data_peak3{:,"RecAcc"};
Date3 = Data_peak3{:,"date"};

% Combined data
Active_combined      = [Active1; Active2; Active3];
RecoverdAcc_combined = [RecoverdAcc1; RecoverdAcc2; RecoverdAcc3];
Date_combined        = [Date1; Date2; Date3];

z_1 = [Active1, RecoverdAcc1]';
z_2 = [Active2, RecoverdAcc2]';
z_3 = [Active3, RecoverdAcc3]';
z_combined = [z_1, z_2, z_3];

%% Common settings

y1fcn = @(x, params) x(:,4);
y2fcn = @(x, params) x(:, 4:5);
paramnames = {'\beta', '\beta_f', '\mu_f', 'I(0)'};
params1 = [0.1, 0.3, 0.01, 22];

tobs1 = length(Active1); T1 = 1:tobs1;
tobs2 = length(Active2); T2 = 1:tobs2;
tobs3 = length(Active3); T3 = 1:tobs3;

Q0 = Active1(1); R0 = RecoverdAcc1(1);
N_pop = 22.1e07;
x0fcn_1 = @(params) [N_pop, N_pop-Q0-R0-params(4), params(4), Q0, R0];

Q20 = Active2(1); R20 = RecoverdAcc2(1);
Q30 = Active3(1); R30 = RecoverdAcc3(1);

%% ====================== LSM METHOD ======================
disp('=== Running LSM Estimation ===');
options_fmin = optimset('Display','off','MaxFunEvals',5000,'MaxIter',5000);
[paramests1_LSM, fval1_lsm] = fminsearch(@(p) sirCost_LSM(T1, p, z_1', x0fcn_1, y2fcn, @modeleq), params1, options_fmin);
paramests1_LSM = abs(paramests1_LSM);
[~, x_synthetic1_LSM] = ode45(@modeleq, T1, [x0fcn_1(paramests1_LSM), paramests1_LSM], [], paramests1_LSM);
y2est1_LSM = y2fcn(x_synthetic1_LSM, paramests1_LSM);

% Wave 2
S20 = x_synthetic1_LSM(end,2);
x0fcn_2 = @(params) [N_pop, S20, params(4), Q20, R20];
[paramests2_LSM, fval2_lsm] = fminsearch(@(p) sirCost_LSM(T2, p, z_2', x0fcn_2, y2fcn, @modeleq), paramests1_LSM, options_fmin);
paramests2_LSM = abs(paramests2_LSM);
[~, x_synthetic2_LSM] = ode45(@modeleq, T2, [x0fcn_2(paramests2_LSM), paramests2_LSM], [], paramests2_LSM);
y2est2_LSM = y2fcn(x_synthetic2_LSM, paramests2_LSM);

% Wave 3
S30 = x_synthetic2_LSM(end,2);
x0fcn_3 = @(params) [N_pop, S30, params(4), Q30, R30];
[paramests3_LSM, fval3_lsm] = fminsearch(@(p) sirCost_LSM(T3, p, z_3', x0fcn_3, y2fcn, @modeleq), paramests2_LSM, options_fmin);
paramests3_LSM = abs(paramests3_LSM);
[~, x_synthetic3_LSM] = ode45(@modeleq, T3, [x0fcn_3(paramests3_LSM), paramests3_LSM], [], paramests3_LSM);
y2est3_LSM = y2fcn(x_synthetic3_LSM, paramests3_LSM);

x_est_LSM = [x_synthetic1_LSM', x_synthetic2_LSM', x_synthetic3_LSM'];

%% ====================== PLE METHOD ======================
disp('=== Running PLE Estimation ===');
[paramests1, fval1] = fminsearch(@(p) sirCost(T1, p, z_1', x0fcn_1, y2fcn, @modeleq), paramests1_LSM, options_fmin);
paramests1 = abs(paramests1);
[~, x_synthetic1] = ode45(@modeleq, T1, [x0fcn_1(paramests1), paramests1], [], paramests1);
y2est1_PLE = y2fcn(x_synthetic1, paramests1);

% Wave 2
S20 = x_synthetic1(end,2);
x0fcn_2 = @(params) [N_pop, S20, params(4), Q20, R20];
[paramests2, fval2] = fminsearch(@(p) sirCost(T2, p, z_2', x0fcn_2, y2fcn, @modeleq), paramests1, options_fmin);
paramests2 = abs(paramests2);
[~, x_synthetic2] = ode45(@modeleq, T2, [x0fcn_2(paramests2), paramests2], [], paramests2);
y2est2_PLE = y2fcn(x_synthetic2, paramests2);

% Wave 3
S30 = x_synthetic2(end,2);
x0fcn_3 = @(params) [N_pop, S30, params(4), Q30, R30];
[paramests3, fval3] = fminsearch(@(p) sirCost(T3, p, z_3', x0fcn_3, y2fcn, @modeleq), paramests2, options_fmin);
paramests3 = abs(paramests3);
[~, x_synthetic3] = ode45(@modeleq, T3, [x0fcn_3(paramests3), paramests3], [], paramests3);
y2est3_PLE = y2fcn(x_synthetic3, paramests3);

x_est_PLE = [x_synthetic1', x_synthetic2', x_synthetic3'];

%% ====================== ENKF ESTIMATION ======================
n_ens  = 200;
error1 = 0.1; % Relative observation error

% Wave 1
% Local covariance at the actual filter center and wave initializer.
[V_pram1, FIM1, covariance_info1] = fit_parameter_covariance( ...
    T1, paramests1_LSM, x0fcn_1, @modeleq, y2fcn, z_1', 'least_squares');
Qk1 = diag(var(x_synthetic1));

[x_hat1, yhat1, theta_hat1, P1, S1, x_hat_i1, ens_his1, param_corr1, constraint_enkf1] = ...
    enkfnew2026(z_1, y2fcn, Qk1, V_pram1, x0fcn_1, paramests1_LSM, n_ens, @modeleq, error1);

% Wave 2
% Local covariance at the actual filter center and wave initializer.
[V_pram2, FIM2, covariance_info2] = fit_parameter_covariance( ...
    T2, paramests2_LSM, x0fcn_2, @modeleq, y2fcn, z_2', 'least_squares');
Qk2 = 1.1 * diag(var(x_synthetic2));

[x_hat2, yhat2, theta_hat2, P2, S2, x_hat_i2, ens_his2, param_corr2, constraint_enkf2] = ...
    enkfnew2026(z_2, y2fcn, Qk2, V_pram2, x0fcn_2, paramests2_LSM, n_ens, @modeleq, error1);

% Wave 3
% Local covariance at the actual filter center and wave initializer.
[V_pram3, FIM3, covariance_info3] = fit_parameter_covariance( ...
    T3, paramests3_LSM, x0fcn_3, @modeleq, y2fcn, z_3', 'least_squares');
Qk3 = diag(var(x_synthetic3));

[x_hat3, yhat3, theta_hat3, P3, S3, x_hat_i3, ens_his3, param_corr3, constraint_enkf3] = ...
    enkfnew2026(z_3, y2fcn, Qk3, V_pram3, x0fcn_3, paramests3_LSM, n_ens, @modeleq, error1);

%% ====================== PARTICLE FILTER ======================
% PF uses a PLE center; evaluate its own Poisson information covariance.
[V_pram_pf1, FIM_pf1, covariance_info_pf1] = fit_parameter_covariance( ...
    T1, paramests1, x0fcn_1, @modeleq, y2fcn, z_1', 'poisson');
[x_hatP1, yhatP1, theta_hatP1, ESS1, Uniq1, constraint_pf1] = particleFilter_G(z_1, y2fcn, Qk1, V_pram_pf1, x0fcn_1, paramests1, n_ens, @modeleq, error1);
% PF uses a PLE center; evaluate its own Poisson information covariance.
[V_pram_pf2, FIM_pf2, covariance_info_pf2] = fit_parameter_covariance( ...
    T2, paramests2, x0fcn_2, @modeleq, y2fcn, z_2', 'poisson');
[x_hatP2, yhatP2, theta_hatP2, ESS2, Uniq2, constraint_pf2] = particleFilter_G(z_2, y2fcn, Qk2, V_pram_pf2, x0fcn_2, paramests2, n_ens, @modeleq, error1);
% PF uses a PLE center; evaluate its own Poisson information covariance.
[V_pram_pf3, FIM_pf3, covariance_info_pf3] = fit_parameter_covariance( ...
    T3, paramests3, x0fcn_3, @modeleq, y2fcn, z_3', 'poisson');
[x_hatP3, yhatP3, theta_hatP3, ESS3, Uniq3, constraint_pf3] = particleFilter_G(z_3, y2fcn, Qk3, V_pram_pf3, x0fcn_3, paramests3, n_ens, @modeleq, error1);

%% ====================== PLOTTING ENKF RESULTS ======================
P_combined = cat(3, P1, P2, P3);
x_hat_combined = [x_hat1, x_hat2, x_hat3];
n_sta_var = size(P_combined, 1);
n_mes = size(z_combined, 2);

variances = zeros(n_sta_var, n_mes);
for i = 1:n_mes
    variances(:, i) = diag(P_combined(:, :, i));
end

std_devs = sqrt(variances);
conf_lower_intr = x_hat_combined - 1.96 * std_devs;
conf_upper_intr = x_hat_combined + 1.96 * std_devs;

% Active Cases Plot (Q)
fig1 = figure('Position', [360 98 600 275]);
pl = plot(1:10, 1:10, 1:10, 1:10); c = get(pl, 'Color'); delete(pl);
hold on;
set(gca, 'FontSize', 12, 'FontWeight', 'bold', 'LineWidth', 1.5, 'YColor', c{1}, 'YGrid', 'on');
ciplot1(conf_lower_intr(4,:), conf_upper_intr(4,:), Date_combined, c{1}, 0.20, 'Confidence Interval');
plot(Date_combined, z_combined(1,:), 'Color', c{2}, 'LineWidth', 2, 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 0.5, 'DisplayName','True');
plot(Date_combined, x_hat_combined(4,:), 'Color', c{1}, 'LineWidth', 1.5, 'LineStyle', '--', 'DisplayName','Estimated value EnKF');
xlabel('Time (days)', 'Interpreter', 'tex', 'FontWeight', 'bold', 'FontSize', 16);
ylabel('Active Cases, Q', 'Interpreter', 'tex', 'FontWeight', 'bold', 'FontSize', 16);
leg = legend('Location', 'NW', 'FontSize', 10, 'Box', 'off');
set(leg, 'Interpreter', 'tex'); set(gca, 'TickLabelInterpreter', 'tex');
xline(Date1(end), '--k', '2nd wave start', 'HandleVisibility', 'off');
xline(Date2(end), '--k', '3rd wave start', 'HandleVisibility', 'off');
axis tight; tightfig(gcf); hold off;
exportgraphics(fig1, fullfile(figDIR, 'Pak_enkf_Q.png'), 'Resolution', 300);
close(fig1);

% Recovered Cases Plot (R)
fig2 = figure('Position', [360 200 600 275]);
hold on;
set(gca, 'FontSize', 11, 'FontWeight', 'bold', 'LineWidth', 1.5, 'YColor', c{1}, 'YGrid', 'on');
ciplot1(conf_lower_intr(5,:), conf_upper_intr(5,:), Date_combined, c{2}, 0.20, 'Confidence Interval');
plot(Date_combined, z_combined(2,:), 'Color', c{2}, 'LineWidth', 1.5, 'LineStyle', '-', 'Marker', 'o', 'MarkerSize', 0.5, 'DisplayName','True');
plot(Date_combined, x_hat_combined(5,:), 'Color', c{1}, 'LineWidth', 1.5, 'LineStyle', '--', 'DisplayName','Estimated value EnKF');
xlabel('Time (days)', 'Interpreter', 'tex', 'FontWeight', 'bold', 'FontSize', 16);
ylabel('Recovered Cases, R', 'Interpreter', 'tex', 'FontWeight', 'bold', 'FontSize', 16);
leg = legend('Location', 'NW', 'FontSize', 10, 'Box', 'off');
set(leg, 'Interpreter', 'tex'); set(gca, 'TickLabelInterpreter', 'tex');
xline(Date1(end), '--k', '2nd wave start', 'HandleVisibility', 'off');
xline(Date2(end), '--k', '3rd wave start', 'HandleVisibility', 'off');
axis tight; box on; tightfig(gcf); hold off;
exportgraphics(fig2, fullfile(figDIR, 'Pak_enkf_R.png'), 'Resolution', 300);
close(fig2);

%% ====================== ENKF vs PF COMPARISON PLOTS ======================
x_hatP_combined = [x_hatP1, x_hatP2, x_hatP3];
yhatP_combined  = [yhatP1, yhatP2, yhatP3];

% Q Comparison
fig3 = figure('Position', [360 98 600 275]);
hold on;
set(gca, 'FontSize', 12, 'FontWeight', 'bold', 'LineWidth', 1.5, 'YGrid', 'on');
plot(Date_combined, z_combined(1,:), 'k-o', 'MarkerSize', 1, 'LineWidth', 1.5, 'DisplayName', 'True');
plot(Date_combined, x_hat_combined(4,:), 'Color', c{1}, 'LineWidth', 2, 'LineStyle', '--', 'DisplayName', 'EnKF');
plot(Date_combined, yhatP_combined(1,:), 'Color', c{2}, 'LineWidth', 2, 'LineStyle', '-.', 'DisplayName', 'PF');
xlabel('Time (days)', 'FontWeight', 'bold', 'FontSize', 16);
ylabel('Active Cases, Q', 'FontWeight', 'bold', 'FontSize', 16);
legend('Location', 'NW', 'FontSize', 11, 'Box', 'off');
xline(Date1(end), '--k', '2nd wave start', 'HandleVisibility', 'off');
xline(Date2(end), '--k', '3rd wave start', 'HandleVisibility', 'off');
axis tight; box on; tightfig(gcf);
exportgraphics(fig3, fullfile(figDIR, 'Pak_enkf_pf_Q.png'), 'Resolution', 300);
close(fig3);

% R Comparison
fig4 = figure('Position', [360 200 600 275]);
hold on;
set(gca, 'FontSize', 11, 'FontWeight', 'bold', 'LineWidth', 1.5, 'YGrid', 'on');
plot(Date_combined, z_combined(2,:), 'k-o', 'MarkerSize', 1, 'LineWidth', 1.5, 'DisplayName', 'True');
plot(Date_combined, x_hat_combined(5,:), 'Color', c{1}, 'LineWidth', 2, 'LineStyle', '--', 'DisplayName', 'EnKF');
plot(Date_combined, yhatP_combined(2,:), 'Color', c{2}, 'LineWidth', 2, 'LineStyle', '-.', 'DisplayName', 'PF');
xlabel('Time (days)', 'FontWeight', 'bold', 'FontSize', 16);
ylabel('Recovered Cases, R', 'FontWeight', 'bold', 'FontSize', 16);
legend('Location', 'NW', 'FontSize', 11, 'Box', 'off');
xline(Date1(end), '--k', '2nd wave start', 'HandleVisibility', 'off');
xline(Date2(end), '--k', '3rd wave start', 'HandleVisibility', 'off');
axis tight; box on; tightfig(gcf);
exportgraphics(fig4, fullfile(figDIR, 'Pak_enkf_pf_R.png'), 'Resolution', 300);
close(fig4);

%% Numerical covariance and compartment-constraint diagnostics
[covarianceDiagnostics, constraintDiagnostics] = save_filter_diagnostics( ...
    resultsDir, {covariance_info1, covariance_info_pf1, covariance_info2, covariance_info_pf2, covariance_info3, covariance_info_pf3}, ...
    {constraint_enkf1, constraint_pf1, constraint_enkf2, constraint_pf2, constraint_enkf3, constraint_pf3}, ...
    [1, 1, 2, 2, 3, 3], ["EnKF", "PF", "EnKF", "PF", "EnKF", "PF"], ...
    {Date1, Date1, Date2, Date2, Date3, Date3});

%% ====================== POSTERIOR CORRELATION HEATMAPS ======================
paramnames_new = {'\beta', '\beta_f', '\mu_f', 'I_0'};
ensHistory = {ens_his1, ens_his2, ens_his3};
paramNamesPlot = {'\beta', '\beta_f', '\mu_f', 'I_0'};
fig_corr = figure('Name', 'Posterior Parameter Correlation Heatmaps', 'Position', [100 200 1200 350]);

for wave = 1:3
    % Extract final parameter ensemble [n_ens x 5]
    ens = ensHistory{wave};
    final_param_ens = squeeze(ens(6:end, :, end))'; 
    
    % Compute correlation matrix
    corrMat = corrcoef(final_param_ens);
    
    subplot(1, 3, wave);
    imagesc(corrMat, [-1 1]);
    colorbar;
    axis square;
    
    set(gca, 'XTick', 1:4, 'XTickLabel', paramNamesPlot, ...
             'YTick', 1:4, 'YTickLabel', paramNamesPlot, ...
             'FontSize', 11, 'FontWeight', 'bold');
    title(sprintf('Wave %d Correlation', wave), 'FontSize', 13, 'FontWeight', 'bold');
    
    % Overlay numerical correlation values in heatmap cells
    for i = 1:4
        for j = 1:4
            val = corrMat(i, j);
            if abs(val) > 0.6
                textColor = 'w';
            else
                textColor = 'k';
            end
            text(j, i, sprintf('%.2f', val), ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', ...
                'Color', textColor, 'FontWeight', 'bold', 'FontSize', 10);
        end
    end
end

sgtitle('Posterior Parameter Correlation Heatmaps', 'FontSize', 14, 'FontWeight', 'bold');
exportgraphics(fig_corr, fullfile(figDIR, 'Pak_enkf_posterior_correlation.png'), 'Resolution', 300);
close(fig_corr);

%% ====================== METRICS & TABLES ======================
obs1 = z_1'; obs2 = z_2'; obs3 = z_3';
yhat1s = yhat1'; yhat2s = yhat2'; yhat3s = yhat3';

% RMSE EnKF
rmse1 = sqrt(mean((obs1(:) - yhat1s(:)).^2));
rmse2 = sqrt(mean((obs2(:) - yhat2s(:)).^2));
rmse3 = sqrt(mean((obs3(:) - yhat3s(:)).^2));

y_obs_all = [obs1; obs2; obs3];
y_est_all = [yhat1s; yhat2s; yhat3s];
rmse_all  = sqrt(mean((y_obs_all(:) - y_est_all(:)).^2));

Wave = ["Wave 1"; "Wave 2"; "Wave 3"; "Overall"];
RMSE_Table = table(Wave, [rmse1; rmse2; rmse3; rmse_all], 'VariableNames', {'Wave', 'RMSE'});
disp('RMSE EnKF'); disp('--------------------'); disp(RMSE_Table);

% AIC EnKF
k = numel(theta_hat1(:,end));
k_total = 3 * k;

lambda1 = max(yhat1s, eps);  NLL1 = sum(lambda1 - obs1.*log(lambda1) + gammaln(obs1+1), 'all'); AIC1_EnKF = 2*k + 2*NLL1;
lambda2 = max(yhat2s, eps);  NLL2 = sum(lambda2 - obs2.*log(lambda2) + gammaln(obs2+1), 'all'); AIC2_EnKF = 2*k + 2*NLL2;
lambda3 = max(yhat3s, eps);  NLL3 = sum(lambda3 - obs3.*log(lambda3) + gammaln(obs3+1), 'all'); AIC3_EnKF = 2*k + 2*NLL3;

lambda_all = max(y_est_all, eps);
NLL_all = sum(lambda_all - y_obs_all.*log(lambda_all) + gammaln(y_obs_all+1), 'all');
AIC_all_EnKF = 2*k_total + 2*NLL_all;

AIC_table = table(Wave, [AIC1_EnKF; AIC2_EnKF; AIC3_EnKF; AIC_all_EnKF], 'VariableNames', {'Wave', 'AIC'});
disp('AIC EnKF'); disp('--------------------'); disp(AIC_table);

% PF Metrics & Comparisons
yhat1s_pf = yhatP1'; yhat2s_pf = yhatP2'; yhat3s_pf = yhatP3';
rmse1_pf = sqrt(mean((obs1(:) - yhat1s_pf(:)).^2));
rmse2_pf = sqrt(mean((obs2(:) - yhat2s_pf(:)).^2));
rmse3_pf = sqrt(mean((obs3(:) - yhat3s_pf(:)).^2));
% Stack time-by-output matrices before flattening so observations align.
y_est_all_pf = [yhat1s_pf; yhat2s_pf; yhat3s_pf];
rmse_all_pf = sqrt(mean((y_est_all_pf - y_obs_all).^2, 'all'));

RMSE_Comp_Table = table(Wave, [rmse1; rmse2; rmse3; rmse_all], [rmse1_pf; rmse2_pf; rmse3_pf; rmse_all_pf], ...
    'VariableNames', {'Wave', 'RMSE_EnKF', 'RMSE_PF'});
disp('=== RMSE Comparison EnKF vs PF ==='); disp(RMSE_Comp_Table);

k_pf = numel(theta_hatP1(:,end)); k_total_pf = 3 * k_pf;
lambda1_pf = max(yhat1s_pf, eps); NLL1_pf = sum(lambda1_pf - obs1.*log(lambda1_pf) + gammaln(obs1+1), 'all'); AIC1_pf = 2*k_pf + 2*NLL1_pf;
lambda2_pf = max(yhat2s_pf, eps); NLL2_pf = sum(lambda2_pf - obs2.*log(lambda2_pf) + gammaln(obs2+1), 'all'); AIC2_pf = 2*k_pf + 2*NLL2_pf;
lambda3_pf = max(yhat3s_pf, eps); NLL3_pf = sum(lambda3_pf - obs3.*log(lambda3_pf) + gammaln(obs3+1), 'all'); AIC3_pf = 2*k_pf + 2*NLL3_pf;

lambda_all_pf = max(y_est_all_pf, eps);
NLL_all_pf = sum(lambda_all_pf - y_obs_all.*log(lambda_all_pf) + gammaln(y_obs_all+1), 'all');
AIC_all_pf = 2*k_total_pf + 2*NLL_all_pf;

AIC_Comp_Table = table(Wave, [AIC1_EnKF; AIC2_EnKF; AIC3_EnKF; AIC_all_EnKF], [AIC1_pf; AIC2_pf; AIC3_pf; AIC_all_pf], ...
    'VariableNames', {'Wave', 'AIC_EnKF', 'AIC_PF'});
disp('=== AIC Comparison EnKF vs PF ==='); disp(AIC_Comp_Table);

% Parameter Output Table
theta_enkf1 = mean(theta_hat1, 2);
theta_enkf2 = mean(theta_hat2, 2);
theta_enkf3 = mean(theta_hat3, 2);

Parameter_Table_EnKF = table([1; 2; 3], ...
    [theta_enkf1(1); theta_enkf2(1); theta_enkf3(1)], ...
    [theta_enkf1(2); theta_enkf2(2); theta_enkf3(2)], ...
    [theta_enkf1(3); theta_enkf2(3); theta_enkf3(3)], ...
    [theta_enkf1(4); theta_enkf2(4); theta_enkf3(4)], ...
    'VariableNames', {'Wave', 'beta', 'beta_f', 'mu_f', 'I0'});
disp('Parameters EnKF'); disp('--------------------'); disp(Parameter_Table_EnKF);

% Save tables to Excel
countryName = 'Pak'; % Change to 'South_Korea', 'Japan', 'Pakistan'
excelFile = fullfile(resultsDir, sprintf('%s_enkf_tables.xlsx', countryName));
% excelFile = fullfile(resultsDir, 'Pak_enkf_tables.xlsx');
writetable(RMSE_Table, excelFile, 'Sheet', 'RMSE');
writetable(AIC_table, excelFile, 'Sheet', 'AIC');
writetable(Parameter_Table_EnKF, excelFile, 'Sheet', 'Parameters');
writetable(RMSE_Comp_Table, excelFile, 'Sheet', 'RMSE_Comparison');
writetable(AIC_Comp_Table, excelFile, 'Sheet', 'AIC_Comparison');

%% ====================== GAUSSIANITY CHECK ======================

fprintf('\n=============================================\n');
fprintf('Parameter Ensemble Gaussianity Check\n');
fprintf('=============================================\n');

gaussianityRows = cell(12, 6);
gaussianityEvolutionRows = cell(3 * 4 * 1000, 6);
mardiaRows = cell(3, 4);
mardiaEvolutionRows = cell(3 * 1000, 8);
gaussianityCount = 0;
gaussianityEvolutionCount = 0;
mardiaCount = 0;
mardiaEvolutionCount = 0;
warning('off', 'all');
for wave = 1:3
    fprintf('\n------------- Wave %d -------------\n', wave);
    ens = ensHistory{wave};
    nSteps = size(ens, 3);
    
    % Distributions Plot
    figure('Name', sprintf('Wave %d Final Parameter Distribution', wave), 'Position', [100 100 1400 600]);
    for k_idx = 1:4
        data = squeeze(ens(5 + k_idx, :, end));
        
        subplot(2, 4, k_idx);
        histogram(data, 'Normalization', 'pdf', 'FaceColor', [0.3 0.6 0.9]); hold on;
        xx = linspace(min(data), max(data), 200);
        plot(xx, normpdf(xx, mean(data), std(data)), 'r', 'LineWidth', 2);
        title(paramnames_new{k_idx}, 'Interpreter', 'tex', 'FontSize', 12);
        xlabel('Value'); ylabel('Density'); grid on;
        
        subplot(2, 4, k_idx + 4);
        qqplot(data);
        title(['QQ ', paramnames_new{k_idx}], 'Interpreter', 'tex', 'FontSize', 12);
        grid on;
        
        [h_val, p_val] = jbtest(data);
        skew_val = skewness(data);
        kurt_val = kurtosis(data);
        gaussianityCount = gaussianityCount + 1;
        gaussianityRows{gaussianityCount, 1} = wave;
        gaussianityRows{gaussianityCount, 2} = paramnames_new{k_idx};
        gaussianityRows{gaussianityCount, 3} = p_val;
        gaussianityRows{gaussianityCount, 4} = skew_val;
        gaussianityRows{gaussianityCount, 5} = kurt_val;
        gaussianityRows{gaussianityCount, 6} = (h_val == 0);
        fprintf('\n%s\n', paramnames_new{k_idx});
        fprintf('JB p-value = %.4f\n', p_val);
        fprintf('Skewness   = %.3f\n', skew_val);
        fprintf('Kurtosis   = %.3f\n', kurt_val);
        if h_val == 0
            fprintf('Approximately Gaussian\n');
        else
            fprintf('Non-Gaussian\n');
        end
    end
    sgtitle(sprintf('Wave %d Final Parameter Ensemble', wave), 'FontSize', 14);
    exportgraphics(gcf, fullfile(figDIR, sprintf('Pak_enkf_pf_paramdist_wave%d.png', wave)), 'Resolution', 300);
    close(gcf);
    
    % Gaussianity Evolution Over Time Plot
    figure('Name', sprintf('Wave %d Gaussianity Evolution', wave), 'Position', [100 100 1200 800]);
    for k_idx = 1:4
        pvalue = zeros(nSteps, 1);
        skew   = zeros(nSteps, 1);
        kurt   = zeros(nSteps, 1);
        
        for t_step = 1:nSteps
            data = squeeze(ens(5 + k_idx, :, t_step));
            [~, pvalue(t_step)] = jbtest(data);
            skew(t_step) = skewness(data);
            kurt(t_step) = kurtosis(data);

            gaussianityEvolutionCount = gaussianityEvolutionCount + 1;
            gaussianityEvolutionRows{gaussianityEvolutionCount, 1} = wave;
            gaussianityEvolutionRows{gaussianityEvolutionCount, 2} = paramnames_new{k_idx};
            gaussianityEvolutionRows{gaussianityEvolutionCount, 3} = t_step;
            gaussianityEvolutionRows{gaussianityEvolutionCount, 4} = pvalue(t_step);
            gaussianityEvolutionRows{gaussianityEvolutionCount, 5} = skew(t_step);
            gaussianityEvolutionRows{gaussianityEvolutionCount, 6} = kurt(t_step);
        end
        
        subplot(4, 3, 3*(k_idx-1) + 1);
        plot(pvalue, 'LineWidth', 2); hold on; yline(0.05, 'r--'); ylim([0 0.6]); grid on;
        ylabel(paramnames_new{k_idx}, 'Interpreter', 'tex'); title('JB p-value');
        
        subplot(4, 3, 3*(k_idx-1) + 2);
        plot(skew, 'LineWidth', 2); hold on; yline(0, 'r--'); grid on; title('Skewness');
        
        subplot(4, 3, 3*(k_idx-1) + 3);
        plot(kurt, 'LineWidth', 2); hold on; yline(3, 'r--'); grid on; title('Kurtosis');
    end
    sgtitle(sprintf('Wave %d Gaussianity Evolution', wave), 'FontSize', 14);
    exportgraphics(gcf, fullfile(figDIR, sprintf('Pak_enkf_pf_gaussianity_wave%d.png', wave)), 'Resolution', 300);
    close(gcf);
   
    % Mardia Multivariate Test
    thetaEns = squeeze(ens(6:end, :, end))';
    [b1p, b2p, zSkew, pSkew, zKurt, pKurt] = mardiaTest(thetaEns);
    mardiaCount = mardiaCount + 1;
    mardiaRows{mardiaCount, 1} = wave;
    mardiaRows{mardiaCount, 2} = pSkew;
    mardiaRows{mardiaCount, 3} = pKurt;
    mardiaRows{mardiaCount, 4} = (pSkew > 0.05 && pKurt > 0.05);

    for t_step = 1:nSteps

    % Parameter ensemble at current time step
    thetaEns_t = squeeze(ens(6:end, :, t_step))';

    % Mardia's multivariate normality test
    [b1p_t, b2p_t, zSkew_t, pSkew_t, zKurt_t, pKurt_t] = ...
        mardiaTest(thetaEns_t);

    mardiaEvolutionCount = mardiaEvolutionCount + 1;

    mardiaEvolutionRows{mardiaEvolutionCount, 1} = wave;
    mardiaEvolutionRows{mardiaEvolutionCount, 2} = t_step;
    mardiaEvolutionRows{mardiaEvolutionCount, 3} = b1p_t;
    mardiaEvolutionRows{mardiaEvolutionCount, 4} = b2p_t;
    mardiaEvolutionRows{mardiaEvolutionCount, 5} = zSkew_t;
    mardiaEvolutionRows{mardiaEvolutionCount, 6} = pSkew_t;
    mardiaEvolutionRows{mardiaEvolutionCount, 7} = zKurt_t;
    mardiaEvolutionRows{mardiaEvolutionCount, 8} = pKurt_t;
    end

    fprintf('\nMardia Multivariate Normality Test\n---------------------------------\n');
    fprintf('Multivariate Skewness  : %.4f\n', b1p);
    fprintf('Skewness Statistic     : %.4f\n', zSkew);
    fprintf('Skewness p-value       : %.4f\n', pSkew);
    fprintf('Multivariate Kurtosis  : %.4f\n', b2p);
    fprintf('Kurtosis Statistic     : %.4f\n', zKurt);
    fprintf('Kurtosis p-value       : %.4f\n', pKurt);
    if pSkew > 0.05 && pKurt > 0.05
        fprintf('Joint distribution: Approximately Multivariate Gaussian\n\n');
    else
        fprintf('Joint distribution: Non-Gaussian\n\n');
    end
end

Gaussianity_Table = cell2table(gaussianityRows(1:gaussianityCount, :), ...
    'VariableNames', {'Wave', 'Parameter', 'JB_p_value', 'Skewness', 'Kurtosis', 'Gaussian'});
Mardia_Table = cell2table(mardiaRows(1:mardiaCount, :), ...
    'VariableNames', {'Wave', 'Mardia_pSkew', 'Mardia_pKurt', 'Joint_Gaussian'});
Gaussianity_Evolution_Table = cell2table(gaussianityEvolutionRows(1:gaussianityEvolutionCount, :), ...
    'VariableNames', {'Wave', 'Parameter', 'TimeStep', 'JB_p_value', 'Skewness', 'Kurtosis'});
Mardia_Evolution_Table = cell2table( ...
    mardiaEvolutionRows(1:mardiaEvolutionCount, :), ...
    'VariableNames', { ...
    'Wave', ...
    'TimeStep', ...
    'Mardia_Skewness', ...
    'Mardia_Kurtosis', ...
    'Mardia_Skew_TestStat', ...
    'Mardia_Skew_pValue', ...
    'Mardia_Kurt_TestStat', ...
    'Mardia_Kurt_pValue'});

writetable(Gaussianity_Table, excelFile, 'Sheet', 'Gaussianity');
writetable(Mardia_Table, excelFile, 'Sheet', 'Mardia');
writetable(Gaussianity_Evolution_Table, excelFile, 'Sheet', 'Gaussianity_Evolution');
writetable(Mardia_Evolution_Table, excelFile, 'Sheet', 'Mardia_Evolution');
warning('on', 'all');

%% ================= PF TEMPORAL DEGENERACY DIAGNOSTICS =================
N_ens = n_ens;

% Normalized ESS (ESS / N)
ESS_norm1 = ESS1 / N_ens;
ESS_norm2 = ESS2 / N_ens;
ESS_norm3 = ESS3 / N_ens;

% Time-step vectors
TimeStep1 = (1:length(ESS1))';
TimeStep2 = (1:length(ESS2))';
TimeStep3 = (1:length(ESS3))';

% Full time-step table for Wave 1
PF_Deg_W1 = table( ...
    repmat("Wave 1", length(ESS1), 1), TimeStep1, ESS1(:), ESS_norm1(:), Uniq1(:), ...
    'VariableNames', {'Wave', 'TimeStep', 'ESS', 'Normalized_ESS', 'Unique_Parent_Particles'});

% Full time-step table for Wave 2
PF_Deg_W2 = table( ...
    repmat("Wave 2", length(ESS2), 1), TimeStep2, ESS2(:), ESS_norm2(:), Uniq2(:), ...
    'VariableNames', {'Wave', 'TimeStep', 'ESS', 'Normalized_ESS', 'Unique_Parent_Particles'});

% Full time-step table for Wave 3
PF_Deg_W3 = table( ...
    repmat("Wave 3", length(ESS3), 1), TimeStep3, ESS3(:), ESS_norm3(:), Uniq3(:), ...
    'VariableNames', {'Wave', 'TimeStep', 'ESS', 'Normalized_ESS', 'Unique_Parent_Particles'});

% Combine full time-series
PF_Degeneracy_Table = [PF_Deg_W1; PF_Deg_W2; PF_Deg_W3];

disp('=== PF Temporal Degeneracy Diagnostics (Sample Rows) ===');
disp(head(PF_Degeneracy_Table, 10));

%% ================= PF DEGENERACY SUMMARY =================
% Resampling rates (fraction of steps where ESS < 0.5 * N)
resample_rate1 = mean(ESS1 < 0.5 * N_ens);
resample_rate2 = mean(ESS2 < 0.5 * N_ens);
resample_rate3 = mean(ESS3 < 0.5 * N_ens);

PF_Degeneracy_Summary = table( ...
    ["Wave 1"; "Wave 2"; "Wave 3"], ...
    [mean(ESS1); mean(ESS2); mean(ESS3)], ...
    [min(ESS1); min(ESS2); min(ESS3)], ...
    [mean(ESS_norm1); mean(ESS_norm2); mean(ESS_norm3)], ...
    [min(ESS_norm1); min(ESS_norm2); min(ESS_norm3)], ...
    [mean(Uniq1); mean(Uniq2); mean(Uniq3)], ...
    [min(Uniq1); min(Uniq2); min(Uniq3)], ...
    [resample_rate1; resample_rate2; resample_rate3], ...
    'VariableNames', { ...
    'Wave', ...
    'Mean_ESS', ...
    'Min_ESS', ...
    'Mean_Normalized_ESS', ...
    'Min_Normalized_ESS', ...
    'Mean_Unique_Parent_Particles', ...
    'Min_Unique_Parent_Particles', ...
    'Resampling_Rate'});

disp('=== PF Degeneracy Summary ===');
disp(PF_Degeneracy_Summary);

% Save to Excel

% excelFile = fullfile(resultsDir, 'korea_enkf_tables.xlsx');
writetable(PF_Degeneracy_Table, excelFile, 'Sheet', 'PF_Degeneracy');
writetable(PF_Degeneracy_Summary, excelFile, 'Sheet', 'PF_Degeneracy_Summary');

%% ================= TEMPORAL DEGENERACY PLOT =================
fig_deg = figure('Name', 'PF Temporal Degeneracy Diagnostics', 'Position', [100 100 1000 600]);

% Normalized ESS
subplot(2, 1, 1);
plot(1:length(ESS_norm1), ESS_norm1, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Wave 1'); hold on;
plot((1:length(ESS_norm2)) + length(ESS_norm1), ESS_norm2, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Wave 2');
plot((1:length(ESS_norm3)) + length(ESS_norm1) + length(ESS_norm2), ESS_norm3, 'g-', 'LineWidth', 1.5, 'DisplayName', 'Wave 3');
yline(0.5, 'k--', 'Resampling Threshold (0.5)', 'LineWidth', 1.2, 'LabelHorizontalAlignment', 'left');
ylabel('Normalized ESS (N_{eff} / N)', 'FontWeight', 'bold', 'FontSize', 12);
title('Temporal Evolution of Particle Filter Effective Sample Size', 'FontSize', 13, 'FontWeight', 'bold');
grid on; legend('Location', 'southeast', 'Box', 'off');
ylim([0 1.05]);

% Unique Parent Particles
subplot(2, 1, 2);
plot(1:length(Uniq1), Uniq1, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Wave 1'); hold on;
plot((1:length(Uniq2)) + length(Uniq1), Uniq2, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Wave 2');
plot((1:length(Uniq3)) + length(Uniq1) + length(Uniq2), Uniq3, 'g-', 'LineWidth', 1.5, 'DisplayName', 'Wave 3');
yline(N_ens, 'k:', 'Full Ensemble Size (N)', 'LineWidth', 1.2);
xlabel('Sequential Assimilation Step (Combined Waves)', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Unique Parent Particles', 'FontWeight', 'bold', 'FontSize', 12);
title('Particle Population Diversity Post-Resampling', 'FontSize', 13, 'FontWeight', 'bold');
grid on;

exportgraphics(fig_deg, fullfile(figDIR, 'pf_temporal_degeneracy_diagnostics.png'), 'Resolution', 300);
close(fig_deg);
