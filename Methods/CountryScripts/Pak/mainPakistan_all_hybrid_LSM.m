% Portable path/output adaptation; algorithm and numerical settings retained.
%% mainPakistan_all_hybrid_G.m
% Clean EnKF / EnKPF-G analysis for the three COVID-19 waves in Pakistan.
%
% Workflow:
%   PLE/LSM-derived Gaussian parameter prior
%          |
%          +--> EnKF (via enkfnew2026)
%          |
%          +--> EnKPF-G = EnKF update + Gaussian PF likelihood + resampling (via enkfP_G)

close all; clear; clc;
rng(0,'twister');
addpath(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))),'Function'));

resultsDir = github_country_output('Pak','Results_EnKPF_LSM');
if ~exist(resultsDir,'dir')
    mkdir(resultsDir);
end

figDir = github_country_output('Pak','Figures_EnKPF_LSM');
if ~exist(figDir,'dir')
    mkdir(figDir);
end


%% ================================================================
% LOAD DATA
% ================================================================

Data = readtable(fullfile(github_inputs_root(),'Data','Case_Data','covid_data-pak1.xlsx'));

% ---------------- Wave 1 ----------------
Data_peak1 = Data(20:230,:);
Active1 = Data_peak1{:,"Active_cases"};
RecoverdAcc1 = Data_peak1{:,"RecAcc"};
Date1 = Data_peak1{:,"date"};

% ---------------- Wave 2 ----------------
Data_peak2 = Data(230:375,:);
Active2 = Data_peak2{:,"Active_cases"};
RecoverdAcc2 = Data_peak2{:,"RecAcc"};
Date2 = Data_peak2{:,"date"};

% ---------------- Wave 3 ----------------
Data_peak3 = Data(375:480,:);
Active3 = Data_peak3{:,"Active_cases"};
RecoverdAcc3 = Data_peak3{:,"RecAcc"};
Date3 = Data_peak3{:,"date"};


% Combined observations
Active_combined      = [Active1; Active2; Active3];
RecoverdAcc_combined = [RecoverdAcc1; RecoverdAcc2; RecoverdAcc3];
Date_combined        = [Date1; Date2; Date3];

z_1 = [Active1, RecoverdAcc1]';
z_2 = [Active2, RecoverdAcc2]';
z_3 = [Active3, RecoverdAcc3]';
z_combined = [z_1, z_2, z_3];

%% ========================================================================
% 2. MODEL / INITIAL PARAMETER VALUES
% =========================================================================
y1fcn = @(x,params) x(:,4);
y2fcn = @(x,params) x(:, 4:5);
paramnames = {'\beta','\beta_f','\mu_f', 'I(0)'};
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
[paramests1_LSM, fval1_lsm] = fminsearch(@(p) sirCost_LSM(T1,p,z_1',x0fcn_1,y2fcn, @modeleq), params1, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests1_LSM = abs(paramests1_LSM);
[~,x_synthetic1_LSM] = ode45(@modeleq,T1,[x0fcn_1(paramests1_LSM), paramests1_LSM],[],paramests1_LSM);
y2est1_LSM = y2fcn(x_synthetic1_LSM,paramests1_LSM);

% Wave 2
S20 = x_synthetic1_LSM(end,2);
x0fcn_2 = @(params) [N_pop, S20, params(4), Q20, R20];
[paramests2_LSM, fval2_lsm] = fminsearch(@(p) sirCost_LSM(T2,p,z_2',x0fcn_2,y2fcn, @modeleq), paramests1_LSM, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests2_LSM = abs(paramests2_LSM);
[~,x_synthetic2_LSM] = ode45(@modeleq,T2,[x0fcn_2(paramests2_LSM), paramests2_LSM],[],paramests2_LSM);
y2est2_LSM = y2fcn(x_synthetic2_LSM,paramests2_LSM);

% Wave 3
S30 = x_synthetic2_LSM(end,2);
x0fcn_3 = @(params) [N_pop, S30, params(4), Q30, R30];
[paramests3_LSM, fval3_lsm] = fminsearch(@(p) sirCost_LSM(T3,p,z_3',x0fcn_3,y2fcn, @modeleq), paramests2_LSM, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests3_LSM = abs(paramests3_LSM);
[~,x_synthetic3_LSM] = ode45(@modeleq,T3,[x0fcn_3(paramests3_LSM), paramests3_LSM],[],paramests3_LSM);
y2est3_LSM = y2fcn(x_synthetic3_LSM,paramests3_LSM);

x_est_LSM = [x_synthetic1_LSM', x_synthetic2_LSM', x_synthetic3_LSM'];

%% ====================== PLE METHOD ======================
disp('=== Running PLE Estimation ===');
[paramests1, fval1] = fminsearch(@(p) sirCost(T1,p,z_1',x0fcn_1,y2fcn, @modeleq), paramests1_LSM, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests1 = abs(paramests1);
[~,x_synthetic1] = ode45(@modeleq,T1,[x0fcn_1(paramests1), paramests1],[],paramests1);
y2est1_PLE = y2fcn(x_synthetic1,paramests1);

% Wave 2
S20 = x_synthetic1(end,2);
x0fcn_2 = @(params) [N_pop, S20, params(4), Q20, R20];
[paramests2, fval2] = fminsearch(@(p) sirCost(T2,p,z_2',x0fcn_2,y2fcn, @modeleq), paramests1, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests2 = abs(paramests2);
[~,x_synthetic2] = ode45(@modeleq,T2,[x0fcn_2(paramests2), paramests2],[],paramests2);
y2est2_PLE = y2fcn(x_synthetic2,paramests2);

% Wave 3
S30 = x_synthetic2(end,2);
x0fcn_3 = @(params) [N_pop, S30, params(4), Q30, R30];
[paramests3, fval3] = fminsearch(@(p) sirCost(T3,p,z_3',x0fcn_3,y2fcn, @modeleq), paramests2, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests3 = abs(paramests3);
[~,x_synthetic3] = ode45(@modeleq,T3,[x0fcn_3(paramests3), paramests3],[],paramests3);
y2est3_PLE = y2fcn(x_synthetic3,paramests3);

x_est_PLE = [x_synthetic1', x_synthetic2', x_synthetic3'];

%% ========================================================================
% 3. FILTER SETTINGS
% =========================================================================
n = 200;
error1 = 0.10;
nParam = numel(params1);

%% ========================================================================
% 4. WAVE 1: PLE-CENTERED PRIOR -> EnKF + EnKPF-G
% =========================================================================
fprintf('\n============================================================\n');
fprintf('WAVE 1\n');
fprintf('============================================================\n');
% Local covariance at the actual filter center and wave initializer.
[V_pram1, FIM1, covariance_info1] = fit_parameter_covariance( ...
    T1, paramests1, x0fcn_1, @modeleq, y2fcn, z_1', 'poisson');
Qk1 = diag(var(x_synthetic1_LSM,0,1));

% EnKF
[x_hat1, yhat1, theta_hat1, P1, S1, x_hat_i1, ens_his1, param_corr1, constraint_enkf1] = ...
    enkfnew2026(z_1, y2fcn, Qk1, V_pram1, x0fcn_1, paramests1, n, @modeleq, error1); 

% Gaussian EnKPF
[x_hatenkfP1, y_hatenkfP1, theta_hatenkfP1, PenkfP1, SenkfP1, ...
    x_hat_i_enkpf1, theta_hat_i_enkpf1, ens_his_enkpf1, param_corr_enkpf1, constraint_enkpf1] = ...
    enkfP_G(z_1, y2fcn, Qk1, V_pram1, x0fcn_1, paramests1, n, @modeleq, error1); 

residuals1 = yhat1 - z_1;
residualsP1 = y_hatenkfP1 - z_1; 
thetahatMean1 = mean(theta_hatenkfP1, 2)';

%% ========================================================================
% 5. WAVE 2: PLE-CENTERED PRIOR -> EnKF + EnKPF-G
% =========================================================================
fprintf('\n============================================================\n');
fprintf('WAVE 2\n');
fprintf('============================================================\n');
Q20 = Active2(1);
R20 = RecoverdAcc2(1);
S20 = x_hatenkfP1(2,end);
x0fcn_2 = @(params) [N_pop, S20, params(4), Q20, R20];

% Local covariance at the actual filter center and wave initializer.
[V_pram2, FIM2, covariance_info2] = fit_parameter_covariance( ...
    T2, paramests2, x0fcn_2, @modeleq, y2fcn, z_2', 'poisson');
Qk2 = diag(var(x_synthetic2_LSM,0,1));

% EnKF
[x_hat2, yhat2, theta_hat2, P2, S2, x_hat_i2, ens_his2, param_corr2, constraint_enkf2] = ...
    enkfnew2026(z_2, y2fcn, Qk2, V_pram2, x0fcn_2, paramests2, n, @modeleq, error1); 

% Gaussian EnKPF
[x_hatenkfP2, y_hatenkfP2, theta_hatenkfP2, PenkfP2, SenkfP2, ...
    x_hat_i_enkpf2, theta_hat_i_enkpf2, ens_his_enkpf2, param_corr_enkpf2, constraint_enkpf2] = ...
    enkfP_G(z_2, y2fcn, Qk2, V_pram2, x0fcn_2, paramests2, n, @modeleq, error1); 

residuals2 = yhat2 - z_2;
residualsP2 = y_hatenkfP2 - z_2; 
thetahatMean2 = mean(theta_hatenkfP2, 2)';

%% ========================================================================
% 6. WAVE 3: PLE-CENTERED PRIOR -> EnKF + EnKPF-G
% =========================================================================
fprintf('\n============================================================\n');
fprintf('WAVE 3\n');
fprintf('============================================================\n');
Q30 = Active3(1);
R30 = RecoverdAcc3(1);
S30 = x_hatenkfP2(2,end);
x0fcn_3 = @(params) [N_pop, S30, params(4), Q30, R30];

% Local covariance at the actual filter center and wave initializer.
[V_pram3, FIM3, covariance_info3] = fit_parameter_covariance( ...
    T3, paramests3, x0fcn_3, @modeleq, y2fcn, z_3', 'poisson');
Qk3 = diag(var(x_synthetic3_LSM,0,1));

% EnKF
[x_hat3, yhat3, theta_hat3, P3, S3, x_hat_i3, ens_his3, param_corr3, constraint_enkf3] = ...
    enkfnew2026(z_3, y2fcn, Qk3, V_pram3, x0fcn_3, paramests3, n, @modeleq, error1); 

% Gaussian EnKPF
[x_hatenkfP3, y_hatenkfP3, theta_hatenkfP3, PenkfP3, SenkfP3, ...
    x_hat_i_enkpf3, theta_hat_i_enkpf3, ens_his_enkpf3, param_corr_enkpf3, constraint_enkpf3] = ...
    enkfP_G(z_3, y2fcn, Qk3, V_pram3, x0fcn_3, paramests3, n, @modeleq, error1); 

residuals3 = yhat3 - z_3;
residualsP3 = y_hatenkfP3 - z_3; 

%% Numerical covariance and compartment-constraint diagnostics
[covarianceDiagnostics, constraintDiagnostics] = save_filter_diagnostics( ...
    resultsDir, {covariance_info1, covariance_info1, covariance_info2, covariance_info2, covariance_info3, covariance_info3}, ...
    {constraint_enkf1, constraint_enkpf1, constraint_enkf2, constraint_enkpf2, constraint_enkf3, constraint_enkpf3}, ...
    [1, 1, 2, 2, 3, 3], ["EnKF", "EnKPF", "EnKF", "EnKPF", "EnKF", "EnKPF"], ...
    {Date1, Date1, Date2, Date2, Date3, Date3});

%% ========================================================================
% 7. CONCATENATE FILTER RESULTS
% =========================================================================
P_combined       = cat(3, P1, P2, P3);
S_combined       = cat(3, S1, S2, S3);
PenkfP_combined  = cat(3, PenkfP1, PenkfP2, PenkfP3);
SenkfP_combined  = cat(3, SenkfP1, SenkfP2, SenkfP3);

x_hat_combined       = [x_hat1, x_hat2, x_hat3];
x_hatenkfP_combined  = [x_hatenkfP1, x_hatenkfP2, x_hatenkfP3];
y_hat_combined       = [yhat1, yhat2, yhat3];
y_hatenkfP_combined  = [y_hatenkfP1, y_hatenkfP2, y_hatenkfP3];
theta_hat_combined      = [theta_hat1, theta_hat2, theta_hat3];
theta_hatenkfP_combined = [theta_hatenkfP1, theta_hatenkfP2, theta_hatenkfP3];

T_combined = [T1, T1(end)+T2, T1(end)+T2(end)+T3];

%% ========================================================================
% 8. RMSE COMPUTATIONS
% =========================================================================
n_mes1 = size(z_1, 2);
n_mes2 = size(z_2, 2);
n_mes3 = size(z_3, 2);

y_hat1_obs = x_hat1(4:5,:);
y_hat2_obs = x_hat2(4:5,:);
y_hat3_obs = x_hat3(4:5,:);
y_hatenkfP1_obs = x_hatenkfP1(4:5,:);
y_hatenkfP2_obs = x_hatenkfP2(4:5,:);
y_hatenkfP3_obs = x_hatenkfP3(4:5,:);

RMS_Q1 = zeros(1,n_mes1); RMS_R1 = zeros(1,n_mes1);
RMS_Q2 = zeros(1,n_mes2); RMS_R2 = zeros(1,n_mes2);
RMS_Q3 = zeros(1,n_mes3); RMS_R3 = zeros(1,n_mes3);

RMS_Q_enkfP1 = zeros(1,n_mes1); RMS_R_enkfP1 = zeros(1,n_mes1);
RMS_Q_enkfP2 = zeros(1,n_mes2); RMS_R_enkfP2 = zeros(1,n_mes2);
RMS_Q_enkfP3 = zeros(1,n_mes3); RMS_R_enkfP3 = zeros(1,n_mes3);

for i = 1:n_mes1
    RMS_Q1(i) = sqrt(mean((z_1(1,1:i)-y_hat1_obs(1,1:i)).^2));
    RMS_R1(i) = sqrt(mean((z_1(2,1:i)-y_hat1_obs(2,1:i)).^2));
    RMS_Q_enkfP1(i) = sqrt(mean((z_1(1,1:i)-y_hatenkfP1_obs(1,1:i)).^2));
    RMS_R_enkfP1(i) = sqrt(mean((z_1(2,1:i)-y_hatenkfP1_obs(2,1:i)).^2));
end
for i = 1:n_mes2
    RMS_Q2(i) = sqrt(mean((z_2(1,1:i)-y_hat2_obs(1,1:i)).^2));
    RMS_R2(i) = sqrt(mean((z_2(2,1:i)-y_hat2_obs(2,1:i)).^2));
    RMS_Q_enkfP2(i) = sqrt(mean((z_2(1,1:i)-y_hatenkfP2_obs(1,1:i)).^2));
    RMS_R_enkfP2(i) = sqrt(mean((z_2(2,1:i)-y_hatenkfP2_obs(2,1:i)).^2));
end
for i = 1:n_mes3
    RMS_Q3(i) = sqrt(mean((z_3(1,1:i)-y_hat3_obs(1,1:i)).^2));
    RMS_R3(i) = sqrt(mean((z_3(2,1:i)-y_hat3_obs(2,1:i)).^2));
    RMS_Q_enkfP3(i) = sqrt(mean((z_3(1,1:i)-y_hatenkfP3_obs(1,1:i)).^2));
    RMS_R_enkfP3(i) = sqrt(mean((z_3(2,1:i)-y_hatenkfP3_obs(2,1:i)).^2));
end

RMSE_Q_enkf   = sqrt(mean((z_combined(1,:)-y_hat_combined(1,:)).^2));
RMSE_R_enkf   = sqrt(mean((z_combined(2,:)-y_hat_combined(2,:)).^2));
RMSE_Q_enkpfG = sqrt(mean((z_combined(1,:)-y_hatenkfP_combined(1,:)).^2));
RMSE_R_enkpfG = sqrt(mean((z_combined(2,:)-y_hatenkfP_combined(2,:)).^2));

fprintf('\n================ RMSE RESULTS ================\n');
fprintf('EnKF   : Q = %.6f, R = %.6f\n', RMSE_Q_enkf, RMSE_R_enkf);
fprintf('EnKPF-G: Q = %.6f, R = %.6f\n', RMSE_Q_enkpfG, RMSE_R_enkpfG);

%% ========================================================================
% 9. GAUSSIAN OBSERVATION LOG-LIKELIHOOD AND AIC
% =========================================================================
% [logLikEnKF, AICEnKF] = gaussianAIC(y_hat_combined, z_combined, error1, nParam);
% [logLikEnKPF_G, AICEnKPF_G] = gaussianAIC(y_hatenkfP_combined, z_combined, error1, nParam);
% 
% fprintf('\n================ GAUSSIAN AIC ================\n');
% fprintf('EnKF    : logLik = %.6f, AIC = %.6f\n', logLikEnKF, AICEnKF);
% fprintf('EnKPF-G : logLik = %.6f, AIC = %.6f\n', logLikEnKPF_G, AICEnKPF_G);
%% ========================================================================
% 9. POISSON OBSERVATION LOG-LIKELIHOOD AND AIC 
% ========================================================================
% Use Poisson NLL so AIC is comparable to the first script

obs1 = z_1';   obs2 = z_2';   obs3 = z_3';
yhat1s = yhat1'; yhat2s = yhat2'; yhat3s = yhat3';
yhat1s_pf = y_hatenkfP1'; yhat2s_pf = y_hatenkfP2'; yhat3s_pf = y_hatenkfP3';

% number of free parameters (same for both filters)
k      = nParam;                 % usually 4
k_total = 3 * k;                 % three independent waves

% ---------- EnKF ----------
lambda1 = max(yhat1s, eps);
NLL1    = sum(lambda1 - obs1.*log(lambda1) + gammaln(obs1+1), 'all');
AIC1_EnKF = 2*k + 2*NLL1;

lambda2 = max(yhat2s, eps);
NLL2    = sum(lambda2 - obs2.*log(lambda2) + gammaln(obs2+1), 'all');
AIC2_EnKF = 2*k + 2*NLL2;

lambda3 = max(yhat3s, eps);
NLL3    = sum(lambda3 - obs3.*log(lambda3) + gammaln(obs3+1), 'all');
AIC3_EnKF = 2*k + 2*NLL3;

y_obs_all  = [obs1; obs2; obs3];
y_est_all  = [yhat1s; yhat2s; yhat3s];
lambda_all = max(y_est_all, eps);
NLL_all    = sum(lambda_all - y_obs_all.*log(lambda_all) + gammaln(y_obs_all+1), 'all');
AIC_all_EnKF = 2*k_total + 2*NLL_all;

% ---------- EnKPF-G ----------
lambda1_pf = max(yhat1s_pf, eps);
NLL1_pf    = sum(lambda1_pf - obs1.*log(lambda1_pf) + gammaln(obs1+1), 'all');
AIC1_pf    = 2*k + 2*NLL1_pf;

lambda2_pf = max(yhat2s_pf, eps);
NLL2_pf    = sum(lambda2_pf - obs2.*log(lambda2_pf) + gammaln(obs2+1), 'all');
AIC2_pf    = 2*k + 2*NLL2_pf;

lambda3_pf = max(yhat3s_pf, eps);
NLL3_pf    = sum(lambda3_pf - obs3.*log(lambda3_pf) + gammaln(obs3+1), 'all');
AIC3_pf    = 2*k + 2*NLL3_pf;

y_est_all_pf = [yhat1s_pf; yhat2s_pf; yhat3s_pf];
lambda_all_pf = max(y_est_all_pf, eps);
NLL_all_pf    = sum(lambda_all_pf - y_obs_all.*log(lambda_all_pf) + gammaln(y_obs_all+1), 'all');
AIC_all_pf    = 2*k_total + 2*NLL_all_pf;

% Display
Wave = ["Wave 1"; "Wave 2"; "Wave 3"; "Overall"];
AIC_Comp_Table = table(Wave, ...
    [AIC1_EnKF; AIC2_EnKF; AIC3_EnKF; AIC_all_EnKF], ...
    [AIC1_pf;   AIC2_pf;   AIC3_pf;   AIC_all_pf], ...
    'VariableNames', {'Wave', 'AIC_EnKF', 'AIC_EnKPF_G'});

disp('=== AIC Comparison (Poisson NLL) EnKF vs EnKPF-G ===');
disp(AIC_Comp_Table);

% % also keep a simple summary for the Excel file
% aicSummary = table(["EnKF"; "EnKPF-G"], ...
%     [-(NLL_all); -(NLL_all_pf)], ...          % log-likelihood = -NLL
%     [AIC_all_EnKF; AIC_all_pf], ...
%     'VariableNames', {'Method', 'PoissonLogLikelihood', 'AIC'});

%% ========================================================================
% 10. CONFIDENCE INTERVAL PLOTS
% =========================================================================
[fig1, fig2] = plot_confidence_intervals_and_data( ...
    P_combined, PenkfP_combined, z_combined, ...
    x_hat_combined, x_hatenkfP_combined, ...
    Date_combined, Date1, Date2, T_combined);
exportgraphics(fig1, fullfile(figDir, 'fig1_confidence_intervals.png'), 'Resolution', 300);
exportgraphics(fig2, fullfile(figDir, 'fig2_confidence_intervals.png'), 'Resolution', 300);
close(fig1); close(fig2);

%% ========================================================================
% 11. FIGURE: RMSE COMPARISON WAVE 1
% =========================================================================
fig3 = figure('Color', 'w', 'Position', [360 98 1200 450]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile;
plot(T1, RMS_Q1, 'LineWidth', 1.5); hold on;
plot(T1, RMS_Q_enkfP1, 'LineWidth', 1.5); grid on;
xlabel('Time', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('RMSE', 'FontSize', 14, 'FontWeight', 'bold');
title('Active Cases', 'FontSize', 17, 'FontWeight', 'bold');
legend('EnKF', 'EnKPF-G', 'Location', 'best');
set(ax1, 'FontSize', 13, 'FontWeight', 'bold', 'LineWidth', 1.2);

ax2 = nexttile;
plot(T1, RMS_R1, 'LineWidth', 1.5); hold on;
plot(T1, RMS_R_enkfP1, 'LineWidth', 1.5); grid on;
xlabel('Time', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('RMSE', 'FontSize', 14, 'FontWeight', 'bold');
title('Recovered Cases', 'FontSize', 17, 'FontWeight', 'bold');
legend('EnKF', 'EnKPF-G', 'Location', 'best');
set(ax2, 'FontSize', 13, 'FontWeight', 'bold', 'LineWidth', 1.2);

exportgraphics(fig3, fullfile(figDir, 'fig3_RMSE_wave1.png'), 'Resolution', 300);
close(fig3);

%% ========================================================================
% 12. PARAMETER DYNAMICS PLOTS (\beta_f, \mu_f)
% =========================================================================
fig4 = figure('Color', 'w', 'Position', [200 100 1400 800]);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; plot(Date1, x_hatenkfP1(7,:), 'LineWidth', 1.8); grid on; title('1st Wave', 'FontSize', 16); ylabel('\beta_f');
nexttile; plot(Date2, x_hatenkfP2(7,:), 'LineWidth', 1.8); grid on; title('2nd Wave', 'FontSize', 16); ylabel('\beta_f');
nexttile; plot(Date3, x_hatenkfP3(7,:), 'LineWidth', 1.8); grid on; title('3rd Wave', 'FontSize', 16); ylabel('\beta_f'); xlabel('Date');
exportgraphics(fig4, fullfile(figDir, 'fig4_beta_f.png'), 'Resolution', 300); close(fig4);

fig5 = figure('Color', 'w', 'Position', [200 100 1400 800]);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; plot(Date1, x_hatenkfP1(8,:), 'LineWidth', 1.8); grid on; title('1st Wave', 'FontSize', 16); ylabel('\mu_f');
nexttile; plot(Date2, x_hatenkfP2(8,:), 'LineWidth', 1.8); grid on; title('2nd Wave', 'FontSize', 16); ylabel('\mu_f');
nexttile; plot(Date3, x_hatenkfP3(8,:), 'LineWidth', 1.8); grid on; title('3rd Wave', 'FontSize', 16); ylabel('\mu_f'); xlabel('Date');
exportgraphics(fig5, fullfile(figDir, 'fig5_mu_f.png'), 'Resolution', 300); close(fig5);

%% ========================================================================
% 13. POSTERIOR CORRELATION HEATMAPS (EnKPF-G)
% =========================================================================
fig_corr = figure('Name', 'EnKPF-G Posterior Parameter Correlation', 'Position', [100 200 1200 350]);
param_corrs_enkpf = {param_corr_enkpf1, param_corr_enkpf2, param_corr_enkpf3};

for wave = 1:3
    corrMat = param_corrs_enkpf{wave}(:, :, end);
    subplot(1, 3, wave);
    imagesc(corrMat, [-1 1]); colorbar; axis square;
    set(gca, 'XTick', 1:4, 'XTickLabel', paramnames, 'YTick', 1:4, 'YTickLabel', paramnames, ...
             'FontSize', 11, 'FontWeight', 'bold');
    title(sprintf('Wave %d EnKPF-G Corr', wave), 'FontSize', 13, 'FontWeight', 'bold');
    
    for i = 1:4
        for j = 1:4
            val = corrMat(i, j);
            textColor = 'k'; if abs(val) > 0.6, textColor = 'w'; end
            text(j, i, sprintf('%.2f', val), 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', 'Color', textColor, 'FontWeight', 'bold', 'FontSize', 10);
        end
    end
end
sgtitle('EnKPF-G Final Posterior Parameter Correlation Matrices', 'FontSize', 14, 'FontWeight', 'bold');
exportgraphics(fig_corr, fullfile(figDir, 'fig6_EnKPF_G_posterior_correlation.png'), 'Resolution', 300);
close(fig_corr);

%% ========================================================================
% 14. SAVE SUMMARY TABLES & MAT FILES
% =========================================================================
parameterSummary = table(paramests1_LSM(:), paramests2_LSM(:), paramests3_LSM(:), ...
    'VariableNames', {'Wave1', 'Wave2', 'Wave3'}, 'RowNames', paramnames);
% writetable(parameterSummary, fullfile(resultsDir, 'parameter_estimates_EnKPF_G.csv'), 'WriteRowNames', true);

rmseSummary = table( ...
    ["Wave 1"; "Wave 2"; "Wave 3"; "Overall"], ...
    [sqrt(mean((z_1(1,:)-y_hat1_obs(1,:)).^2)); sqrt(mean((z_2(1,:)-y_hat2_obs(1,:)).^2)); sqrt(mean((z_3(1,:)-y_hat3_obs(1,:)).^2)); RMSE_Q_enkf], ...
    [sqrt(mean((z_1(1,:)-y_hatenkfP1_obs(1,:)).^2)); sqrt(mean((z_2(1,:)-y_hatenkfP2_obs(1,:)).^2)); sqrt(mean((z_3(1,:)-y_hatenkfP3_obs(1,:)).^2)); RMSE_Q_enkpfG], ...
    [sqrt(mean((z_1(2,:)-y_hat1_obs(2,:)).^2)); sqrt(mean((z_2(2,:)-y_hat2_obs(2,:)).^2)); sqrt(mean((z_3(2,:)-y_hat3_obs(2,:)).^2)); RMSE_R_enkf], ...
    [sqrt(mean((z_1(2,:)-y_hatenkfP1_obs(2,:)).^2)); sqrt(mean((z_2(2,:)-y_hatenkfP2_obs(2,:)).^2)); sqrt(mean((z_3(2,:)-y_hatenkfP3_obs(2,:)).^2)); RMSE_R_enkpfG], ...
    'VariableNames', {'Wave', 'RMSE_Q_EnKF', 'RMSE_Q_EnKPF_G', 'RMSE_R_EnKF', 'RMSE_R_EnKPF_G'});
% writetable(rmseSummary, fullfile(resultsDir, 'RMSE_summary_EnKPF_G.csv'));

% aicSummary = table(["EnKF"; "EnKPF-G"], [logLikEnKF; logLikEnKPF_G], [AICEnKF; AICEnKPF_G], ...
%     'VariableNames', {'Method', 'GaussianLogLikelihood', 'AIC'});


countryName = 'Pak'; % Change to 'South_Korea', 'Japan', 'Pakistan'
excelFile = fullfile(resultsDir, sprintf('%s_complete_results.xlsx', countryName));
% writetable(parameterSummary, excelFile, 'Sheet', 'Parameter_Summary');
% writetable(aicSummary, excelFile, 'Sheet', 'AIC_Summary');
% writetable(rmseSummary, excelFile, 'Sheet', 'RMSE_Summary');
% writetable(aicSummary, fullfile(resultsDir, 'AIC_summary_EnKPF_G.csv'));
% 1. Time-Series State Fits & 95% Confidence Intervals
% Compute standard errors (1.96 * sqrt(variance))
se_active_enkf   = 1.96 * sqrt(squeeze(P_combined(4,4,:)))';
se_rec_enkf      = 1.96 * sqrt(squeeze(P_combined(5,5,:)))';
se_active_enkpf  = 1.96 * sqrt(squeeze(PenkfP_combined(4,4,:)))';
se_rec_enkpf     = 1.96 * sqrt(squeeze(PenkfP_combined(5,5,:)))';

timeSeriesTable = table( ...
    repmat(categorical({countryName}), length(Date_combined), 1), ...
    Date_combined, z_combined(1,:)', z_combined(2,:)', ...
    y_hat_combined(1,:)', y_hat_combined(2,:)', ...
    y_hatenkfP_combined(1,:)', y_hatenkfP_combined(2,:)', ...
    y_hat_combined(1,:)' - se_active_enkf', y_hat_combined(1,:)' + se_active_enkf', ...
    y_hatenkfP_combined(1,:)' - se_active_enkpf', y_hatenkfP_combined(1,:)' + se_active_enkpf', ...
    y_hat_combined(2,:)' - se_rec_enkf', y_hat_combined(2,:)' + se_rec_enkf', ...
    y_hatenkfP_combined(2,:)' - se_rec_enkpf', y_hatenkfP_combined(2,:)' + se_rec_enkpf', ...
    'VariableNames', { ...
    'Country', 'Date', 'Obs_Active', 'Obs_Recovered', ...
    'EnKF_Active', 'EnKF_Recovered', 'EnKPF_Active', 'EnKPF_Recovered', ...
    'EnKF_Active_CI_Low', 'EnKF_Active_CI_High', 'EnKPF_Active_CI_Low', 'EnKPF_Active_CI_High', ...
    'EnKF_Rec_CI_Low', 'EnKF_Rec_CI_High', 'EnKPF_Rec_CI_Low', 'EnKPF_Rec_CI_High'});

% 2. Dynamic Parameters Time-Series
paramTable = table( ...
    repmat(categorical({countryName}), length(Date_combined), 1), ...
    Date_combined, x_hat_combined(6,:)', x_hatenkfP_combined(6,:)', x_hat_combined(7,:)', x_hatenkfP_combined(7,:)', ...
    x_hat_combined(8,:)', x_hatenkfP_combined(8,:)', x_hat_combined(9,:)', x_hatenkfP_combined(9,:)', ...
    'VariableNames', {'Country', 'Date', 'EnKF_beta', 'EnKPF_beta', 'EnKF_beta_f', 'EnKPF_beta_f', 'EnKF_mu_f', 'EnKPF_mu_f', 'EnKF_I0', 'EnKPF_I0'});

% 3. RMSE & AIC Summaries with Country Tag
rmseSummary.Country = repmat(categorical({countryName}), height(rmseSummary), 1);
% aicSummary.Country  = repmat(categorical({countryName}), height(aicSummary), 1);

% Write Sheets to Excel
writetable(timeSeriesTable, excelFile, 'Sheet', 'TimeSeries_Fitting');
writetable(paramTable, excelFile, 'Sheet', 'Dynamic_Parameters');
writetable(rmseSummary, excelFile, 'Sheet', 'RMSE_Summary');
writetable(AIC_Comp_Table, excelFile, 'Sheet', 'AIC_Summary');
% writetable(AIC_Comp_Table,excelFile,'Sheet', 'AIC_comparison')
writetable(parameterSummary, excelFile, 'Sheet', 'Parameter_Summary_LSM', 'WriteRowNames', true);
fprintf('Excel export completed: %s\n', excelFile);



save(fullfile(resultsDir, 'Pak_EnKPF_G_workspace.mat'))

fprintf('\n============================================================\n');
fprintf('DONE: Analysis complete. All results saved.\n');
fprintf('============================================================\n');

%% ========================================================================
% LOCAL FUNCTION: Gaussian Likelihood & AIC
% =========================================================================
% function [logLik, AIC] = gaussianAIC(yhat, z, error1, nParam)
%     yhat = max(yhat, 0); z = max(z, 0);
%     logLik = 0;
%     for k = 1:size(z, 2)
%         obs = z(:, k);
%         sigma = max(error1 .* abs(obs), 1);
%         R = diag(sigma.^2);
%         innovation = obs - yhat(:, k);
%         R = (R + R') / 2;
%         [L, p] = chol(R, 'lower');
%         if p == 0
%             v = L \ innovation;
%             logdetR = 2 * sum(log(max(diag(L), eps)));
%             mahal = v' * v;
%         else
%             R = R + 1e-12 * eye(size(R));
%             logdetR = log(max(det(R), eps));
%             mahal = innovation' * pinv(R) * innovation;
%         end
%         logLik = logLik - 0.5 * (mahal + logdetR + numel(obs)*log(2*pi));
%     end
%     AIC = 2 * nParam - 2 * logLik;
% end
