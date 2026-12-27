% Portable path/output adaptation; algorithm and numerical settings retained.
%% PEAK-ONLY OUT-OF-SAMPLE FORECAST: PREVIOUS LSM / EnKF / EnKPF METHOD
% Restores the earlier unweighted LSM, MiniFisher1 prior and trajectory-based
% process covariance. Physical-state and date-alignment corrections remain.
% Peak selection is retrospective; held-out observations are not assimilated.
% A fresh peak-only seed does not reproduce experiment 5 of the old RNG stream.
close all; clear; clc;
scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(fileparts(scriptDir))); 
addpath(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))),'Function'));
forecast_revision = 'PeakOnly_PreviousMethod_2026_10_14';
forecast_seed = 1;
rng(forecast_seed, 'twister');
if license('test', 'Distrib_Computing_Toolbox') && isempty(gcp('nocreate'))
    parpool;
end

%% 1. PORTABLE DIRECTORIES AND OUTPUT ARCHIVE
resultsDir = github_country_output('Korea','Results_EnKPF_Forecast');
figDir = github_country_output('Korea','Figures_EnKPF_Forecast');
run_stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
archiveDir = fullfile(projectRoot, 'Results', 'Reproduction', ...
    'PeakOnly_Run_Archives', run_stamp, 'Korea');
if isfolder(resultsDir) || isfolder(figDir)
    mkdir(archiveDir);
    if isfolder(resultsDir)
        copyfile(resultsDir, fullfile(archiveDir, 'Tables_and_MAT'));
    end
    if isfolder(figDir)
        copyfile(figDir, fullfile(archiveDir, 'Figures'));
    end
end
if ~isfolder(resultsDir), mkdir(resultsDir); end
if ~isfolder(figDir), mkdir(figDir); end
run_status = table(string(forecast_revision), string(run_stamp), "Started", ...
    'VariableNames', {'Revision', 'RunID', 'Status'});
writetable(run_status, fullfile(resultsDir, 'Forecast_Run_Status.csv'));

%% 2. DATA LOADING & PREPARATION
Data = readtable(fullfile(github_inputs_root(),'Data', 'Case_Data', 'Coviddata-korea1.xlsx'));
Data_wave = Data(27:204, :);

Active_obs    = Data_wave{:,"Active_cases"};
Recovered_obs = Data_wave{:,"Rec_Acc"};
Date_obs = Data_wave{:,"date"};
if ~isdatetime(Date_obs)
    if isnumeric(Date_obs)
        Date_obs = datetime(Date_obs, 'ConvertFrom', 'excel');
    else
        Date_obs = datetime(Date_obs);
    end
end
Date_obs = Date_obs(:);

z_full = [Active_obs, Recovered_obs]'; % [2 x T_total]
T_total = length(Active_obs);

N_pop   = 52e06;
Q0      = Active_obs(1);
R0      = Recovered_obs(1);
 % params1 = [0.18354, 0.9435, 1.2096, 22];
% params1 = [0.1, 0.05, 0.05, 20];
params1 = [0.1, 0.25, 0.01, 22];
nParam  = numel(params1);


y2fcn = @(x, params) x(:, 4:5); 
x0fcn = @(params) [N_pop, N_pop - Q0 - R0 - params(4), params(4), Q0, R0];

%% 3. OBSERVED PEAK CUTOFF ONLY
n_ens = 200;
error1 = 0.10;
[pks, locs] = findpeaks(Active_obs, 'MinPeakProminence', 300);
if numel(locs) < 2
    error('forecast:SecondPeak', ...
        'At least two peaks with prominence >=300 are required; the first peak is not used as a fallback.');
end
second_peak_idx = locs(2);
peak_selection = 'Second prominence-filtered peak within the selected wave';
fprintf('Detected peaks at wave days: %s\n', mat2str(locs(:)'));
fprintf('Second small peak: wave day %d, %s, %.0f active cases.\n', ...
    second_peak_idx, char(Date_obs(second_peak_idx), 'yyyy-MM-dd'), Active_obs(second_peak_idx));
nExp = 1; % Only the peak cutoff; no percentage-split experiments.

%% 4. METRICS
calc_rmse  = @(y_true, y_pred) sqrt(mean((y_true(:) - y_pred(:)).^2, 'omitnan'));
calc_r2    = @(y_true, y_pred) 1 - sum((y_true(:) - y_pred(:)).^2, 'omitnan') / max(sum((y_true(:) - mean(y_true(:), 'omitnan')).^2, 'omitnan'), eps);
calc_rss   = @(y_true, y_pred) sum((y_true(:) - y_pred(:)).^2, 'omitnan');
calc_aic   = @(y_true, y_pred, k) numel(y_true) * log(max(calc_rss(y_true, y_pred), 1e-12) / numel(y_true)) + 2*k;

%% 5. SUMMARY METRIC TABLE INITIALIZATION
forecast_summary = table( ...
    strings(nExp, 1), zeros(nExp, 1), zeros(nExp, 1), ...
    zeros(nExp, 1), zeros(nExp, 1), zeros(nExp, 1), zeros(nExp, 1), ...
    zeros(nExp, 1), zeros(nExp, 1), zeros(nExp, 1), zeros(nExp, 1), ...
    zeros(nExp, 1), zeros(nExp, 1), zeros(nExp, 1), zeros(nExp, 1), ...
    zeros(nExp, 1), zeros(nExp, 1), zeros(nExp, 1), zeros(nExp, 1), ...
    'VariableNames', { ...
    'Experiment', 'Train_Days', 'Test_Days', ...
    'RMSE_Active_EnKF', 'RMSE_Active_EnKPF', 'R2_Active_EnKF', 'R2_Active_EnKPF', ...
    'Cov_Active_EnKF',  'Cov_Active_EnKPF',  'AIC_Active_EnKF', 'AIC_Active_EnKPF', ...
    'RMSE_Rec_EnKF',    'RMSE_Rec_EnKPF',    'R2_Rec_EnKF',    'R2_Rec_EnKPF', ...
    'Cov_Rec_EnKF',     'Cov_Rec_EnKPF',     'AIC_Rec_EnKF',    'AIC_Rec_EnKPF'});

%% 6. SINGLE PEAK-CUTOFF EXPERIMENT
for e = 1:nExp
    T_train = second_peak_idx;
    label = 'Peak_Cutoff';
    filelab = 'Forecast_Peak2_Cutoff';

    
    if T_train < 2 || T_train >= T_total
        error('forecast:Split', 'The cutoff must leave at least two training dates and one held-out date.');
    end
    n_test = T_total - T_train;
    T_span_train = 1:T_train;
    z_train      = z_full(:, 1:T_train);
    z_test       = z_full(:, (T_train + 1):T_total);
    
    fprintf('\n------------------------------------------------------------\n');
    fprintf('RUNNING EXPERIMENT: %s | Train Days: %d | Test Days: %d\n', label, T_train, n_test);
    fprintf('------------------------------------------------------------\n');

    %% A. ACCELERATED LSM PARAMETER ESTIMATION
    opt_opts = optimset('Display', 'none', 'MaxFunEvals', 1500, 'MaxIter', 1500, 'TolX', 1e-3, 'TolFun', 1e-3);
    [p_lsm_tr, fval_tr] = fminsearch(@(p) sirCost_LSM(T_span_train, p, z_train', x0fcn, y2fcn, @modeleq), ...
        params1, opt_opts);
    p_lsm_tr = abs(p_lsm_tr);

    initial_lsm_tr = project_epidemic_state([x0fcn(p_lsm_tr), p_lsm_tr]');
    [~, x_synthetic_tr] = ode45(@(t, x) modeleq(t, x, p_lsm_tr), ...
        T_span_train, initial_lsm_tr);
    [projected_synthetic_tr, synthetic_projection_diagnostics] = project_epidemic_state(x_synthetic_tr');
    x_synthetic_tr = projected_synthetic_tr';

    %% B. ORIGINAL TRAIN-ONLY UNWEIGHTED LSM COVARIANCE
    % MiniFisher1 + pinv information, SSE/(2*T_train-nParam), floor and ridge.
    % This is the earlier raw-parameter prior, without v2 fitting/noise tuning.
    [V_param_tr, FIM_tr, covariance_info_tr] = fit_legacy_forecast_covariance( ...
        T_span_train, p_lsm_tr, x0fcn, @modeleq, y2fcn, z_train');

    Qk_tr = diag(var(x_synthetic_tr, 0, 1));
    Qk_tr = Qk_tr + diag(max(diag(Qk_tr) * 1e-4, 1e-6));

    %% C. PREVIOUS EnKF AND RESIDUAL-WEIGHTED EnKPF, TRAINING ONLY
    % Keep the client RNG order: EnKF first, then EnKPF; no reseeding between.
    random_state_before_assimilation = rng;
    filter_method = 'Raw-parameter EnKF / Gaussian-residual-weighted EnKPF';
    [x_hat_enkf_tr, yhat_enkf_tr, theta_hat_enkf_tr, P_enkf_tr, S_enkf_tr, ...
     x_hat_i_enkf, ens_his_enkf, param_corr_enkf, filter_diagnostics_enkf] = ...
        enkfnew2026(z_train, y2fcn, Qk_tr, V_param_tr, x0fcn, p_lsm_tr, n_ens, @modeleq, error1);

    [x_hat_enkpf_tr, yhat_enkpf_tr, theta_hat_enkpf_tr, P_enkpf_tr, S_enkpf_tr, ...
     x_hat_i_enkpf, theta_hat_i_enkpf, ens_his_enkpf, param_corr_enkpf, filter_diagnostics_enkpf] = ...
        enkfP_G(z_train, y2fcn, Qk_tr, V_param_tr, x0fcn, p_lsm_tr, n_ens, @modeleq, error1);

    random_state_after_assimilation = rng;

    %% D. FILTERED ENSEMBLES AT FORECAST ORIGIN
    n_sta = length(x0fcn(p_lsm_tr));
    ensemble_origin_enkf  = ens_his_enkf(:, :, end);
    ensemble_origin_enkpf = ens_his_enkpf(:, :, end);
    forecast_origin_elapsed_day = T_train - 1;

    %% E. PURE HELD-OUT FORECASTS WITH DAILY PHYSICAL CONSTRAINTS
    % The helper accepts no test observations and retains each member's own
    % filtered parameters. Full state ensembles are saved for validity checks.
    ode_opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
    [y_forecast_enkf_ens, state_forecast_enkf_ens, forecast_diagnostics_enkf] = ...
        forecast_epidemic_ensemble(ensemble_origin_enkf, n_test, @modeleq, y2fcn, ode_opts, forecast_origin_elapsed_day);
    [y_forecast_enkpf_ens, state_forecast_enkpf_ens, forecast_diagnostics_enkpf] = ...
        forecast_epidemic_ensemble(ensemble_origin_enkpf, n_test, @modeleq, y2fcn, ode_opts, forecast_origin_elapsed_day);

    %% E1. EXPORT PHYSICAL ADMISSIBILITY AND COVARIANCE PROVENANCE
    train_corrections_enkf = filter_diagnostics_enkf.initial_corrected_members + ...
        sum(filter_diagnostics_enkf.prediction_corrected_members) + ...
        sum(filter_diagnostics_enkf.analysis_corrected_members) + ...
        sum(filter_diagnostics_enkf.resampling_corrected_members);
    train_corrections_enkpf = filter_diagnostics_enkpf.initial_corrected_members + ...
        sum(filter_diagnostics_enkpf.prediction_corrected_members) + ...
        sum(filter_diagnostics_enkpf.analysis_corrected_members) + ...
        sum(filter_diagnostics_enkpf.resampling_corrected_members);
    test_corrections_enkf = forecast_diagnostics_enkf.origin.corrected_count + ...
        sum(forecast_diagnostics_enkf.corrected_members_by_day);
    test_corrections_enkpf = forecast_diagnostics_enkpf.origin.corrected_count + ...
        sum(forecast_diagnostics_enkpf.corrected_members_by_day);
    forecast_physical_summary = [ ...
        forecast_admissibility_summary('EnKF', 'Train', ens_his_enkf, train_corrections_enkf); ...
        forecast_admissibility_summary('EnKPF', 'Train', ens_his_enkpf, train_corrections_enkpf); ...
        forecast_admissibility_summary('EnKF', 'Test', state_forecast_enkf_ens, test_corrections_enkf); ...
        forecast_admissibility_summary('EnKPF', 'Test', state_forecast_enkpf_ens, test_corrections_enkpf)];
    writetable(forecast_physical_summary, fullfile(resultsDir, [filelab '_Physical_Admissibility.csv']));
    forecast_projection_summary = table(Date_obs((T_train+1):end), ...
        forecast_diagnostics_enkf.corrected_members_by_day', ...
        forecast_diagnostics_enkpf.corrected_members_by_day', ...
        forecast_diagnostics_enkf.minimum_Sf_by_day', ...
        forecast_diagnostics_enkpf.minimum_Sf_by_day', ...
        'VariableNames', {'Date', 'EnKF_ProjectedMembers', 'EnKPF_ProjectedMembers', ...
        'EnKF_MinimumSf', 'EnKPF_MinimumSf'});
    writetable(forecast_projection_summary, fullfile(resultsDir, [filelab '_Physical_Corrections_Test.csv']));
    covariance_diagnostics = table(string(label), string(covariance_info_tr.method), ...
        covariance_info_tr.nObservations, covariance_info_tr.nParameters, ...
        covariance_info_tr.degreesOfFreedom, covariance_info_tr.residualSSE, ...
        covariance_info_tr.varianceScale, covariance_info_tr.effectiveRank, ...
        covariance_info_tr.regularizedDirections, covariance_info_tr.scaledConditionNumber, ...
        covariance_info_tr.regularizedConditionNumber, ...
        'VariableNames', {'Experiment', 'CovarianceMethod', 'ObservationValues', ...
        'ParameterCount', 'DegreesOfFreedom', 'ResidualSSE', 'VarianceScale', ...
        'EffectiveRank', 'RegularizedDirections', 'ScaledConditionNumber', ...
        'RegularizedConditionNumber'});
    writetable(covariance_diagnostics, fullfile(resultsDir, [filelab '_Covariance_Diagnostics.csv']));

    %% F. FORECAST STATISTICS
    y_forecast_enkf_mean = mean(y_forecast_enkf_ens, 3);
    y_forecast_enkf_low  = prctile(y_forecast_enkf_ens, 2.5, 3);
    y_forecast_enkf_high = prctile(y_forecast_enkf_ens, 97.5, 3);

    y_forecast_enkpf_mean = mean(y_forecast_enkpf_ens, 3);
    y_forecast_enkpf_low  = prctile(y_forecast_enkpf_ens, 2.5, 3);
    y_forecast_enkpf_high = prctile(y_forecast_enkpf_ens, 97.5, 3);

    %% G. METRIC CALCULATIONS
    obs_test_Q = z_test(1, :);
    obs_test_R = z_test(2, :);

    forecast_summary.Experiment(e)       = string(label);
    forecast_summary.Train_Days(e)       = T_train;
    forecast_summary.Test_Days(e)        = n_test;
    
    % Active
    forecast_summary.RMSE_Active_EnKF(e)  = calc_rmse(obs_test_Q, y_forecast_enkf_mean(1, :));
    forecast_summary.RMSE_Active_EnKPF(e) = calc_rmse(obs_test_Q, y_forecast_enkpf_mean(1, :));
    forecast_summary.R2_Active_EnKF(e)    = calc_r2(obs_test_Q, y_forecast_enkf_mean(1, :));
    forecast_summary.R2_Active_EnKPF(e)   = calc_r2(obs_test_Q, y_forecast_enkpf_mean(1, :));
    forecast_summary.Cov_Active_EnKF(e)   = mean(obs_test_Q >= y_forecast_enkf_low(1, :) & obs_test_Q <= y_forecast_enkf_high(1, :)) * 100;
    forecast_summary.Cov_Active_EnKPF(e)  = mean(obs_test_Q >= y_forecast_enkpf_low(1, :) & obs_test_Q <= y_forecast_enkpf_high(1, :)) * 100;
    forecast_summary.AIC_Active_EnKF(e)   = calc_aic(obs_test_Q, y_forecast_enkf_mean(1, :), nParam);
    forecast_summary.AIC_Active_EnKPF(e)  = calc_aic(obs_test_Q, y_forecast_enkpf_mean(1, :), nParam);

    % Recovered
    forecast_summary.RMSE_Rec_EnKF(e)     = calc_rmse(obs_test_R, y_forecast_enkf_mean(2, :));
    forecast_summary.RMSE_Rec_EnKPF(e)    = calc_rmse(obs_test_R, y_forecast_enkpf_mean(2, :));
    forecast_summary.R2_Rec_EnKF(e)       = calc_r2(obs_test_R, y_forecast_enkf_mean(2, :));
    forecast_summary.R2_Rec_EnKPF(e)      = calc_r2(obs_test_R, y_forecast_enkpf_mean(2, :));
    forecast_summary.Cov_Rec_EnKF(e)      = mean(obs_test_R >= y_forecast_enkf_low(2, :) & obs_test_R <= y_forecast_enkf_high(2, :)) * 100;
    forecast_summary.Cov_Rec_EnKPF(e)     = mean(obs_test_R >= y_forecast_enkpf_low(2, :) & obs_test_R <= y_forecast_enkpf_high(2, :)) * 100;
    forecast_summary.AIC_Rec_EnKF(e)      = calc_aic(obs_test_R, y_forecast_enkf_mean(2, :), nParam);
    forecast_summary.AIC_Rec_EnKPF(e)     = calc_aic(obs_test_R, y_forecast_enkpf_mean(2, :), nParam);

    %% H. FIGURES: TRAINING FIT AND HELD-OUT FORECAST, SEPARATE STYLES
    train_predictions = struct('EnKF', yhat_enkf_tr, 'EnKPF', yhat_enkpf_tr);
    forecast_ensembles = struct('EnKF', y_forecast_enkf_ens, ...
        'EnKPF', y_forecast_enkpf_ens);
    [fig_fcat, figure_paths] = plot_forecast_comparison(Date_obs, z_train, ...
        z_test, train_predictions, forecast_ensembles, ...
        sprintf('%s | %s', 'Korea', label), filelab, figDir);
    close(fig_fcat);



    save(fullfile(resultsDir, sprintf('%s_workspace.mat', filelab)));
end

%% 7. EXPORT RESULTS
excelFile = fullfile(resultsDir, 'Out_of_Sample_Forecast_EnKF_vs_EnKPF.xlsx');
% Write a fresh workbook: in-place writes can leave old percentage rows.
pendingExcelFile = fullfile(resultsDir, ['Peak_Forecast_' run_stamp '.xlsx']);
writetable(forecast_summary, pendingExcelFile, 'Sheet', 'Forecast_Summary_Metrics');
movefile(pendingExcelFile, excelFile, 'f');
writetable(forecast_summary, fullfile(resultsDir, 'Out_of_Sample_Forecast_Summary.csv'));



protocol = [string(forecast_revision); ...
    "One retrospective peak cutoff only; test observations are not assimilated."; ...
    string(peak_selection); ...
    "Training-only unweighted fminsearch LSM; original MiniFisher1 covariance and trajectory-variance process noise."; ...
    "Raw-parameter EnKF and Gaussian-residual-weighted EnKPF; 200 members; observation relative SD 0.10."; ...
    "Physical constraints and correct initial-date assimilation remain enabled."; ...
    "Each held-out member retains its cutoff parameters; no post-cutoff updates or process noise."; ...
    "Intervals are latent model-ensemble percentiles, not measurement-inclusive prediction intervals."; ...
    "Reported test AIC is the legacy residual score, not a refitted held-out likelihood."; ...
    "A standalone peak seed does not replay experiment 5 of the historical full-loop RNG stream."; ...
    "Existing forecast outputs were archived before this run under " + string(archiveDir)];
writelines(protocol, fullfile(resultsDir, 'Forecast_Protocol.txt'));
run_status.Status(:) = "Complete";
writetable(run_status, fullfile(resultsDir, 'Forecast_Run_Status.csv'));
disp('=== PEAK-ONLY FORECAST COMPLETE: PREVIOUS ESTIMATION METHOD ===');
disp(forecast_summary);
