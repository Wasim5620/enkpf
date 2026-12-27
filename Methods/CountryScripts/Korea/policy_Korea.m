% Portable path/output adaptation; algorithm and numerical settings retained.
%% ================================================================
%  EnKPF-G POLICY IMPACT ANALYSIS
%  Gaussian EnKPF parameter estimates
%
%  Separate results directory:
%      Results/Results_EnKPF/Policy_G/
%
%  Outputs:
%      MAT/
%      CSV/
%      Figures/
%      Reports/
%
%  Analysis:
%      Piecewise beta_f intervention scenarios with explicit activation times
%      3 COVID-19 waves
% ================================================================
clc;
clear;
close all;

%% ================================================================
% 1. SETUP
% ================================================================
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))),'Function'));

% ------------------------------------------------
% Main results directory
% ------------------------------------------------
resultsRoot = github_country_output('Korea','Policy');
matDir    = fullfile(resultsRoot,'MAT');
xlsxDir    = fullfile(resultsRoot,'xlsx');
polfigDir    = fullfile(resultsRoot,'Figures');
reportDir = fullfile(resultsRoot,'Reports');

% Create directories
dirs = {resultsRoot, matDir, xlsxDir, polfigDir, reportDir};
for d = 1:numel(dirs)
    if ~exist(dirs{d},'dir')
        mkdir(dirs{d});
    end
end

fprintf('\n============================================================\n');
fprintf('        EnKPF-G POLICY IMPACT ANALYSIS\n');
fprintf('============================================================\n');

%% ================================================================
% 2. LOAD DATA AND EnKPF-G RESULTS
% ================================================================
enkpfWorkspace = github_residual_workspace('Korea','Korea_EnKPF_G_workspace.mat');
if ~exist(enkpfWorkspace,'file')
    error('EnKPF-G workspace not found:\n%s', enkpfWorkspace);
end
load(enkpfWorkspace);
resultsRoot = github_country_output('Korea','Policy');
matDir = fullfile(resultsRoot,'MAT'); xlsxDir = fullfile(resultsRoot,'xlsx');
polfigDir = fullfile(resultsRoot,'Figures'); reportDir = fullfile(resultsRoot,'Reports');
fprintf('\nEnKPF-G workspace loaded successfully.\n');

%% ================================================================
% 3. CHECK REQUIRED VARIABLES
% ================================================================
requiredVars = { ...
    'theta_hatenkfP1', ...
    'theta_hatenkfP2', ...
    'theta_hatenkfP3', ...
    'z_1', ...
    'z_2', ...
    'z_3', 'N_pop', 'x0fcn_1', 'Date1', 'Date2', 'Date3'};
for k = 1:numel(requiredVars)
    if ~exist(requiredVars{k},'var')
        error('Required variable "%s" is missing from EnKPF-G workspace.', requiredVars{k});
    end
end
fprintf('All required EnKPF-G variables found.\n');

%% ================================================================
% 4. EXTRACT EnKPF-G PARAMETER ESTIMATES
% ================================================================
fprintf('\n============================================================\n');
fprintf('        EnKPF-G PARAMETER ESTIMATES\n');
fprintf('============================================================\n');
params_wave1 = mean(theta_hatenkfP1,2)';
params_wave2 = mean(theta_hatenkfP2,2)';
params_wave3 = mean(theta_hatenkfP3,2)';

fprintf('\nWave 1:\n');
fprintf('beta   = %.8f\n',params_wave1(1));
fprintf('beta_f = %.8f\n',params_wave1(2));
fprintf('mu_f   = %.8f\n',params_wave1(3));

fprintf('I0     = %.4f\n',params_wave1(4));

fprintf('\nWave 2:\n');
fprintf('beta   = %.8f\n',params_wave2(1));
fprintf('beta_f = %.8f\n',params_wave2(2));
fprintf('mu_f   = %.8f\n',params_wave2(3));

fprintf('I0     = %.4f\n',params_wave2(4));

fprintf('\nWave 3:\n');
fprintf('beta   = %.8f\n',params_wave3(1));
fprintf('beta_f = %.8f\n',params_wave3(2));
fprintf('mu_f   = %.8f\n',params_wave3(3));

fprintf('I0     = %.4f\n',params_wave3(4));

%% ================================================================
% 5. STORE RESULTS
% ================================================================
enkpf_results = struct();
enkpf_results.wave1 = params_wave1;
enkpf_results.wave2 = params_wave2;
enkpf_results.wave3 = params_wave3;
enkpf_results.observations = {z_1,z_2,z_3};

if exist('x_hatenkfP1','var')
    enkpf_results.x_wave1 = x_hatenkfP1;
end
if exist('x_hatenkfP2','var')
    enkpf_results.x_wave2 = x_hatenkfP2;
end
if exist('x_hatenkfP3','var')
    enkpf_results.x_wave3 = x_hatenkfP3;
end

%% ================================================================
% 6. DETERMINE INITIAL CONDITIONS (FIXED: p(4) for I0)
% ================================================================
N = N_pop; % Use this country's fitted population, saved by the hybrid code.
if ~isscalar(N) || ~isfinite(N) || N <= 0
    error('Policy:InvalidPopulation', 'The saved N_pop must be positive and finite.');
end

% --- Wave 1 ---
Q0_1 = z_1(1,1);
R0_1 = z_1(2,1);
% Reuse the calibrated initialization; p(4) is I0.
x0_wave1 = x0fcn_1;

% --- Wave 2 ---
Q0_2 = z_2(1,1);
R0_2 = z_2(2,1);
if exist('x_hatenkfP1','var') && ~isempty(x_hatenkfP1)
    S20 = x_hatenkfP1(2,end);
else
    S20 = N - Q0_2 - R0_2 - params_wave2(4);
end
x0_wave2 = @(p) [N, S20, p(4), Q0_2, R0_2];

% --- Wave 3 ---
Q0_3 = z_3(1,1);
R0_3 = z_3(2,1);
if exist('x_hatenkfP2','var') && ~isempty(x_hatenkfP2)
    S30 = x_hatenkfP2(2,end);
else
    S30 = N - Q0_3 - R0_3 - params_wave3(4);
end
x0_wave3 = @(p) [N, S30, p(4), ...
    Q0_3, ...
    R0_3];

%% ================================================================
% 7. TIME VECTORS
% ================================================================
wave_dates = {Date1(:), Date2(:), Date3(:)};
for w = 1:3
    if ~isdatetime(wave_dates{w}) || any(isnat(wave_dates{w})) ...
            || any(diff(wave_dates{w}) <= days(0))
        error('Policy:InvalidDates', ...
            'Wave %d must have increasing calendar dates. Rerun the country hybrid script.', w);
    end
end
T1 = 1 + days(wave_dates{1} - wave_dates{1}(1))';
T2 = 1 + days(wave_dates{2} - wave_dates{2}(1))';
T3 = 1 + days(wave_dates{3} - wave_dates{3}(1))';
if numel(T1) ~= size(z_1,2) || numel(T2) ~= size(z_2,2) || numel(T3) ~= size(z_3,2)
    error('Policy:DateMismatch', 'Saved wave dates and observations have different lengths.');
end

%% ================================================================
% 8. INTERVENTION SCENARIOS
% ================================================================
common_beta_f_change = 0.05; % Equal magnitude; only activation time differs.
improvement_scenarios = [common_beta_f_change, common_beta_f_change, 0.00];
activation_fractions = [0.10, 0.30, NaN]; % Fraction of elapsed wave duration.
policy_settings = struct( ...
    'activation_fractions', activation_fractions, ...
    'relative_beta_f_changes', improvement_scenarios, ...
    'activation_definition', 'Wave start + fraction * (last date - first date)', ...
    'source_workspace', enkpfWorkspace, ...
    'comparison_note', sprintf(['Equal +%.1f%% beta_f changes at %.0f%% versus %.0f%% ' ...
        'of wave duration compare onset timing within the model, not causal policy effects.'], ...
        100*common_beta_f_change, 100*activation_fractions(1), 100*activation_fractions(2)));
policy_ode_options = odeset('RelTol',1e-7,'AbsTol',1e-9,'NonNegative',1:9);
scenario_names = { ...
    'Early Intervention', ...
    'Late Intervention', ...
    'No Change'};
n_scenarios = numel(improvement_scenarios);

fprintf('\n============================================================\n');
fprintf('        POLICY SCENARIOS\n');
fprintf('============================================================\n');
for s = 1:n_scenarios
    if isfinite(activation_fractions(s))
        fprintf('%s: +%.1f%% beta_f, activated at %.0f%% of wave duration\n', ...
            scenario_names{s}, 100*improvement_scenarios(s), 100*activation_fractions(s));
    else
        fprintf('%s: baseline parameters throughout the wave\n', scenario_names{s});
    end
end

%% ================================================================
% 9. RUN POLICY ANALYSIS
% ================================================================
wave_params = {params_wave1, params_wave2, params_wave3};
wave_time   = {T1, T2, T3};
wave_x0     = {x0_wave1, x0_wave2, x0_wave3};
wave_data   = {z_1, z_2, z_3};
n_waves = 3;

policy_results = struct();
peak_matrix = NaN(n_waves,n_scenarios);
baseline_peaks = NaN(n_waves,1);
modified_peaks = NaN(n_waves,n_scenarios);
activation_times = Inf(n_waves,n_scenarios);
activation_elapsed_days = NaN(n_waves,n_scenarios);
activation_date_labels = strings(n_waves,n_scenarios);
wave_durations = cellfun(@(t) t(end)-t(1), wave_time)';

%% ================================================================
% 10. LOOP OVER WAVES
% ================================================================
for w = 1:n_waves
    fprintf('\n------------------------------------------------------------\n');
    fprintf('Wave %d\n',w);
    fprintf('------------------------------------------------------------\n');
    baseline_params = wave_params{w};
    T_wave          = wave_time{w};
    x0_func         = wave_x0{w};

    % All scenarios start from the same baseline physical state.
    x0_baseline = x0_func(baseline_params);
    [x_baseline, baseline_diagnostics] = simulate_behavioral_intervention( ...
        T_wave, x0_baseline, baseline_params, 0, Inf, policy_ode_options);
    baseline_peak = max(x_baseline(:,4)); % Peak isolated cases Q(t).
    baseline_peaks(w) = baseline_peak;
    fprintf('Baseline peak = %.4f\n', baseline_peak);

    wave_name = sprintf('wave%d',w);
    policy_results.(wave_name).baseline_parameters = baseline_params;
    policy_results.(wave_name).baseline_peak = baseline_peak;
    policy_results.(wave_name).baseline_trajectory = x_baseline;
    policy_results.(wave_name).baseline_diagnostics = baseline_diagnostics;
    policy_results.(wave_name).times = T_wave;
    policy_results.(wave_name).dates = wave_dates{w};
    policy_results.(wave_name).scenarios = cell(n_scenarios,1);

    % Integrate baseline until activation, then increase beta_f. No reset of
    % N,S,I,Q,R occurs at intervention activation.
    for s = 1:n_scenarios
        if isfinite(activation_fractions(s))
            activation_elapsed_days(w,s) = activation_fractions(s) * wave_durations(w);
            activation_times(w,s) = T_wave(1) + activation_elapsed_days(w,s);
            activation_date = wave_dates{w}(1) + days(activation_elapsed_days(w,s));
            activation_date_labels(w,s) = string(activation_date, 'yyyy-MM-dd HH:mm:ss');
            [x_modified, intervention_diagnostics] = simulate_behavioral_intervention( ...
                T_wave, x0_baseline, baseline_params, improvement_scenarios(s), ...
                activation_times(w,s), policy_ode_options);
        else
            activation_date = NaT;
            x_modified = x_baseline; % Exactly the same no-change baseline.
            intervention_diagnostics = baseline_diagnostics;
        end
        modified_params = baseline_params;
        modified_params(2) = baseline_params(2) * (1 + improvement_scenarios(s));
        modified_peak = max(x_modified(:,4));
        modified_peaks(w,s) = modified_peak;

        if baseline_peak > 0
            peak_reduction = ((baseline_peak - modified_peak) / baseline_peak) * 100;
        else
            peak_reduction = NaN;
        end
        peak_matrix(w,s) = peak_reduction;
        policy_results.(wave_name).scenarios{s} = struct( ...
            'scenario', scenario_names{s}, ...
            'improvement', improvement_scenarios(s), ...
            'activation_fraction', activation_fractions(s), ...
            'activation_time', activation_times(w,s), ...
            'activation_elapsed_days', activation_elapsed_days(w,s), ...
            'activation_date', activation_date, ...
            'modified_beta_f', modified_params(2), ...
            'trajectory', x_modified, ...
            'integration_diagnostics', intervention_diagnostics, ...
            'modified_peak', modified_peak, ...
            'peak_reduction', peak_reduction);
        fprintf('%s: %.4f%% peak reduction (activation elapsed day %.3f)\n', ...
            scenario_names{s}, peak_reduction, activation_elapsed_days(w,s));
    end
end

%% ================================================================
% 11. AVERAGE IMPACT
% ================================================================
avg_impact = mean(peak_matrix,1,'omitnan');
fprintf('\n============================================================\n');
fprintf('        AVERAGE POLICY IMPACT\n');
fprintf('============================================================\n');
for s = 1:n_scenarios
    fprintf('%s: %.4f%%\n', scenario_names{s}, avg_impact(s));
end

%% ================================================================
% 12-14. CREATE SUMMARY TABLES
% ================================================================
policy_table = table( ...
    string(scenario_names)', ...
    improvement_scenarios(:)*100, ...
    avg_impact(:), ...
    peak_matrix(1,:)', ...
    peak_matrix(2,:)', ...
    peak_matrix(3,:)', ...
    'VariableNames', { ...
    'Scenario', ...
    'BetaF_Change_Percent', ...
    'Average_Peak_Reduction_Percent', ...
    'Wave1_Reduction_Percent', ...
    'Wave2_Reduction_Percent', ...
    'Wave3_Reduction_Percent'});

policy_table.Activation_Fraction = activation_fractions(:);
policy_table.Wave1_Activation_Elapsed_Days = activation_elapsed_days(1,:)';
policy_table.Wave1_Activation_Model_Time = activation_times(1,:)';
policy_table.Wave1_Activation_Date = activation_date_labels(1,:)';
policy_table.Wave2_Activation_Elapsed_Days = activation_elapsed_days(2,:)';
policy_table.Wave2_Activation_Model_Time = activation_times(2,:)';
policy_table.Wave2_Activation_Date = activation_date_labels(2,:)';
policy_table.Wave3_Activation_Elapsed_Days = activation_elapsed_days(3,:)';
policy_table.Wave3_Activation_Model_Time = activation_times(3,:)';
policy_table.Wave3_Activation_Date = activation_date_labels(3,:)';

wave_summary = table( ...
    (1:3)', ...
    baseline_peaks, ...
    modified_peaks(:,1), ...
    modified_peaks(:,2), ...
    modified_peaks(:,3), ...
    peak_matrix(:,1), ...
    peak_matrix(:,2), ...
    peak_matrix(:,3), ...
    'VariableNames', { ...
    'Wave', ...
    'Baseline_Peak', ...
    'Early_Intervention_Peak', ...
    'Late_Intervention_Peak', ...
    'No_Change_Peak', ...
    'Early_Reduction_Percent', ...
    'Late_Reduction_Percent', ...
    'NoChange_Reduction_Percent'});

wave_summary.Wave_Duration_Days = wave_durations;
wave_summary.Wave_Start_Date = [wave_dates{1}(1); wave_dates{2}(1); wave_dates{3}(1)];
wave_summary.Wave_End_Date = [wave_dates{1}(end); wave_dates{2}(end); wave_dates{3}(end)];
wave_summary.Early_Activation_Elapsed_Days = activation_elapsed_days(:,1);
wave_summary.Late_Activation_Elapsed_Days = activation_elapsed_days(:,2);
wave_summary.Early_Activation_Model_Time = activation_times(:,1);
wave_summary.Late_Activation_Model_Time = activation_times(:,2);
wave_summary.Early_Activation_Date = activation_date_labels(:,1);
wave_summary.Late_Activation_Date = activation_date_labels(:,2);
wave_summary.Early_BetaF_Change_Percent = repmat(100*improvement_scenarios(1), n_waves, 1);
wave_summary.Late_BetaF_Change_Percent = repmat(100*improvement_scenarios(2), n_waves, 1);

parameter_table = table( ...
    (1:3)', ...
    [params_wave1(1); params_wave2(1); params_wave3(1)], ...
    [params_wave1(2); params_wave2(2); params_wave3(2)], ...
    [params_wave1(3); params_wave2(3); params_wave3(3)], ...
    [params_wave1(4); params_wave2(4); params_wave3(4)], ...
    'VariableNames', ...
    {'Wave','Beta','Beta_f','Mu_f','I0'});

%% ================================================================
% 15-16. SAVE CSV & MAT FILES
% ================================================================
writetable(policy_table, fullfile(xlsxDir,'EnKPF_G_policy_impact_summary.csv'));
writetable(wave_summary, fullfile(xlsxDir,'EnKPF_G_wave_policy_summary.csv'));
writetable(parameter_table, fullfile(xlsxDir,'EnKPF_G_policy_parameters.csv'));

save(fullfile(matDir,'EnKPF_G_policy_results.mat'), ...
    'policy_results','peak_matrix','avg_impact','baseline_peaks', ...
    'modified_peaks','policy_table','wave_summary','parameter_table', ...
    'enkpf_results','improvement_scenarios','scenario_names', ...
    'policy_settings','activation_fractions','activation_times', ...
    'activation_elapsed_days','activation_date_labels','wave_dates','wave_durations');

%% ================================================================
% 17-20. GENERATE PLOTS
% ================================================================
% Figure 1: Policy Impact by Wave
fig1 = figure('Color','w','Position',[100 100 1000 600]);
bar(peak_matrix');
xlabel('Intervention Scenario'); ylabel('Peak Reduction (%)');
set(gca, 'XTick', 1:n_scenarios, 'XTickLabel', scenario_names);
legend({'Wave 1','Wave 2','Wave 3'}, 'Location', 'best');
title('EnKPF-G: Policy Impact by COVID-19 Wave'); grid on; box on;
savefig(fig1, fullfile(polfigDir,'EnKPF_G_policy_impact_by_wave.fig'));
exportgraphics(fig1, fullfile(polfigDir,'EnKPF_G_policy_impact_by_wave.png'), 'Resolution', 300);
close(fig1);

% Figure 2: Average Policy Impact
fig2 = figure('Color','w','Position',[150 150 800 550]);
bar(avg_impact);
xlabel('Intervention Scenario'); ylabel('Average Peak Reduction (%)');
set(gca, 'XTick', 1:n_scenarios, 'XTickLabel', {'Early','Late','No Change'});
title('EnKPF-G: Average Policy Impact'); grid on; box on;
for s = 1:n_scenarios
    if isfinite(avg_impact(s))
        text(s, avg_impact(s), sprintf(' %.2f%%', avg_impact(s)), ...
            'HorizontalAlignment','center', 'VerticalAlignment','bottom', 'FontWeight','bold');
    end
end
savefig(fig2, fullfile(polfigDir,'EnKPF_G_average_policy_impact.fig'));
exportgraphics(fig2, fullfile(polfigDir,'EnKPF_G_average_policy_impact.png'), 'Resolution', 300);
close(fig2);

% Figure 3: beta_f Evolution
fig3 = figure('Color','w','Position',[200 200 800 550]);
beta_f_values = [params_wave1(2), params_wave2(2), params_wave3(2)];
plot(1:3, beta_f_values, 'o-', 'LineWidth', 2, 'MarkerSize', 8);
xlabel('COVID-19 Wave'); ylabel('\beta_f');
title('EnKPF-G: Evolution of \beta_f');
xticks(1:3); xticklabels({'Wave 1','Wave 2','Wave 3'}); grid on; box on;
savefig(fig3, fullfile(polfigDir,'EnKPF_G_beta_f_evolution.fig'));
exportgraphics(fig3, fullfile(polfigDir,'EnKPF_G_beta_f_evolution.png'), 'Resolution', 300);
close(fig3);

% Figure 4: Intervention Effect Across Waves
fig4 = figure('Color','w','Position',[100 100 1100 650]);
plot(1:3, peak_matrix(:,1), 'o-', 'LineWidth', 2, 'MarkerSize', 8); hold on;
plot(1:3, peak_matrix(:,2), 's-', 'LineWidth', 2, 'MarkerSize', 8);
plot(1:3, peak_matrix(:,3), '^-', 'LineWidth', 2, 'MarkerSize', 8);
xlabel('COVID-19 Wave'); ylabel('Peak Reduction (%)');
xticks(1:3); xticklabels({'Wave 1','Wave 2','Wave 3'});
legend(scenario_names, 'Location', 'best');
title('EnKPF-G: Intervention Effect Across Waves'); grid on; box on;
savefig(fig4, fullfile(polfigDir,'EnKPF_G_intervention_across_waves.fig'));
exportgraphics(fig4, fullfile(polfigDir,'EnKPF_G_intervention_across_waves.png'), 'Resolution', 300);
close(fig4);

%% ================================================================
% 21. TEXT REPORT
% ================================================================
reportFile = fullfile(reportDir, 'EnKPF_G_policy_impact_report.txt');
fid = fopen(reportFile,'w');
if fid < 0
    error('Policy:ReportOpen', 'Could not create the policy report: %s', reportFile);
end
fprintf(fid,'============================================================\n');
fprintf(fid,'       EnKPF-G POLICY IMPACT ANALYSIS REPORT\n');
fprintf(fid,'============================================================\n\n');
fprintf(fid,'METHOD:\nGaussian Ensemble Kalman Particle Filter (EnKPF-G)\napplied to three COVID-19 waves in Korea.\n\n');
fprintf(fid,'PARAMETER OF INTEREST:\nbeta_f (behavioral/fear-related transmission parameter)\n\n');
fprintf(fid,'SCENARIOS:\n');
for s = 1:n_scenarios
    fprintf(fid,'%s: %.1f%% beta_f change, activation fraction %.2f\n', ...
        scenario_names{s}, improvement_scenarios(s)*100, activation_fractions(s));
end

fprintf(fid, '\nActivation uses elapsed calendar days within each wave.\n');
fprintf(fid, 'Both scenarios increase beta_f by %.1f%%, activated after %.0f%% versus %.0f%% of wave duration.\n', ...
    100*common_beta_f_change, 100*activation_fractions(1), 100*activation_fractions(2));
fprintf(fid, 'This compares onset timing within the model; results are conditional scenarios, not causal policy-effect estimates.\n');
fprintf(fid,'\n============================================================\n');
fprintf(fid,'PARAMETER ESTIMATES\n');
fprintf(fid,'============================================================\n');
for w = 1:3
    p = wave_params{w};
    fprintf(fid, 'Wave %d: beta=%.8f, beta_f=%.8f, mu_f=%.8f, I0=%.4f\n', ...
        w, p(1), p(2), p(3), p(4));
end

fprintf(fid,'\n============================================================\n');
fprintf(fid,'POLICY IMPACT\n');
fprintf(fid,'============================================================\n');
for w = 1:3
    fprintf(fid,'\nWave %d\n',w);
    fprintf(fid,'Baseline peak: %.4f\n', baseline_peaks(w));
    for s = 1:n_scenarios
        fprintf(fid, '%s: %.4f%% peak reduction; activation elapsed day %.3f; date %s\n', ...
            scenario_names{s}, peak_matrix(w,s), activation_elapsed_days(w,s), ...
            char(activation_date_labels(w,s)));
    end
end

fprintf(fid,'\n============================================================\n');
fprintf(fid,'AVERAGE ACROSS WAVES\n');
fprintf(fid,'============================================================\n');
fprintf(fid, 'Early intervention: %.4f%%\n', avg_impact(1));
fprintf(fid, 'Late intervention: %.4f%%\n', avg_impact(2));
fprintf(fid, 'No change: %.4f%%\n', avg_impact(3));
if avg_impact(2) ~= 0
    fprintf(fid, 'Early/Late effectiveness ratio: %.4f\n', avg_impact(1)/avg_impact(2));
end

fclose(fid);

%% ================================================================
% 22-23. SAVE COMPLETE WORKSPACE COPY & DISPLAY
% ================================================================
save(fullfile(matDir,'EnKPF_G_policy_complete_workspace.mat'));

fprintf('\n============================================================\n');
fprintf('              ANALYSIS COMPLETE\n');
fprintf('============================================================\n');
fprintf('\nResults saved separately in:\n%s\n\n', resultsRoot);
