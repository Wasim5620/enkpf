function [protocol, countries] = native_forecast_config()
%NATIVE_FORECAST_CONFIG Declared native-code experiments; no test tuning.
protocol.ProtocolID = 'NativeMATLAB_OriginalFilters_20261020_v1';
protocol.EnsembleSize = 200;
protocol.ObservationRelativeSD = 0.10;
protocol.Seeds = [0,1,123,2026,202601];
protocol.TrainingFractions = [0.50,0.65,0.80];
protocol.ScoreHorizons = [7,14,28];
protocol.PrimaryHorizon = 14;
protocol.OptimizerMaxIterations = 1500;
protocol.OptimizerMaxEvaluations = 1500;
protocol.ForecastRelTol = 1e-6;
protocol.ForecastAbsTol = 1e-8;
protocol.ForecastDescription = 'Each filtered member retains its cutoff parameters. Daily deterministic ode45, physical projection, no post-cutoff process noise or observations.';
protocol.MethodDescription = 'Authentic enkfnew2026 then enkfP_G, without an intervening RNG reset. Distinct random draws per method; no claim of identical initial members or common random arrays.';
protocol.PriorDescription = 'Unweighted training-only LSM; original raw-parameter MiniFisher1 covariance and trajectory-variance process covariance. No log-coordinate AMM harmonization.';
protocol.PeakDescription = 'Wave-1 historical peaks: second prominence>=300 peak for Korea; observed maximum for Japan/Pakistan. Retrospective illustrative origins, not real-time detection.';
protocol.LaterWaveDescription = 'Fixed-origin extension carries the preceding full static LSM susceptible endpoint and fitted parameters only. It resets N to country population, Q/R to observed wave-start counts, and refits I0; no preceding ensemble uncertainty is carried. Earlier-wave observations are available before the later origin. This extension is not a historical peak-script reproduction.';
protocol.SeedDescription = 'Five declared computational seeds; no selection by test score. Script reproduction uses the original country seed separately and is never pooled as independent additional evidence.';
protocol.IntervalDescription = 'Empirical latent ensemble 2.5/97.5 percentiles, not measurement-inclusive predictive intervals or confidence intervals for the ensemble mean.';
protocol.ResidualAICDescription = 'n*log(SSE/n)+2*4 is a residual-based descriptive score, not held-out model-selection AIC.';
protocol.ValidationScope = 'Internal retrospective development using previously examined historical data. Not preregistered, independent external or prospective validation. Retain failures and unfavorable results.';
names = {'Korea','Japan','Pakistan'};
folders = {'Korea','Japan','Pak'};
files = {'Coviddata-korea1.xlsx','covid_data-Japan1.xlsx','covid_data-pak1.xlsx'};
recoveries = {'Rec_Acc','RecAcc','RecAcc'};
rows = {[27,204;204,296;296,391],[50,160;160,275;275,391],[20,230;230,375;375,480]};
population = [52e6,125.8e6,221e6];
p0 = {[.1,.25,.01,22],[.1,.1,.01,20],[.1,.25,.01,22]};
seeds = [1,123,1]; tol = [1e-3,1e-4,1e-3];
scripts = {'Methods/CountryScripts/Korea/forecast_wave1_old.m','Methods/CountryScripts/Japan/forecast_wave1_new.m','Methods/CountryScripts/Pak/forecast_wave1.m'};
for k = 1:3
    countries(k) = struct('Name',names{k},'Folder',folders{k},'DataFile',files{k}, ...
        'RecoveredColumn',recoveries{k},'WaveRows',rows{k},'Population',population(k), ...
        'InitialParameters',p0{k},'ScriptSeed',seeds(k),'Tolerance',tol(k), ...
        'ReferenceScript',scripts{k}); %#ok<AGROW>
end
end
