function result = run_legacy_forecast_pair(z_train, horizon, p, V, Q, x0fcn, model, y2fcn, options)
%RUN_LEGACY_FORECAST_PAIR Existing filters and pure forecasts, declared seed.
% Receives no held-out observations. The same seed/order is reused for noise
% comparisons: EnKF then the Gaussian-residual-weighted EnKPF, without an
% intervening reset. Caller RNG is restored even on error.
if nargin < 9 || isempty(options), options = struct(); end
if ~isfield(options,'EnsembleSize'), options.EnsembleSize = 200; end
if ~isfield(options,'Seed'), options.Seed = 123; end
if ~isfield(options,'ObservationRelativeSD'), options.ObservationRelativeSD = 0.10; end
if ~isfield(options,'ODEOptions')
    options.ODEOptions = odeset('RelTol',1e-6,'AbsTol',1e-8);
end
validateattributes(z_train, {'numeric'}, {'2d','real','finite','nonnegative'}, mfilename,'z_train');
if size(z_train,1) ~= 2 || size(z_train,2) < 2
    error('run_legacy_forecast_pair:Data','Supply Q/R as a 2-by-training-day array.');
end
validateattributes(horizon, {'numeric'}, {'scalar','integer','positive','finite'}, mfilename,'horizon');
validateattributes(options.EnsembleSize, {'numeric'}, {'scalar','integer','>=',2,'finite'}, mfilename,'EnsembleSize');
validateattributes(options.Seed, {'numeric'}, {'scalar','integer','nonnegative','<=',2^32-1,'finite'}, mfilename,'Seed');
validateattributes(options.ObservationRelativeSD, {'numeric'}, {'scalar','real','finite','nonnegative'}, mfilename,'ObservationRelativeSD');
callerRNG = rng;
restoreRNG = onCleanup(@() rng(callerRNG)); %#ok<NASGU>
rng(options.Seed,'twister');
result.random_state_before_assimilation = rng;
n = options.EnsembleSize;

[a.state_mean,a.observation_mean,a.parameter_mean,a.state_covariance, ...
    a.observation_covariance,a.final_members,a.history,a.parameter_correlation,a.diagnostics] = ...
    enkfnew2026(z_train,y2fcn,Q,V,x0fcn,p,n,model,options.ObservationRelativeSD);
[b.state_mean,b.observation_mean,b.parameter_mean,b.state_covariance, ...
    b.observation_covariance,b.final_members,b.final_parameters,b.history, ...
    b.parameter_correlation,b.diagnostics] = ...
    enkfP_G(z_train,y2fcn,Q,V,x0fcn,p,n,model,options.ObservationRelativeSD);
result.random_state_after_assimilation = rng;
originTime = size(z_train,2)-1;
a.origin = a.history(:,:,end);
b.origin = b.history(:,:,end);
[a.forecast_ensemble,a.forecast_states,a.forecast_diagnostics] = ...
    forecast_epidemic_ensemble(a.origin,horizon,model,y2fcn,options.ODEOptions,originTime);
[b.forecast_ensemble,b.forecast_states,b.forecast_diagnostics] = ...
    forecast_epidemic_ensemble(b.origin,horizon,model,y2fcn,options.ODEOptions,originTime);

methods = {'EnKF','EnKPF'};
for k = 1:2
    if k == 1, item = a; else, item = b; end
    assert_physical_history(item.history);
    assert_physical_history(item.forecast_states);
    if size(item.forecast_ensemble,1) ~= 2 || size(item.forecast_ensemble,2) ~= horizon ...
            || size(item.forecast_ensemble,3) ~= n || any(~isfinite(item.forecast_ensemble(:)))
        error('run_legacy_forecast_pair:Forecast','Invalid %s forecast shape or values.',methods{k});
    end
    item.forecast_mean = mean(item.forecast_ensemble,3);
    item.forecast_low = prctile(item.forecast_ensemble,2.5,3);
    item.forecast_high = prctile(item.forecast_ensemble,97.5,3);
    result.(methods{k}) = item;
end
result.EnsembleSize = n;
result.Seed = options.Seed;
result.ForecastOriginElapsedDay = originTime;
result.TestObservationsAssimilated = false;
end

function assert_physical_history(history)
if size(history,1) ~= 9 || isempty(history) || any(~isfinite(history(:)))
    error('run_legacy_forecast_pair:History','A finite nine-coordinate member history is required.');
end
members = reshape(history,9,[]);
sf = members(1,:)-sum(members(2:5,:),1);
tolerance = 64*eps(max(abs(members(1,:)),1));
if any(members(:) < -1e-8) || any(members(1,:) <= 0) || any(sf < -tolerance)
    error('run_legacy_forecast_pair:Physical','The forecast contains nonphysical ensemble members.');
end
end
