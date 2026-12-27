function [Y, X, diagnostics] = forecast_epidemic_ensemble(origin, nDays, model, y2fcn, solverOptions, originTime)
%FORECAST_EPIDEMIC_ENSEMBLE Pure forecasts from filtered state-parameter members.
% origin: [N,S,I,Q,R,beta,beta_f,mu_f,I0]-by-member analysis ensemble.
% Y is output-by-day-by-member; X is augmented-state-by-day-by-member.
% No observations, fitted future parameters, or future process covariance are
% accepted. Each member retains its own cutoff parameters during prediction.
% Physical projection is applied at the cutoff and after every daily ODE step.

if nargin < 5 || isempty(solverOptions)
    solverOptions = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
end
if nargin < 6
    originTime = 0;
end
if size(origin, 1) ~= 9 || isempty(origin) || any(~isfinite(origin(:)))
    error('forecast_epidemic_ensemble:Origin', 'origin must be a finite 9-by-member augmented ensemble.');
end
if ~isscalar(nDays) || ~isfinite(nDays) || nDays < 0 || nDays ~= fix(nDays)
    error('forecast_epidemic_ensemble:Horizon', 'nDays must be a nonnegative integer.');
end
if ~isscalar(originTime) || ~isfinite(originTime)
    error('forecast_epidemic_ensemble:OriginTime', 'originTime must be finite.');
end
[origin, originDiagnostics] = project_epidemic_state(double(origin));
nMembers = size(origin, 2);
nStates = 5;
sampleOutput = double(y2fcn(origin(1:nStates, 1)', origin(nStates+1:end, 1)'));
nOutputs = numel(sampleOutput);
if isempty(sampleOutput) || any(~isfinite(sampleOutput(:)))
    error('forecast_epidemic_ensemble:Observation', 'The observation operator must return finite output.');
end
Y = zeros(nOutputs, nDays, nMembers);
X = zeros(size(origin, 1), nDays, nMembers);
corrected = false(nDays, nMembers);
negativeSfBefore = false(nDays, nMembers);
maximumChange = zeros(nDays, nMembers);
minimumSf = zeros(nDays, nMembers);
solverOptions = odeset(solverOptions, 'NonNegative', 1:nStates);

% The calling scripts establish the pool. Members are independent during
% forecasting; no member receives an observation update after the cutoff.
parfor member = 1:nMembers
    current = origin(:, member);
    parameters = current(nStates+1:end);
    memberY = zeros(nOutputs, nDays);
    memberX = zeros(size(origin, 1), nDays);
    memberCorrected = false(nDays, 1);
    memberNegativeSf = false(nDays, 1);
    memberMaximumChange = zeros(nDays, 1);
    memberMinimumSf = zeros(nDays, 1);
    for day = 1:nDays
        times = originTime + [day-1, day];
        [solvedTimes, trajectory] = ode45(@(t, x) model(t, x, parameters), times, current, solverOptions);
        if isempty(solvedTimes) || abs(solvedTimes(end) - times(end)) > 1e-9
            error('forecast_epidemic_ensemble:IncompleteIntegration', ...
                'Member %d did not reach forecast day %d.', member, day);
        end
        [current, stepDiagnostics] = project_epidemic_state(trajectory(end, :)');
        prediction = double(y2fcn(current(1:nStates)', parameters'));
        if numel(prediction) ~= nOutputs || any(~isfinite(prediction(:)))
            error('forecast_epidemic_ensemble:InvalidPrediction', ...
                'Invalid model output for member %d, forecast day %d.', member, day);
        end
        memberY(:, day) = prediction(:);
        memberX(:, day) = current;
        memberCorrected(day) = stepDiagnostics.corrected_count > 0;
        memberNegativeSf(day) = stepDiagnostics.negative_Sf_before_count > 0;
        memberMaximumChange(day) = stepDiagnostics.maximum_absolute_change;
        memberMinimumSf(day) = stepDiagnostics.minimum_Sf;
    end
    Y(:, :, member) = memberY;
    X(:, :, member) = memberX;
    corrected(:, member) = memberCorrected;
    negativeSfBefore(:, member) = memberNegativeSf;
    maximumChange(:, member) = memberMaximumChange;
    minimumSf(:, member) = memberMinimumSf;
end
diagnostics.origin = originDiagnostics;
diagnostics.nMembers = nMembers;
diagnostics.nForecastDays = nDays;
diagnostics.originTime = originTime;
diagnostics.corrected_members_by_day = sum(corrected, 2)';
diagnostics.negative_Sf_before_count_by_day = sum(negativeSfBefore, 2)';
diagnostics.maximum_absolute_change_by_day = max(maximumChange, [], 2)';
diagnostics.minimum_Sf_by_day = min(minimumSf, [], 2)';
diagnostics.process_noise_after_cutoff = false;
diagnostics.test_observations_assimilated = false;
end
