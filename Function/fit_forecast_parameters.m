function [p, trajectory, V, FIM, info] = fit_forecast_parameters( ...
    T, observations, x0fcn, model, y2fcn, options)
%FIT_FORECAST_PARAMETERS Bounded multistart calibration using training only.
% observations is time-by-output. Four positive parameters are estimated in
% log coordinates: beta,beta_f,mu_f,I0. Training-only stream RMS scales give
% Q and R comparable influence. No future observations or fitted MAT files
% are accepted by this helper.
% The local prior is based on weighted residual sensitivities in log space.
% A named marginal log-SD cap preserves its correlation and PSD structure.
% info.logParameterMean and info.logCovariance define a lognormal prior whose
% original-scale mean is p; V is its exact original-scale covariance.

if nargin < 6 || isempty(options), options = struct(); end
if ~isstruct(options) || ~isscalar(options)
    error('fit_forecast_parameters:Options', 'options must be a scalar structure.');
end
T = double(T(:));
observations = double(observations);
if numel(T) < 3 || any(~isfinite(T)) || any(diff(T) <= 0)
    error('fit_forecast_parameters:Times', 'At least three increasing finite training times are required.');
end
if size(observations,1) ~= numel(T) || any(~isfinite(observations(:))) ...
        || any(observations(:) < 0) || isempty(observations)
    error('fit_forecast_parameters:Observations', 'Supply finite, nonnegative time-by-output training observations.');
end
if ~isfield(options, 'ParameterLower') || ~isfield(options, 'ParameterUpper')
    error('fit_forecast_parameters:Bounds', 'Specify positive ParameterLower and ParameterUpper for beta,beta_f,mu_f,I0.');
end
parameterLower = double(options.ParameterLower(:)');
parameterUpper = double(options.ParameterUpper(:)');
if numel(parameterLower) ~= 4 || numel(parameterUpper) ~= 4 || any(~isfinite([parameterLower,parameterUpper])) ...
        || any(parameterLower <= 0) || any(parameterUpper <= parameterLower)
    error('fit_forecast_parameters:Bounds', 'Bounds must contain four positive finite lower/upper pairs.');
end
numberStarts = get_option('NumberStarts', 6);
seed = get_option('Seed', 2026);
maximumLogSD = get_option('MaximumLogPriorSD', 0.35);
maximumIterations = get_option('MaximumIterations', 250);
maximumEvaluations = get_option('MaximumFunctionEvaluations', 1800);
relativeInformationFloor = get_option('InformationRelativeFloor', 1e-10);
solverRequest = lower_char(get_option('Solver', 'auto'));
if ~isscalar(numberStarts) || ~isfinite(numberStarts) || numberStarts < 1 || numberStarts ~= fix(numberStarts) ...
        || ~isscalar(maximumLogSD) || ~isfinite(maximumLogSD) || maximumLogSD <= 0 ...
        || ~isscalar(relativeInformationFloor) || ~isfinite(relativeInformationFloor) ...
        || relativeInformationFloor <= 0 || relativeInformationFloor >= 1 ...
        || ~isscalar(seed) || ~isfinite(seed) || seed < 0 || seed >= 2^32 || seed ~= fix(seed) ...
        || ~isscalar(maximumIterations) || ~isfinite(maximumIterations) ...
        || maximumIterations < 1 || maximumIterations ~= fix(maximumIterations) ...
        || ~isscalar(maximumEvaluations) || ~isfinite(maximumEvaluations) ...
        || maximumEvaluations < 1 || maximumEvaluations ~= fix(maximumEvaluations)
    error('fit_forecast_parameters:Options', 'Invalid start count, log-prior SD cap, or information eigenvalue floor.');
end
logLower = log(parameterLower);
logUpper = log(parameterUpper);
streamScales = max(sqrt(mean(observations.^2,1)), 1);
nObs = numel(observations);
degreesOfFreedom = max(nObs-4, 1);
solverOptions = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'NonNegative', 1:5);

starts = get_option('StartParameters', sqrt(parameterLower.*parameterUpper));
starts = double(starts);
if isvector(starts), starts = starts(:)'; end
if size(starts,2) ~= 4 || any(~isfinite(starts(:))) || any(starts(:) <= 0)
    error('fit_forecast_parameters:Starts', 'StartParameters must contain positive four-parameter rows.');
end
starts = min(max(starts,parameterLower),parameterUpper);
numberStarts = max(numberStarts,size(starts,1));
% This local stream leaves the caller's ensemble RNG state unchanged.
designStream = RandStream('mt19937ar','Seed',seed);
if size(starts,1) < numberStarts
    design = rand(designStream,numberStarts-size(starts,1),4);
    starts = [starts; exp(logLower+design.*(logUpper-logLower))];
end

useLeastSquares = exist('lsqnonlin','file') == 2;
if useLeastSquares
    try
        useLeastSquares = license('test','Optimization_Toolbox');
    catch
        useLeastSquares = false;
    end
end
if strcmp(solverRequest,'lsqnonlin') && ~useLeastSquares
    error('fit_forecast_parameters:Solver', 'lsqnonlin was requested but the Optimization Toolbox is unavailable.');
end
if ~ismember(solverRequest,{'auto','lsqnonlin','fminsearch'})
    error('fit_forecast_parameters:Solver', 'Solver must be auto, lsqnonlin, or fminsearch.');
end
useLeastSquares = useLeastSquares && ~strcmp(solverRequest,'fminsearch');
if useLeastSquares
    optimizerOptions = optimoptions('lsqnonlin','Display','off', ...
        'MaxIterations',maximumIterations,'MaxFunctionEvaluations',maximumEvaluations, ...
        'FunctionTolerance',1e-7,'StepTolerance',1e-6,'FiniteDifferenceStepSize',1e-3);
else
    optimizerOptions = optimset('Display','off','MaxIter',maximumIterations, ...
        'MaxFunEvals',maximumEvaluations,'TolX',1e-5,'TolFun',1e-7);
end
weightedObjectives = Inf(numberStarts,1);
rawObjectives = Inf(numberStarts,1);
exitFlags = -Inf(numberStarts,1);
iterations = zeros(numberStarts,1);
evaluations = zeros(numberStarts,1);
failedSimulations = zeros(numberStarts,1);
candidateParameters = NaN(numberStarts,4);
messages = strings(numberStarts,1);
bestObjective = Inf;
selectedStart = 0;
currentStart = 1;

for currentStart = 1:numberStarts
    startLog = log(starts(currentStart,:));
    % Keep a feasible starting trajectory available if optimization fails.
    try
        [startPrediction,startTrajectory] = simulate(startLog);
        startResidual = (startPrediction-observations)./streamScales;
        startObjective = sum(startResidual(:).^2);
    catch exception
        startObjective = Inf;
        startTrajectory = [];
        messages(currentStart) = string(exception.message);
    end
    try
        if useLeastSquares
            [candidateLog,~,~,flag,output] = lsqnonlin( ...
                @safe_residual,startLog,logLower,logUpper,optimizerOptions);
        else
            startUnbounded = log_to_unbounded(startLog);
            [candidateUnbounded,~,flag,output] = fminsearch( ...
                @(u) sum(safe_residual(unbounded_to_log(u)).^2), ...
                startUnbounded,optimizerOptions);
            candidateLog = unbounded_to_log(candidateUnbounded);
        end
        [candidatePrediction,candidateTrajectory] = simulate(candidateLog);
        candidateResidual = (candidatePrediction-observations)./streamScales;
        candidateObjective = sum(candidateResidual(:).^2);
        if startObjective < candidateObjective
            candidateLog = startLog;
            candidatePrediction = startPrediction;
            candidateTrajectory = startTrajectory;
            candidateObjective = startObjective;
            flag = 0;
            messages(currentStart) = 'Optimizer did not improve the feasible starting trajectory.';
        end
        if isfield(output,'iterations'), iterations(currentStart) = output.iterations; end
        if isfield(output,'funcCount'), evaluations(currentStart) = output.funcCount; end
        if isfield(output,'message') && strlength(messages(currentStart)) == 0
            messages(currentStart) = string(output.message);
        end
    catch exception
        candidateLog = startLog;
        candidateTrajectory = startTrajectory;
        candidateObjective = startObjective;
        flag = -1;
        messages(currentStart) = string(exception.message);
        if isfinite(startObjective), candidatePrediction = startPrediction; end
    end
    weightedObjectives(currentStart) = candidateObjective;
    exitFlags(currentStart) = flag;
    if isfinite(candidateObjective)
        candidateParameters(currentStart,:) = exp(candidateLog);
        rawResidual = candidatePrediction-observations;
        rawObjectives(currentStart) = sum(rawResidual(:).^2);
        if candidateObjective < bestObjective
            selectedStart = currentStart;
            bestObjective = candidateObjective;
            fittedLog = candidateLog;
            prediction = candidatePrediction;
            trajectory = candidateTrajectory;
        end
    end
end
if selectedStart == 0
    error('fit_forecast_parameters:NoFit', ...
        'No bounded start produced a feasible finite training trajectory. Inspect bounds and initial states.');
end
p = exp(fittedLog);

% Weighted finite differences in the same bounded log-parameter coordinates.
Jlog = zeros(nObs,4);
for j = 1:4
    logPlus = fittedLog; logMinus = fittedLog;
    logPlus(j) = min(fittedLog(j)+1e-3,logUpper(j));
    logMinus(j) = max(fittedLog(j)-1e-3,logLower(j));
    if logPlus(j) == logMinus(j)
        error('fit_forecast_parameters:Jacobian', 'A parameter bound is too narrow for a finite difference.');
    end
    yPlus = simulate(logPlus);
    yMinus = simulate(logMinus);
    derivative = (yPlus-yMinus)./streamScales./(logPlus(j)-logMinus(j));
    Jlog(:,j) = derivative(:);
end
logInformation = Jlog'*Jlog;
logInformation = (logInformation+logInformation')/2;
[directions,eigenMatrix] = eig(logInformation);
eigenvalues = real(diag(eigenMatrix));
largestEigenvalue = max(eigenvalues);
if ~isfinite(largestEigenvalue) || largestEigenvalue <= 0
    error('fit_forecast_parameters:Information', 'The selected fit has no finite local parameter information.');
end
eigenvalueFloor = max(relativeInformationFloor*largestEigenvalue,1e-12);
regularizedEigenvalues = max(eigenvalues,eigenvalueFloor);
varianceScale = bestObjective/degreesOfFreedom;
unrestrictedLogCovariance = varianceScale * ...
    (directions*diag(1./regularizedEigenvalues)*directions');
unrestrictedLogCovariance = real((unrestrictedLogCovariance+unrestrictedLogCovariance')/2);
unrestrictedLogSD = sqrt(max(diag(unrestrictedLogCovariance),0));
capScale = ones(4,1);
nonzeroSD = unrestrictedLogSD > 0;
capScale(nonzeroSD) = min(1,maximumLogSD./unrestrictedLogSD(nonzeroSD));
logCovariance = (capScale.*unrestrictedLogCovariance).*capScale';
logCovariance = (logCovariance+logCovariance')/2;
% Center the original-scale prior mean on the training estimate.
logParameterMean = fittedLog(:)-diag(logCovariance)/2;
V = (p(:)*p).*expm1(logCovariance);
V = real((V+V')/2);
FIM = (logInformation./p(:))./p;
FIM = (FIM+FIM')/2;
residual = prediction-observations;
info.method = 'weighted_least_squares_log_parameters';
info.trainingOnly = true;
info.parameterCenter = p;
info.parameterVariance = diag(V)';
info.fittedLogParameters = fittedLog;
info.logParameterMean = logParameterMean;
info.logCovariance = logCovariance;
info.unrestrictedLogCovariance = unrestrictedLogCovariance;
info.maximumLogPriorSD = maximumLogSD;
info.unrestrictedLogPriorSD = unrestrictedLogSD';
info.logPriorSD = sqrt(max(diag(logCovariance),0))';
info.cappedDirections = sum(capScale < 1);
info.priorCapScale = capScale';
info.streamScales = streamScales;
info.streamScaleMethod = 'Training RMS, floored at one count';
info.nObservations = nObs;
info.nParameters = 4;
info.degreesOfFreedom = degreesOfFreedom;
info.rawSSE = sum(residual(:).^2);
info.residualSSE = info.rawSSE;
info.rawSSEByStream = sum(residual.^2,1);
info.weightedSSE = bestObjective;
info.varianceScale = varianceScale;
info.effectiveRank = sum(eigenvalues > eigenvalueFloor);
info.regularizedDirections = sum(eigenvalues < eigenvalueFloor);
info.informationEigenvalues = eigenvalues;
info.eigenvalueFloor = eigenvalueFloor;
if min(eigenvalues) <= 0
    info.scaledConditionNumber = Inf;
else
    info.scaledConditionNumber = largestEigenvalue/min(eigenvalues);
end
info.regularizedConditionNumber = max(regularizedEigenvalues)/min(regularizedEigenvalues);
info.selectedStart = selectedStart;
info.selectedExitFlag = exitFlags(selectedStart);
info.selectedConverged = exitFlags(selectedStart) > 0;
info.startDesignSeed = seed;
info.parameterLower = parameterLower;
info.parameterUpper = parameterUpper;
if useLeastSquares, info.solver = 'lsqnonlin'; else, info.solver = 'fminsearch-logit'; end
info.startTable = table((1:numberStarts)',weightedObjectives,rawObjectives,exitFlags, ...
    iterations,evaluations,failedSimulations,messages,'VariableNames', ...
    {'Start','WeightedSSE','RawSSE','ExitFlag','Iterations','FunctionEvaluations', ...
    'RejectedSimulations','OptimizerMessage'});
info.startParameters = starts;
info.candidateParameters = candidateParameters;
if info.regularizedDirections > 0
    warning('fit_forecast_parameters:WeakInformation', ...
        '%d of four log-parameter information directions were regularized; prior SD caps are reported separately.', ...
        info.regularizedDirections);
end
if ~info.selectedConverged
    warning('fit_forecast_parameters:IncompleteOptimization', ...
        'The selected feasible training fit has optimizer exit flag %g; inspect start diagnostics.', ...
        info.selectedExitFlag);
end

    function value = get_option(name,default)
        if isfield(options,name), value = options.(name); else, value = default; end
    end

    function value = lower_char(value)
        value = lower(char(value));
    end

    function residualVector = safe_residual(logParameters)
        try
            predicted = simulate(logParameters);
            weightedResidual = (predicted-observations)./streamScales;
            residualVector = weightedResidual(:);
        catch
            failedSimulations(currentStart) = failedSimulations(currentStart)+1;
            residualVector = 1e6*ones(nObs,1);
        end
    end

    function [predicted,states] = simulate(logParameters)
        parameters = exp(logParameters(:)');
        if any(~isfinite(parameters)) || any(parameters < parameterLower*(1-1e-10)) ...
                || any(parameters > parameterUpper*(1+1e-10))
            error('fit_forecast_parameters:CandidateBounds', 'Candidate parameters lie outside the declared bounds.');
        end
        physical = double(x0fcn(parameters));
        physical = physical(:);
        if numel(physical) ~= 5 || any(~isfinite(physical)) || physical(1) <= 0
            error('fit_forecast_parameters:InitialState', 'Initial state must contain five finite physical compartments.');
        end
        tolerance = 32*eps(max(physical(1),1));
        if any(physical(2:5) < -tolerance) ...
                || physical(1)-sum(physical(2:5)) < -tolerance
            error('fit_forecast_parameters:InitialDomain', 'Candidate initial state has negative compartments or negative Sf.');
        end
        initial = project_epidemic_state([physical;parameters(:)]);
        [solvedTimes,states] = ode45(@(t,x) model(t,x,parameters),T,initial,solverOptions);
        if numel(solvedTimes) ~= numel(T) || abs(solvedTimes(end)-T(end)) > 1e-9 ...
                || any(~isfinite(states(:)))
            error('fit_forecast_parameters:Integration', 'Candidate integration did not reach all requested training dates.');
        end
        sf = states(:,1)-sum(states(:,2:5),2);
        tolerance = 1e-8*max(states(:,1),1);
        if any(sf < -tolerance) || any(states(:,2:5) < -tolerance,'all')
            error('fit_forecast_parameters:TrajectoryDomain', 'Candidate training trajectory left the physical state domain.');
        end
        % Remove roundoff-scale excursions only; gross violations above fail.
        states = project_epidemic_state(states')';
        predicted = double(y2fcn(states,parameters));
        if ~isequal(size(predicted),size(observations)) || any(~isfinite(predicted(:))) ...
                || any(predicted(:) < 0)
            error('fit_forecast_parameters:Prediction', 'Candidate model observations are invalid.');
        end
    end

    function u = log_to_unbounded(logParameters)
        fraction = (logParameters-logLower)./(logUpper-logLower);
        fraction = min(max(fraction,1e-8),1-1e-8);
        u = log(fraction./(1-fraction));
    end

    function logParameters = unbounded_to_log(u)
        fraction = 1./(1+exp(-max(min(u(:)',700),-700)));
        logParameters = logLower+fraction.*(logUpper-logLower);
    end
end
