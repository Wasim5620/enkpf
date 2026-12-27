function fit = native_fit_initializer(z, country, preceding, protocol)
%NATIVE_FIT_INITIALIZER Exact wave-1 forecast-script LSM and prior construction.
% preceding is empty for wave1; subsequent waves use previous static endpoint.
% This wrapper changes neither the authentic objective nor the filter code.
N = country.Population; Q0 = z(1,1); R0 = z(2,1);
if isempty(preceding)
    x0fcn = @(p) [N,N-Q0-R0-p(4),p(4),Q0,R0];
    start = country.InitialParameters;
else
    S0 = preceding.StateTrajectory(end,2);
    x0fcn = @(p) [N,S0,p(4),Q0,R0];
    start = preceding.Parameters;
end
y2fcn = @(x,p) x(:,4:5);
times = 1:size(z,2);
settings = optimset('Display','off','MaxFunEvals',protocol.OptimizerMaxEvaluations, ...
    'MaxIter',protocol.OptimizerMaxIterations,'TolX',country.Tolerance,'TolFun',country.Tolerance);
[parameters,objective,exitflag,optimizer] = fminsearch( ...
    @(p) sirCost_LSM(times,p,z',x0fcn,y2fcn,@modeleq),start,settings);
parameters = abs(parameters);
if any(~isfinite(parameters)) || any(parameters<=0)
    error('native:Initializer','The original fitter produced nonpositive/nonfinite parameters.');
end
rawInitial = [x0fcn(parameters),parameters]';
[initial,initialCorrection] = project_epidemic_state(rawInitial);
[actualTimes,rawTrajectory] = ode45(@(t,x) modeleq(t,x,parameters),times,initial);
if size(rawTrajectory,1) ~= numel(times) || actualTimes(end)~=times(end)
    error('native:IncompleteFit','The original LSM trajectory did not reach every training date.');
end
[trajectory,projection] = project_epidemic_state(rawTrajectory');
trajectory = trajectory';
[V,FIM,covariance] = fit_legacy_forecast_covariance(times,parameters,x0fcn,@modeleq,y2fcn,z');
Q = diag(var(trajectory,0,1));
Q = Q+diag(max(diag(Q)*1e-4,1e-6));
fit = struct('Parameters',parameters,'StateTrajectory',trajectory,'RawStateTrajectory',rawTrajectory, ...
    'ParameterCovariance',V,'ProcessCovariance',Q,'FIM',FIM,'CovarianceInfo',covariance, ...
    'X0Function',x0fcn,'ObservationFunction',y2fcn,'Objective',objective, ...
    'OptimizerExitFlag',exitflag,'OptimizerIterations',optimizer.iterations, ...
    'OptimizerEvaluations',optimizer.funcCount,'InitialProjection',initialCorrection, ...
    'TrajectoryProjection',projection,'RawMinimumSf',min(rawTrajectory(:,1)-sum(rawTrajectory(:,2:5),2)), ...
    'RawMinimumCompartment',min(rawTrajectory(:,2:5),[],'all'), ...
    'ObjectiveInitialSf',rawInitial(1)-sum(rawInitial(2:5)), ...
    'RawTrajectoryDescription','ODE trajectory after initial-state projection; the original objective uses its own unprojected initial state.');
% Retain optimization-budget flags and raw-LSM projection diagnostics.
% Successful filtering does not imply unconstrained LSM was physically valid.
end
