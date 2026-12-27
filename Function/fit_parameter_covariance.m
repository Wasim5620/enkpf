function [V, FIM, info] = fit_parameter_covariance(T, p, x0fcn, model, y2fcn, observations, method)
%FIT_PARAMETER_COVARIANCE Local covariance at the actual filter initializer.
% observations is time-by-output; p contains nonnegative fitted parameters.
% 'poisson': inverse expected information J' diag(1./lambda) J. A Poisson
% objective is never used as a residual variance estimate.
% 'least_squares': SSE/(number of observations-number of parameters) times
% the inverse unweighted information J'J, evaluated at the same p and x0fcn.
% Eigenvalue regularization is applied in scaled parameter coordinates;
% info records weak information directions so they are not hidden by pinv.

T = double(T(:));
p = double(p(:)');
observations = double(observations);
method = lower(char(method));
if numel(T) < 2 || any(~isfinite(T)) || any(diff(T) <= 0)
    error('fit_parameter_covariance:Time', 'T must contain at least two increasing finite times.');
end
if isempty(p) || any(~isfinite(p)) || any(p < 0)
    error('fit_parameter_covariance:Parameters', 'Fitted parameters must be finite and nonnegative.');
end
if size(observations, 1) ~= numel(T) || any(~isfinite(observations(:)))
    error('fit_parameter_covariance:Observations', 'observations must be finite and time-by-output.');
end
if ~ismember(method, {'poisson', 'least_squares'})
    error('fit_parameter_covariance:Method', 'method must be poisson or least_squares.');
end
if strcmp(method, 'poisson') && any(observations(:) < 0)
    error('fit_parameter_covariance:PoissonData', 'Poisson observations must be nonnegative.');
end

prediction = simulate_observations(p);
if ~isequal(size(prediction), size(observations))
    error('fit_parameter_covariance:Dimensions', 'Model output and observation dimensions differ.');
end
nParam = numel(p);
nObs = numel(observations);
parameterScale = max(abs(p), 1e-3);
steps = max(1e-3 .* parameterScale, 1e-6);
J = zeros(nObs, nParam);
for j = 1:nParam
    pPlus = p; pMinus = p;
    pPlus(j) = p(j) + steps(j);
    pMinus(j) = max(p(j) - steps(j), 0);
    yPlus = simulate_observations(pPlus);
    if pMinus(j) == p(j)
        yMinus = prediction; % One-sided derivative at a zero parameter.
    else
        yMinus = simulate_observations(pMinus);
    end
    derivative = (yPlus - yMinus) ./ (pPlus(j) - pMinus(j));
    J(:, j) = derivative(:);
end
if any(~isfinite(J(:)))
    error('fit_parameter_covariance:Jacobian', 'The model sensitivity matrix contains nonfinite values.');
end
residual = observations - prediction;
residualSSE = sum(residual(:).^2);
degreesOfFreedom = max(nObs - nParam, 1);
if strcmp(method, 'poisson')
    lambda = max(prediction(:), eps);
    weightedJ = J ./ sqrt(lambda);
    varianceScale = 1;
else
    weightedJ = J;
    varianceScale = residualSSE / degreesOfFreedom;
end
FIM = weightedJ' * weightedJ;
FIM = (FIM + FIM') / 2;
scaledJ = weightedJ .* parameterScale;
scaledInformation = scaledJ' * scaledJ;
scaledInformation = (scaledInformation + scaledInformation') / 2;
if any(~isfinite(scaledInformation(:)))
    error('fit_parameter_covariance:Information', 'The information matrix contains nonfinite values.');
end
[directions, eigenMatrix] = eig(scaledInformation);
eigenvalues = real(diag(eigenMatrix));
largestEigenvalue = max(eigenvalues);
if largestEigenvalue <= 0
    error('fit_parameter_covariance:NoInformation', 'The supplied data provide no local parameter information.');
end
eigenvalueFloor = max(1e-10 * largestEigenvalue, 1e-12);
regularizedEigenvalues = max(eigenvalues, eigenvalueFloor);
scaledCovariance = varianceScale .* ...
    (directions * diag(1 ./ regularizedEigenvalues) * directions');
V = (parameterScale(:) .* scaledCovariance) .* parameterScale;
V = real((V + V') / 2);
info.method = method;
info.parameterCenter = p;
info.parameterVariance = diag(V)';
info.nObservations = nObs;
info.nParameters = nParam;
info.degreesOfFreedom = degreesOfFreedom;
info.residualSSE = residualSSE;
info.varianceScale = varianceScale;
info.parameterScale = parameterScale;
info.finiteDifferenceStep = steps;
info.scaledInformationEigenvalues = eigenvalues;
info.eigenvalueFloor = eigenvalueFloor;
info.effectiveRank = sum(eigenvalues > eigenvalueFloor);
info.regularizedDirections = sum(eigenvalues < eigenvalueFloor);
if min(eigenvalues) <= 0
    info.scaledConditionNumber = Inf;
else
    info.scaledConditionNumber = largestEigenvalue / min(eigenvalues);
end
info.regularizedConditionNumber = max(regularizedEigenvalues) / min(regularizedEigenvalues);
if info.regularizedDirections > 0
    warning('fit_parameter_covariance:WeakInformation', ...
        '%s information has %d/%d weak directions; inspect covariance diagnostics before interpreting parameter uncertainty.', ...
        method, info.regularizedDirections, nParam);
end

    function y = simulate_observations(parameters)
        initial = x0fcn(parameters);
        initial = project_epidemic_state([initial(:); parameters(:)]);
        solverOptions = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'NonNegative', 1:5);
        [~, trajectory] = ode45(@(t, x) model(t, x, parameters), T, initial, solverOptions);
        y = double(y2fcn(trajectory, parameters));
        if any(~isfinite(y(:))) || any(y(:) < -1e-8)
            error('fit_parameter_covariance:Prediction', 'Predicted observations must be finite and nonnegative.');
        end
        y = max(y, 0);
    end
end
