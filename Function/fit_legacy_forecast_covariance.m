function [V, FIM, info] = fit_legacy_forecast_covariance(T, p, x0fcn, model, y2fcn, observations)
%FIT_LEGACY_FORECAST_COVARIANCE Original unweighted LSM forecast prior.
% Retains MiniFisher1's 0.1% central sensitivities, pinv(J'*J), covariance
% eigenvalue floor, and diagonal ridge used by the earlier forecast scripts.
% The scale is training-only SSE/(number of observations - parameters).
% No Poisson objective, log-parameter prior, or validation tuning is used.

p = double(p(:)');
observations = double(observations);
if numel(T) < 2 || size(observations, 1) ~= numel(T) || ...
        any(~isfinite(observations(:))) || any(observations(:) < 0)
    error('fit_legacy_forecast_covariance:Data', ...
        'Provide finite, nonnegative training observations, one row per training date.');
end
if any(~isfinite(p)) || any(p <= 0)
    error('fit_legacy_forecast_covariance:Parameters', ...
        'MiniFisher1 requires strictly positive fitted parameters for relative sensitivities.');
end
residualSSE = sirCost_LSM(T, p, observations, x0fcn, y2fcn, model);
FIM = MiniFisher1(T, p, x0fcn, model, y2fcn);
FIM = (FIM + FIM') / 2;
if ~isfinite(residualSSE) || residualSSE < 0 || any(~isfinite(FIM(:)))
    error('fit_legacy_forecast_covariance:Nonfinite', ...
        'The training SSE and sensitivity information must be finite.');
end
nObservations = numel(observations);
nParameters = numel(p);
degreesOfFreedom = max(nObservations - nParameters, 1);
varianceScale = residualSSE / degreesOfFreedom;
inverseFIM = pinv(FIM);
inverseFIM = (inverseFIM + inverseFIM') / 2;
V = varianceScale * inverseFIM;
V = (V + V') / 2;
[directions, values] = eig(V);
values = real(diag(values));
flooredDirections = sum(values < 1e-8);
values = max(values, 1e-8);
V = real(directions * diag(values) * directions');
V = (V + V') / 2;
ridge = max(diag(V) * 1e-4, 1e-6);
V = V + diag(ridge);

% Report the original construction rather than concealing weak information.
informationScale = sqrt(max(diag(FIM), realmin));
scaledInformation = FIM ./ (informationScale * informationScale');
info.method = 'unweighted_LSM_MiniFisher1_pinv';
info.nObservations = nObservations;
info.nParameters = nParameters;
info.degreesOfFreedom = degreesOfFreedom;
info.residualSSE = residualSSE;
info.varianceScale = varianceScale;
info.effectiveRank = rank(FIM);
info.regularizedDirections = flooredDirections;
info.scaledConditionNumber = cond(scaledInformation);
info.regularizedConditionNumber = cond(V);
info.covarianceEigenvalueFloor = 1e-8;
info.diagonalRidge = ridge;
end
