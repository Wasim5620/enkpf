function scores = amm_score_forecast(observed, latent, weights, predictive, predictiveWeights, trainingScales, horizons)
%AMM_SCORE_FORECAST Score weighted forecasts without omitting missing values.
% scores = amm_score_forecast(observed, latent, weights, predictive,
%     predictiveWeights, trainingScales, horizons)
%
% INPUTS
%   observed           2-by-H observations, ordered Q then R.
%   latent             2-by-H-by-N latent forecast ensemble.
%   weights            N finite, nonnegative weights with positive sum.
%   predictive         2-by-H-by-M measurement-inclusive forecast ensemble.
%   predictiveWeights  M finite, nonnegative weights with positive sum.
%   trainingScales     Two strictly positive, finite training-only scales.
%   horizons           Positive integer forecast lengths. Only lengths <= H
%                      are reported; requested order and repeats are retained.
%
% Point errors use the weighted LATENT ensemble mean. CRPS and WIS use the
% weighted PREDICTIVE distribution. Coverage is a fraction, not a percent.
% Each horizon averages scores over days 1:h, separately for Q and R.
%
% Quantiles use the inverse weighted empirical CDF: the first sorted value
% whose cumulative normalized weight reaches p. There is no interpolation;
% an eight-epsilon CDF comparison tolerance resolves normalization roundoff
% exactly at a requested probability boundary.
% WIS uses the median and central 50%, 80%, 95% intervals, with denominator
% 3.5 and numerator 0.5*abs(y-median)+sum((alpha/2)*intervalScore_alpha).
% R2 is NaN when the observed horizon has exactly zero variance, including a
% one-day horizon. All supplied values must otherwise be finite; no NaNs or
% failed ensemble members are silently omitted.

    narginchk(7, 7);
    validate_finite_numeric(observed, 'observed');
    validate_finite_numeric(latent, 'latent');
    validate_finite_numeric(predictive, 'predictive');

    if ~ismatrix(observed) || size(observed, 1) ~= 2
        error('amm:forecastscore:Shape', 'observed must be a 2-by-H matrix.');
    end
    H = size(observed, 2);
    if ndims(latent) > 3 || size(latent, 1) ~= 2 || size(latent, 2) ~= H
        error('amm:forecastscore:Shape', 'latent must have shape 2-by-H-by-N.');
    end
    if ndims(predictive) > 3 || size(predictive, 1) ~= 2 || size(predictive, 2) ~= H
        error('amm:forecastscore:Shape', 'predictive must have shape 2-by-H-by-M.');
    end
    N = size(latent, 3);
    M = size(predictive, 3);
    w = normalize_weights(weights, N, 'weights');
    wp = normalize_weights(predictiveWeights, M, 'predictiveWeights');

    validate_finite_numeric(trainingScales, 'trainingScales');
    if ~isvector(trainingScales) || numel(trainingScales) ~= 2 || any(trainingScales(:) <= 0)
        error('amm:forecastscore:Scales', 'trainingScales must contain two strictly positive values.');
    end
    validate_finite_numeric(horizons, 'horizons');
    if ~isvector(horizons) || any(horizons(:) < 1) || any(horizons(:) ~= floor(horizons(:)))
        error('amm:forecastscore:Horizons', 'horizons must be a vector of positive integers.');
    end

    observed = double(observed);
    latent = double(latent);
    predictive = double(predictive);
    trainingScales = double(trainingScales(:));
    available = double(horizons(:));
    available = available(available <= H);

    names = {'Horizon', 'Outcome', 'RMSE', 'MAE', 'R2', 'NRMSE', ...
        'CRPS', 'WIS', 'LatentCoverage95', 'LatentWidth95', ...
        'PredictiveCoverage95', 'PredictiveWidth95'};
    types = repmat({'double'}, 1, numel(names));
    types{2} = 'string';
    scores = table('Size', [2*numel(available), numel(names)], ...
        'VariableTypes', types, 'VariableNames', names);
    if isempty(available)
        return;
    end

    maxHorizon = max(available);
    latentMean = sum(latent(:, 1:maxHorizon, :) .* reshape(w, 1, 1, N), 3);
    latentLower = zeros(2, maxHorizon);
    latentUpper = zeros(2, maxHorizon);
    predictiveLower = zeros(2, maxHorizon);
    predictiveUpper = zeros(2, maxHorizon);
    dailyCRPS = zeros(2, maxHorizon);
    dailyWIS = zeros(2, maxHorizon);
    probabilities = [0.025, 0.10, 0.25, 0.50, 0.75, 0.90, 0.975];
    alphas = [0.50, 0.20, 0.05];
    lowerIndices = [3, 2, 1];
    upperIndices = [5, 6, 7];

    for outcome = 1:2
        for day = 1:maxHorizon
            y = observed(outcome, day);
            latentValues = reshape(latent(outcome, day, :), [], 1);
            predictiveValues = reshape(predictive(outcome, day, :), [], 1);
            latentQuantiles = weighted_quantiles(latentValues, w, [0.025, 0.975]);
            [predictiveQuantiles, sortedValues, sortedWeights] = ...
                weighted_quantiles(predictiveValues, wp, probabilities);
            latentLower(outcome, day) = latentQuantiles(1);
            latentUpper(outcome, day) = latentQuantiles(2);
            predictiveLower(outcome, day) = predictiveQuantiles(1);
            predictiveUpper(outcome, day) = predictiveQuantiles(7);

            % The gap formula equals 0.5*sum_i,j w_i*w_j*abs(x_i-x_j).
            % It avoids an M-by-M distance matrix and cancellation of large
            % common offsets in a sorted-value covariance formula.
            cumulative = min(max(cumsum(sortedWeights), 0), 1);
            halfPairDistance = sum(diff(sortedValues) .* ...
                cumulative(1:end-1) .* (1-cumulative(1:end-1)));
            absoluteError = sum(sortedWeights .* abs(sortedValues-y));
            crps = absoluteError-halfPairDistance;
            tolerance = 64*eps(max([1, absoluteError, halfPairDistance]));
            if crps < -tolerance
                error('amm:forecastscore:Numerics', 'A negative CRPS exceeded rounding tolerance.');
            end
            dailyCRPS(outcome, day) = max(crps, 0);

            numerator = 0.5*abs(y-predictiveQuantiles(4));
            for interval = 1:3
                alpha = alphas(interval);
                lower = predictiveQuantiles(lowerIndices(interval));
                upper = predictiveQuantiles(upperIndices(interval));
                % Equivalent to alpha/2 times the usual interval score.
                numerator = numerator + (alpha/2)*(upper-lower) + ...
                    max(lower-y, 0) + max(y-upper, 0);
            end
            dailyWIS(outcome, day) = numerator/3.5;
        end
    end

    outcomes = ["Q", "R"];
    for ih = 1:numel(available)
        horizon = available(ih);
        for outcome = 1:2
            row = 2*(ih-1)+outcome;
            truth = observed(outcome, 1:horizon);
            residual = truth-latentMean(outcome, 1:horizon);
            rmse = norm(residual)/sqrt(horizon);
            observedNorm = norm(truth-mean(truth));
            if observedNorm == 0
                r2 = NaN;
            else
                r2 = 1-(norm(residual)/observedNorm)^2;
            end
            values = [rmse, mean(abs(residual)), r2, rmse/trainingScales(outcome), ...
                mean(dailyCRPS(outcome, 1:horizon)), mean(dailyWIS(outcome, 1:horizon)), ...
                mean(truth >= latentLower(outcome, 1:horizon) & truth <= latentUpper(outcome, 1:horizon)), ...
                mean(latentUpper(outcome, 1:horizon)-latentLower(outcome, 1:horizon)), ...
                mean(truth >= predictiveLower(outcome, 1:horizon) & truth <= predictiveUpper(outcome, 1:horizon)), ...
                mean(predictiveUpper(outcome, 1:horizon)-predictiveLower(outcome, 1:horizon))];
            checked = values;
            if observedNorm == 0
                checked(3) = 0; % This is the one explicitly undefined metric.
            end
            if any(~isfinite(checked))
                error('amm:forecastscore:Numerics', 'Finite inputs produced a nonfinite score.');
            end
            scores.Horizon(row) = horizon;
            scores.Outcome(row) = outcomes(outcome);
            scores{row, 3:end} = values;
        end
    end
end


function validate_finite_numeric(values, name)
    if ~isnumeric(values) || ~isreal(values) || isempty(values)
        error('amm:forecastscore:Type', '%s must be a nonempty real numeric array.', name);
    end
    if any(~isfinite(values(:)))
        error('amm:forecastscore:NonFinite', '%s contains a nonfinite value.', name);
    end
end


function normalized = normalize_weights(values, expectedLength, name)
    validate_finite_numeric(values, name);
    if ~isvector(values) || numel(values) ~= expectedLength || any(values(:) < 0)
        error('amm:forecastscore:Weights', '%s must contain one nonnegative weight per member.', name);
    end
    values = double(values(:));
    largest = max(values);
    if largest <= 0
        error('amm:forecastscore:Weights', '%s must have positive total mass.', name);
    end
    % Scale before summing so large but finite unnormalized weights work.
    scaled = values/largest;
    normalized = scaled/sum(scaled);
end


function [quantiles, sortedValues, sortedWeights] = weighted_quantiles(values, weights, probabilities)
    [sortedValues, order] = sort(values(:));
    sortedWeights = weights(order);
    cumulative = cumsum(sortedWeights);
    cumulative(end) = 1;
    quantiles = zeros(size(probabilities));
    for i = 1:numel(probabilities)
        probability = probabilities(i);
        boundaryTolerance = 8*eps(max(1, probability));
        index = find(cumulative >= probability-boundaryTolerance, 1, 'first');
        quantiles(i) = sortedValues(index);
    end
end
