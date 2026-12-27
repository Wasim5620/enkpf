function exports = native_forecast_exports(result, c, fit, protocol)
%NATIVE_FORECAST_EXPORTS Long tables for the original MATLAB filter pair.
% No I/O and no random draws. Q/R refer to augmented coordinates 4/5.
% EnKF and EnKPF intervals and scores describe equally weighted LATENT
% ensembles. They contain no future measurement noise and are not predictive
% observation intervals. Percentiles use MATLAB prctile interpolation.
% Coverage is reported in percentage points (0--100); width is in counts.
% ResidualAIC is only n*log(SSE/n)+2*4, a residual heuristic. It is not
% model-selection validation, including when reported over held-out days.
% A perfect residual fit has ResidualAIC=-Inf by this formula. A constant
% target has undefined R2, explicitly flagged in R2UndefinedConstantTarget.

    narginchk(4, 4);
    validate_inputs(result, c, fit, protocol);
    nTrain = double(c.TrainDays);
    nTest = double(c.TestDays);
    nDays = nTrain+nTest;
    nMembers = double(c.EnsembleSize);
    observed = double(c.Observations);
    dates = c.Dates(:);
    methods = ["EnKF", "EnKPF", "StaticLSM", "Persistence"];
    outcomes = ["Q", "R"];
    periods = [repmat("Train", nTrain, 1); repmat("Test", nTest, 1)];
    predictionParts = cell(8, 1);
    metricParts = cell(8, 1);
    diagnosticParts = cell(2, 1);
    parameterParts = cell(3, 1);
    scale = max(sqrt(mean(observed(:, 1:nTrain).^2, 2)), 1);
    finite_numeric(scale, 'training RMS scales');

    % Always report the full remainder, even if its length is also a fixed
    % horizon: HorizonLabel distinguishes those two reporting questions.
    fixedHorizons = double(protocol.ScoreHorizons(:)');
    fixedHorizons = fixedHorizons(fixedHorizons <= nTest);
    testHorizons = [fixedHorizons, nTest];
    testLabels = [string(fixedHorizons)+"-day", "Full remainder"];
    for im = 1:numel(methods)
        method = methods(im);
        ensemble = [];
        if im <= 2
            item = result.(char(method));
            trainingEnsemble = permute(item.history(4:5, :, :), [1, 3, 2]);
            ensemble = cat(2, trainingEnsemble, item.forecast_ensemble);
            center = [item.observation_mean, item.forecast_mean];
            low = prctile(ensemble, 2.5, 3);
            high = prctile(ensemble, 97.5, 3);
            memberMin = min(ensemble, [], 3);
            memberMax = max(ensemble, [], 3);
            diagnosticParts{im} = diagnostic_table(item, method, c, protocol);
            parameterParts{im} = parameter_table(item.history, method, c, protocol);
        elseif method == "StaticLSM"
            center = [fit.StateTrajectory(:, 4:5)', fit.StaticForecast];
            low = nan(2, nDays);
            high = low;
            memberMin = low;
            memberMax = low;
            parameterParts{3} = static_parameter_table(fit.Parameters, c, protocol);
        else
            center = [nan(2, nTrain), repmat(observed(:, nTrain), 1, nTest)];
            low = nan(2, nDays);
            high = low;
            memberMin = low;
            memberMax = low;
        end

        for io = 1:2
            k = 2*(im-1)+io;
            p = run_metadata(c, nDays);
            p.Method = repmat(method, nDays, 1);
            p.Outcome = repmat(outcomes(io), nDays, 1);
            p.Date = dates;
            p.ElapsedDay = (0:nDays-1)';
            p.TrainDays = repmat(nTrain, nDays, 1);
            p.TestDays = repmat(nTest, nDays, 1);
            p.Period = periods;
            p.Observed = observed(io, :)';
            p.Mean = center(io, :)';
            p.Low95 = low(io, :)';
            p.High95 = high(io, :)';
            p.MemberMin = memberMin(io, :)';
            p.MemberMax = memberMax(io, :)';
            p = add_protocol_metadata(p, c, protocol);
            predictionParts{k} = p;

            includeTrain = method ~= "Persistence";
            rowCount = numel(testHorizons)+double(includeTrain);
            m = run_metadata(c, rowCount);
            m.Method = repmat(method, rowCount, 1);
            m.Outcome = repmat(outcomes(io), rowCount, 1);
            m.TrainDays = repmat(nTrain, rowCount, 1);
            m.TestDays = repmat(nTest, rowCount, 1);
            m.Period = repmat("Test", rowCount, 1);
            m.Horizon = [repmat(nTrain, double(includeTrain), 1); testHorizons(:)];
            m.HorizonLabel = [repmat("Training fit", double(includeTrain), 1); testLabels(:)];
            scoreNames = {'RMSE', 'MAE', 'R2', 'NRMSE', ...
                'LatentCoverage95', 'LatentWidth95', 'ResidualAIC', ...
                'LatentCRPS', 'LatentWIS'};
            for j = 1:numel(scoreNames)
                m.(scoreNames{j}) = nan(rowCount, 1);
            end
            m.R2UndefinedConstantTarget = false(rowCount, 1);
            m.UncertaintyAvailable = repmat(im <= 2, rowCount, 1);
            m.ResidualAICInterpretation = repmat( ...
                "Residual heuristic with k=4; not model-selection validation", rowCount, 1);
            if im <= 2
                scoreDistribution = "Equal-weight latent ensemble; no measurement noise";
            else
                scoreDistribution = "Unavailable for point baseline";
            end
            m.LatentScoreDistribution = repmat(scoreDistribution, rowCount, 1);
            for row = 1:rowCount
                if includeTrain && row == 1
                    indices = 1:nTrain;
                    m.Period(row) = "Train";
                else
                    indices = nTrain+(1:m.Horizon(row));
                end
                if isempty(ensemble)
                    members = [];
                else
                    members = reshape(ensemble(io, indices, :), numel(indices), nMembers);
                end
                [values, isConstant] = score_segment(observed(io, indices), ...
                    center(io, indices), members, scale(io));
                m{row, scoreNames} = values;
                m.R2UndefinedConstantTarget(row) = isConstant;
            end
            m = add_protocol_metadata(m, c, protocol);
            metricParts{k} = m;
        end
    end
    exports.predictions = vertcat(predictionParts{:});
    exports.metrics = vertcat(metricParts{:});
    exports.diagnostics = vertcat(diagnosticParts{:});
    exports.parameters = vertcat(parameterParts{:});
end

function validate_inputs(result, c, fit, protocol)
    validateattributes(c.TrainDays, {'numeric'}, {'scalar', 'integer', '>=', 2, 'finite'});
    validateattributes(c.TestDays, {'numeric'}, {'scalar', 'integer', 'positive', 'finite'});
    validateattributes(c.EnsembleSize, {'numeric'}, {'scalar', 'integer', '>=', 2, 'finite'});
    validateattributes(c.Seed, {'numeric'}, {'scalar', 'integer', 'nonnegative', 'finite'});
    nTrain = double(c.TrainDays);
    nTest = double(c.TestDays);
    nMembers = double(c.EnsembleSize);
    finite_numeric(c.Observations, 'c.Observations');
    if ~isequal(size(c.Observations), [2, nTrain+nTest]) || any(c.Observations(:) < 0)
        error('native:exports:Observations', 'Observations must be nonnegative 2-by-(TrainDays+TestDays).');
    end
    if ~isdatetime(c.Dates) || ~isvector(c.Dates) || numel(c.Dates) ~= nTrain+nTest || any(isnat(c.Dates(:)))
        error('native:exports:Dates', 'Dates must contain one valid datetime per observation day.');
    end
    if any(diff(c.Dates(:)) ~= days(1))
        error('native:exports:Dates', 'Observation dates must be consecutive daily dates.');
    end
    if ~isfield(protocol, 'ProtocolID') || ~isscalar(string(protocol.ProtocolID)) || strlength(string(protocol.ProtocolID)) == 0
        error('native:exports:Protocol', 'A scalar nonempty protocol.ProtocolID is required.');
    end
    for name = ["RunID", "Country", "Wave", "Experiment", "OriginType"]
        if ~isfield(c, char(name)) || ~isscalar(string(c.(char(name)))) || ismissing(string(c.(char(name))))
            error('native:exports:Metadata', 'Case metadata %s must be a scalar value.', name);
        end
    end
    finite_numeric(fit.Parameters, 'fit.Parameters');
    finite_numeric(fit.StateTrajectory, 'fit.StateTrajectory');
    finite_numeric(fit.StaticForecast, 'fit.StaticForecast');
    if numel(fit.Parameters) ~= 4 || ~isequal(size(fit.StateTrajectory), [nTrain, 9]) || ...
            ~isequal(size(fit.StaticForecast), [2, nTest])
        error('native:exports:StaticShape', 'Static fit requires four parameters, TrainDays-by-9 states and a 2-by-TestDays forecast.');
    end
    if result.EnsembleSize ~= nMembers || result.Seed ~= c.Seed
        error('native:exports:RunMetadata', 'Result seed or ensemble size differs from case metadata.');
    end
    for method = ["EnKF", "EnKPF"]
        item = result.(char(method));
        finite_numeric(item.history, method+".history");
        finite_numeric(item.observation_mean, method+".observation_mean");
        finite_numeric(item.forecast_ensemble, method+".forecast_ensemble");
        finite_numeric(item.forecast_mean, method+".forecast_mean");
        if ~isequal(size(item.history), [9, nMembers, nTrain]) || ...
                ~isequal(size(item.observation_mean), [2, nTrain]) || ...
                size(item.forecast_ensemble, 1) ~= 2 || size(item.forecast_ensemble, 2) ~= nTest || ...
                size(item.forecast_ensemble, 3) ~= nMembers || ndims(item.forecast_ensemble) > 3 || ...
                ~isequal(size(item.forecast_mean), [2, nTest])
            error('native:exports:FilterShape', 'The %s history or forecast shape differs from the case.', method);
        end
    end
end

function t = run_metadata(c, n)
    t = table(repmat(string(c.RunID), n, 1), repmat(string(c.Country), n, 1), ...
        repmat(string(c.Wave), n, 1), repmat(string(c.Experiment), n, 1), ...
        repmat(string(c.OriginType), n, 1), repmat(double(c.Seed), n, 1), ...
        'VariableNames', {'RunID', 'Country', 'Wave', 'Experiment', 'OriginType', 'Seed'});
end

function t = add_protocol_metadata(t, c, protocol)
    t.EnsembleSize = repmat(double(c.EnsembleSize), height(t), 1);
    t.ProtocolID = repmat(string(protocol.ProtocolID), height(t), 1);
end

function t = diagnostic_table(item, method, c, protocol)
    n = double(c.TrainDays);
    d = item.diagnostics;
    t = run_metadata(c, n);
    t.Method = repmat(method, n, 1);
    t.Day = (0:n-1)';
    t.Date = reshape(c.Dates(1:n), [], 1);
    if method == "EnKPF"
        t.ESS = diagnostic_values(d, 'ESS', n);
        t.NormalizedESS = t.ESS/double(c.EnsembleSize);
        t.UniqueParents = diagnostic_values(d, 'unique_parents', n);
        t.UniformWeightFallback = logical(diagnostic_values(d, 'weight_underflow_uniform_fallback', n));
    else
        t.ESS = nan(n, 1);
        t.NormalizedESS = nan(n, 1);
        t.UniqueParents = repmat(double(c.EnsembleSize), n, 1);
        t.UniformWeightFallback = false(n, 1);
    end
    t.PredictionCorrections = diagnostic_values(d, 'prediction_corrected_members', n);
    t.AnalysisCorrections = diagnostic_values(d, 'analysis_corrected_members', n);
    t.ResamplingCorrections = diagnostic_values(d, 'resampling_corrected_members', n);
    t.MinimumSf = diagnostic_values(d, 'minimum_Sf', n);
    t.TrainDays = repmat(n, n, 1);
    t.TestDays = repmat(double(c.TestDays), n, 1);
    t = add_protocol_metadata(t, c, protocol);
end

function values = diagnostic_values(d, name, n)
    values = d.(name);
    if (~isnumeric(values) && ~islogical(values)) || ~isreal(values) || ...
            ~isvector(values) || numel(values) ~= n || any(~isfinite(values(:)))
        error('native:exports:Diagnostics', 'Diagnostic %s must contain one finite value per training day.', name);
    end
    values = double(values(:));
end

function t = parameter_table(history, method, c, protocol)
    n = double(c.TrainDays);
    names = ["beta", "beta_f", "mu_f", "I0"];
    parts = cell(4, 1);
    for parameter = 1:4
        values = reshape(history(5+parameter, :, :), double(c.EnsembleSize), n)';
        t = parameter_metadata(method, names(parameter), c, protocol);
        t.Mean = mean(values, 2);
        t.SD = std(values, 0, 2);
        t.Low95 = prctile(values, 2.5, 2);
        t.High95 = prctile(values, 97.5, 2);
        parts{parameter} = t;
    end
    t = vertcat(parts{:});
end

function t = static_parameter_table(parameters, c, protocol)
    names = ["beta", "beta_f", "mu_f", "I0"];
    parts = cell(4, 1);
    for parameter = 1:4
        t = parameter_metadata("StaticLSM", names(parameter), c, protocol);
        t.Mean = repmat(double(parameters(parameter)), height(t), 1);
        t.SD = nan(height(t), 1);
        t.Low95 = nan(height(t), 1);
        t.High95 = nan(height(t), 1);
        parts{parameter} = t;
    end
    t = vertcat(parts{:});
end

function t = parameter_metadata(method, parameter, c, protocol)
    n = double(c.TrainDays);
    t = run_metadata(c, n);
    t.Method = repmat(method, n, 1);
    t.Day = (0:n-1)';
    t.Date = reshape(c.Dates(1:n), [], 1);
    t.Parameter = repmat(parameter, n, 1);
    t.TrainDays = repmat(n, n, 1);
    t.TestDays = repmat(double(c.TestDays), n, 1);
    t = add_protocol_metadata(t, c, protocol);
end

function [scores, isConstant] = score_segment(truth, center, members, scale)
    truth = truth(:);
    center = center(:);
    finite_numeric(truth, 'segment truth');
    finite_numeric(center, 'segment center');
    residual = truth-center;
    n = numel(truth);
    sse = sum(residual.^2);
    rmse = sqrt(sse/n);
    mae = mean(abs(residual));
    centeredTruthNorm = norm(truth-mean(truth));
    isConstant = all(truth == truth(1));
    if isConstant
        r2 = NaN;
    else
        r2 = 1-(norm(residual)/centeredTruthNorm)^2;
    end
    residualAIC = n*log(sse/n)+2*4;
    if isempty(members)
        coverage = NaN;
        width = NaN;
        crps = NaN;
        wis = NaN;
    else
        finite_numeric(members, 'latent score ensemble');
        if size(members, 1) ~= n
            error('native:exports:ScoreShape', 'Each ensemble row must correspond to one segment day.');
        end
        q = prctile(members, [2.5, 10, 25, 50, 75, 90, 97.5], 2);
        coverage = 100*mean(truth >= q(:, 1) & truth <= q(:, 7));
        width = mean(q(:, 7)-q(:, 1));
        sorted = sort(members, 2);
        N = size(sorted, 2);
        cumulative = (1:N-1)/N;
        halfPairDistance = sum(diff(sorted, 1, 2).* ...
            (cumulative.*(1-cumulative)), 2);
        absoluteError = mean(abs(sorted-truth), 2);
        dailyCRPS = absoluteError-halfPairDistance;
        tolerance = 64*eps(max([ones(n, 1), absoluteError, halfPairDistance], [], 2));
        if any(dailyCRPS < -tolerance)
            error('native:exports:Numerics', 'A negative latent CRPS exceeded rounding tolerance.');
        end
        crps = mean(max(dailyCRPS, 0));
        numerator = 0.5*abs(truth-q(:, 4));
        alpha = [0.50, 0.20, 0.05];
        lower = [3, 2, 1];
        upper = [5, 6, 7];
        for interval = 1:3
            lo = q(:, lower(interval));
            hi = q(:, upper(interval));
            numerator = numerator+(alpha(interval)/2)*(hi-lo)+ ...
                max(lo-truth, 0)+max(truth-hi, 0);
        end
        wis = mean(numerator/3.5);
    end
    scores = [rmse, mae, r2, rmse/scale, coverage, width, residualAIC, crps, wis];
    % Only explicitly undefined quantities may be nonfinite. No failed day
    % or failed ensemble member is omitted from a mean or a score.
    checked = scores;
    if isConstant, checked(3) = 0; end
    if sse == 0, checked(7) = 0; end
    if isempty(members), checked([5, 6, 8, 9]) = 0; end
    if any(~isfinite(checked))
        error('native:exports:Numerics', 'Finite score inputs produced a nonfinite metric.');
    end
end

function finite_numeric(value, name)
    if ~isnumeric(value) || ~isreal(value) || isempty(value) || any(~isfinite(value(:)))
        error('native:exports:NonFinite', '%s must be a nonempty real finite numeric array.', name);
    end
end
