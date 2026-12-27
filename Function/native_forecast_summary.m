function summary = native_forecast_summary(outputDir)
%NATIVE_FORECAST_SUMMARY Summarize saved native MATLAB results without refits.
% Supply a mode directory, or its results parent. Each mode is summarized
% separately from Run_Manifest.csv and Forecast_Metrics.csv. The reproduction
% figure additionally reads Forecast_Predictions.csv; no MAT checkpoints,
% model functions, native scripts, or simulations are invoked.
%
% Q/R are averaged within a condition/seed/method/horizon. Seeds are then
% averaged within each condition, followed by equally weighted conditions.
% Failed, not-run, and missing-metric cases remain in the counts. No seed is
% chosen by its score. Undefined R2 and unavailable baseline uncertainty stay
% NaN; finite counts accompany summaries. Raw error means retain count units
% and depend on country scale; MeanNRMSE is the normalized comparison.
%
% Method SeedSD is the sample SD of equally weighted condition means for
% each shared seed. A seed must succeed in every condition to enter that SD.
% Distinct original country seeds in script_reproduction are not treated as
% a common replicate. Single-seed SD is undefined (NaN).

    narginchk(1, 1);
    outputDir = char(outputDir);
    if ~isfolder(outputDir)
        error('native:summary:Directory', 'Output directory does not exist: %s', outputDir);
    end
    [pathOK, pathAttributes] = fileattrib(outputDir);
    if pathOK, outputDir = pathAttributes.Name; end
    outputDir = fileparts(fullfile(outputDir, 'native_summary_path_anchor'));
    if isfile(fullfile(outputDir, 'Run_Manifest.csv'))
        folders = {outputDir};
    else
        candidates = dir(outputDir);
        folders = {};
        for i = 1:numel(candidates)
            if candidates(i).isdir && ~ismember(candidates(i).name, {'.', '..'})
                candidate = fullfile(outputDir, candidates(i).name);
                if isfile(fullfile(candidate, 'Run_Manifest.csv'))
                    folders{end+1} = candidate; %#ok<AGROW>
                end
            end
        end
    end
    if isempty(folders)
        error('native:summary:Manifest', 'No Run_Manifest.csv found in %s or its immediate child directories.', outputDir);
    end
    summaryParts = cell(1,numel(folders));
    for i = 1:numel(folders)
        summaryParts{i} = summarize_mode(folders{i});
    end
    summary = [summaryParts{:}];
end

function out = summarize_mode(folder)
    [~, mode] = fileparts(folder);
    manifest = readtable(fullfile(folder, 'Run_Manifest.csv'), 'TextType', 'string');
    declaredProtocol = jsondecode(fileread(fullfile(folder,'Protocol.json')));
    declaredHorizons = double(declaredProtocol.ScoreHorizons(:)');
    required = {'RunID', 'Country', 'Wave', 'Experiment', 'OriginType', 'Seed', ...
        'EnsembleSize', 'TrainDays', 'TestDays', 'Status', 'ProtocolID', 'ImplementationHash'};
    require_columns(manifest, required, 'Run_Manifest.csv');
    manifest = normalize_text(manifest, {'RunID', 'Country', 'Wave', 'Experiment', ...
        'OriginType', 'Status', 'ProtocolID', 'ImplementationHash'});
    if height(manifest) == 0 || numel(unique(manifest.RunID)) ~= height(manifest)
        error('native:summary:Manifest', 'Manifest must contain nonempty, unique RunIDs.');
    end
    if any(~ismember(manifest.Status, ["success", "failed", "not_run"]))
        error('native:summary:Manifest', 'Unknown run status in manifest.');
    end
    validateattributes(manifest.Seed, {'numeric'}, {'finite', 'integer', 'nonnegative'});
    validateattributes(manifest.TrainDays, {'numeric'}, {'finite', 'integer', '>=', 2});
    validateattributes(manifest.TestDays, {'numeric'}, {'finite', 'integer', 'positive'});
    metricPath = fullfile(folder, 'Forecast_Metrics.csv');
    metricHashVerified = false;
    if isfile(metricPath)
        metrics = readtable(metricPath, 'TextType', 'string');
        require_columns(metrics, {'RunID', 'Method', 'Outcome', 'Period', 'Horizon', ...
            'HorizonLabel', 'RMSE', 'MAE', 'R2', 'NRMSE', 'LatentCoverage95', ...
            'LatentWidth95', 'ResidualAIC', 'LatentCRPS', 'LatentWIS', ...
            'R2UndefinedConstantTarget', 'ProtocolID'}, 'Forecast_Metrics.csv');
        metrics = normalize_text(metrics, {'RunID', 'Method', 'Outcome', 'Period', ...
            'HorizonLabel', 'ProtocolID'});
        [found, location] = ismember(metrics.RunID, manifest.RunID);
        if any(~found) || any(manifest.Status(location) ~= "success")
            error('native:summary:StaleMetrics', 'Metrics contain runs absent from the current successful manifest.');
        end
        if any(metrics.ProtocolID ~= manifest.ProtocolID(location))
            error('native:summary:Protocol', 'Metrics and manifest protocol identifiers disagree.');
        end
        if ismember('ImplementationHash', metrics.Properties.VariableNames)
            if any(string(metrics.ImplementationHash) ~= manifest.ImplementationHash(location))
                error('native:summary:Implementation', 'Metrics and manifest implementation hashes disagree.');
            end
            metricHashVerified = true;
        end
    else
        metrics = table();
    end

    perSeed = build_seed_scores(manifest, metrics, string(mode), declaredHorizons);
    condition = aggregate_conditions(perSeed);
    method = aggregate_methods(condition, perSeed);
    perSeed = score_annotations(perSeed, metricHashVerified);
    condition = score_annotations(condition, metricHashVerified);
    method = score_annotations(method, metricHashVerified);
    writetable(perSeed, fullfile(folder, 'Per_Condition_Seed_QR_Scores.csv'));
    writetable(condition, fullfile(folder, 'Condition_Seed_Summary.csv'));
    writetable(method, fullfile(folder, 'Method_Summary.csv'));
    workbook = fullfile(folder, 'Native_Forecast_Summary.xlsx');
    writetable(perSeed, workbook, 'Sheet', 'Condition_Seed_QR', 'WriteMode', 'overwritesheet');
    writetable(condition, workbook, 'Sheet', 'Condition_Summary', 'WriteMode', 'overwritesheet');
    writetable(method, workbook, 'Sheet', 'Method_Summary', 'WriteMode', 'overwritesheet');
    if strcmp(mode, 'script_reproduction')
        figureStatus = reproduction_figure(folder, manifest);
    else
        figureStatus = "Not applicable: combined panel is script_reproduction only";
    end
    out = struct('Mode', string(mode), 'OutputDir', string(folder), ...
        'PerConditionSeed', perSeed, 'ConditionSummary', condition, ...
        'MethodSummary', method, 'FigureStatus', figureStatus);
    fprintf('%s summaries: %d/%d manifest runs successful; %s.\n', mode, ...
        sum(manifest.Status == "success"), height(manifest), figureStatus);
end

function t = build_seed_scores(manifest, metrics, mode, declaredHorizons)
    methods = ["EnKF", "EnKPF", "StaticLSM", "Persistence"];
    names = score_names();
    rows = cell(0, 1);
    for run = 1:height(manifest)
        source = manifest(run, :);
        h = declaredHorizons;
        h = h(h <= source.TestDays);
        testHorizons = [h, source.TestDays];
        testLabels = [string(h)+"-day", "Full remainder"];
        for method = methods
            train = method ~= "Persistence";
            horizons = [repmat(source.TrainDays, 1, double(train)), testHorizons];
            labels = [repmat("Training fit", 1, double(train)), testLabels];
            periods = [repmat("Train", 1, double(train)), repmat("Test", 1, numel(testHorizons))];
            for segment = 1:numel(horizons)
                row = source(:, {'RunID', 'Country', 'Wave', 'Experiment', 'OriginType', ...
                    'Seed', 'EnsembleSize', 'TrainDays', 'TestDays', 'ProtocolID', 'ImplementationHash'});
                row.Mode = mode;
                row.Method = method;
                row.Period = periods(segment);
                row.Horizon = horizons(segment);
                row.HorizonLabel = labels(segment);
                row.ManifestStatus = source.Status;
                row.Status = source.Status;
                row.NExpected = 1;
                row.NSuccessful = 0;
                row.NOutcomeRows = 0;
                row.NOutcomesR2Defined = 0;
                row.R2UndefinedConstantTarget = false;
                for k = 1:numel(names)
                    row.(char("Mean"+names(k))) = NaN;
                end
                if source.Status == "success"
                    if isempty(metrics)
                        match = table();
                    else
                        match = metrics(metrics.RunID == source.RunID & metrics.Method == method & ...
                            metrics.Period == periods(segment) & metrics.HorizonLabel == labels(segment), :);
                    end
                    row.NOutcomeRows = height(match);
                    if height(match) ~= 2 || ~isequal(sort(string(match.Outcome)), ["Q"; "R"])
                        row.Status = "incomplete_metrics";
                    else
                        if any(match.Horizon ~= horizons(segment))
                            error('native:summary:Horizon', 'Metric horizon and declared manifest segment disagree for %s.', source.RunID);
                        end
                        validate_scores(match, method);
                        row.NSuccessful = 1;
                        row.NOutcomesR2Defined = sum(isfinite(match.R2));
                        row.R2UndefinedConstantTarget = any(logical_values(match.R2UndefinedConstantTarget));
                        for k = 1:numel(names)
                            % Legitimate undefined values propagate. No
                            % omitnan can conceal failed outcomes or members.
                            row.(char("Mean"+names(k))) = mean(match.(char(names(k))));
                        end
                    end
                end
                row.IsComplete = row.Status == "success";
                rows{end+1, 1} = row; %#ok<AGROW>
            end
        end
    end
    t = vertcat(rows{:});
end

function condition = aggregate_conditions(t)
    keys = {'Mode', 'Country', 'Wave', 'Experiment', 'OriginType', 'EnsembleSize', ...
        'TrainDays', 'TestDays', 'ProtocolID', 'ImplementationHash', 'Method', ...
        'Period', 'Horizon', 'HorizonLabel'};
    [groups, condition] = findgroups(t(:, keys));
    n = height(condition);
    names = score_names();
    condition.ConditionID = (1:n)';
    condition = initialize_counts(condition);
    condition.NSeedsExpected = zeros(n, 1);
    condition.NSeedsSuccessful = zeros(n, 1);
    for k = 1:numel(names)
        condition.(char("Mean"+names(k))) = nan(n, 1);
        condition.(char("SeedSD"+names(k))) = nan(n, 1);
        condition.(char("NFinite"+names(k))) = zeros(n, 1);
    end
    for group = 1:n
        rows = t(groups == group, :);
        if numel(unique(rows.Seed)) ~= height(rows)
            error('native:summary:Seeds', 'A condition has repeated seed rows.');
        end
        condition = set_counts(condition, group, rows);
        condition.NSeedsExpected(group) = height(rows);
        condition.NSeedsSuccessful(group) = sum(rows.IsComplete);
        successful = rows(rows.IsComplete, :);
        for k = 1:numel(names)
            values = successful.(char("Mean"+names(k)));
            condition.(char("Mean"+names(k)))(group) = explicit_mean(values);
            condition.(char("SeedSD"+names(k)))(group) = sample_sd(values);
            condition.(char("NFinite"+names(k)))(group) = sum(isfinite(values));
        end
    end
end

function method = aggregate_methods(condition, perSeed)
    % Full-remainder lengths vary between conditions. Keeping HorizonLabel
    % and recording its length range preserves this declared reporting unit.
    keys = {'Mode', 'ProtocolID', 'ImplementationHash', 'EnsembleSize', 'Method', 'Period', 'HorizonLabel'};
    [groups, method] = findgroups(condition(:, keys));
    n = height(method);
    names = score_names();
    method = initialize_counts(method);
    method.NConditionsExpected = zeros(n, 1);
    method.NConditionsWithSuccess = zeros(n, 1);
    method.NConditionsComplete = zeros(n, 1);
    method.NCompleteSharedSeeds = zeros(n, 1);
    method.HorizonMin = nan(n, 1);
    method.HorizonMax = nan(n, 1);
    for k = 1:numel(names)
        method.(char("Mean"+names(k))) = nan(n, 1);
        method.(char("SeedSD"+names(k))) = nan(n, 1);
        method.(char("ConditionSD"+names(k))) = nan(n, 1);
        method.(char("MeanConditionSeedSD"+names(k))) = nan(n, 1);
        method.(char("NFiniteConditions"+names(k))) = zeros(n, 1);
    end
    method.Aggregation = repmat("Q/R mean, then seed mean per condition, then equal condition mean", n, 1);
    method.SeedSDDefinition = repmat("SD of shared-seed equal-condition means; every condition required", n, 1);
    for group = 1:n
        rows = condition(groups == group, :);
        method.NExpected(group) = sum(rows.NExpected);
        method.NSuccessful(group) = sum(rows.NSuccessful);
        method.NFailed(group) = sum(rows.NFailed);
        method.NNotRun(group) = sum(rows.NNotRun);
        method.NIncompleteMetrics(group) = sum(rows.NIncompleteMetrics);
        method.IsComplete(group) = all(rows.IsComplete);
        method.Completeness(group) = method.NSuccessful(group)/method.NExpected(group);
        method.Status(group) = completeness_label(method.NSuccessful(group), method.NExpected(group));
        method.NConditionsExpected(group) = height(rows);
        method.NConditionsWithSuccess(group) = sum(rows.NSuccessful > 0);
        method.NConditionsComplete(group) = sum(rows.IsComplete);
        method.HorizonMin(group) = min(rows.Horizon);
        method.HorizonMax(group) = max(rows.Horizon);
        successful = rows(rows.NSuccessful > 0, :);
        selected = perSeed.Mode == method.Mode(group) & perSeed.ProtocolID == method.ProtocolID(group) & ...
            perSeed.ImplementationHash == method.ImplementationHash(group) & ...
            perSeed.EnsembleSize == method.EnsembleSize(group) & perSeed.Method == method.Method(group) & ...
            perSeed.Period == method.Period(group) & perSeed.HorizonLabel == method.HorizonLabel(group);
        seedRows = perSeed(selected, :);
        declaredSeeds = unique(seedRows.Seed);
        completeSeedMeans = nan(numel(declaredSeeds), numel(names));
        seedIsComplete = false(numel(declaredSeeds), 1);
        for seed = 1:numel(declaredSeeds)
            these = seedRows(seedRows.Seed == declaredSeeds(seed), :);
            if height(these) == height(rows) && all(these.IsComplete)
                seedIsComplete(seed) = true;
                for k = 1:numel(names)
                    completeSeedMeans(seed, k) = mean(these.(char("Mean"+names(k))));
                end
            end
        end
        method.NCompleteSharedSeeds(group) = sum(seedIsComplete);
        for k = 1:numel(names)
            values = successful.(char("Mean"+names(k)));
            method.(char("Mean"+names(k)))(group) = explicit_mean(values);
            method.(char("ConditionSD"+names(k)))(group) = sample_sd(values);
            method.(char("MeanConditionSeedSD"+names(k)))(group) = ...
                explicit_mean(successful.(char("SeedSD"+names(k))));
            method.(char("SeedSD"+names(k)))(group) = sample_sd(completeSeedMeans(seedIsComplete, k));
            method.(char("NFiniteConditions"+names(k)))(group) = sum(isfinite(values));
        end
    end
end

function t = initialize_counts(t)
    n = height(t);
    t.NExpected = zeros(n, 1);
    t.NSuccessful = zeros(n, 1);
    t.NFailed = zeros(n, 1);
    t.NNotRun = zeros(n, 1);
    t.NIncompleteMetrics = zeros(n, 1);
    t.Completeness = zeros(n, 1);
    t.IsComplete = false(n, 1);
    t.Status = repmat("no_success", n, 1);
end

function t = set_counts(t, i, rows)
    t.NExpected(i) = height(rows);
    t.NSuccessful(i) = sum(rows.Status == "success");
    t.NFailed(i) = sum(rows.Status == "failed");
    t.NNotRun(i) = sum(rows.Status == "not_run");
    t.NIncompleteMetrics(i) = sum(rows.Status == "incomplete_metrics");
    t.Completeness(i) = t.NSuccessful(i)/t.NExpected(i);
    t.IsComplete(i) = all(rows.IsComplete);
    t.Status(i) = completeness_label(t.NSuccessful(i), t.NExpected(i));
end

function value = completeness_label(successful, expected)
    if successful == expected
        value = "complete";
    elseif successful > 0
        value = "partial";
    else
        value = "no_success";
    end
end

function names = score_names()
    names = ["NRMSE", "RMSE", "MAE", "R2", "LatentCoverage95", ...
        "LatentWidth95", "ResidualAIC", "LatentCRPS", "LatentWIS"];
end

function t = score_annotations(t, metricHashVerified)
    n = height(t);
    t.NRMSEDefinition = repmat("RMSE divided by training-only RMS for the outcome, floored at one count; Q/R equally averaged", n, 1);
    t.ResidualAICInterpretation = repmat("Residual heuristic n*log(SSE/n)+2*4; not model-selection validation", n, 1);
    t.LatentScoreInterpretation = repmat("Equal-weight latent ensemble; no future measurement noise; unavailable for point baselines", n, 1);
    t.CoverageUnits = repmat("Percentage points (0-100); widths and raw errors in counts", n, 1);
    t.MetricImplementationHashVerified = repmat(metricHashVerified, n, 1);
    if metricHashVerified
        provenance = "Successful RunID, ProtocolID, and metric ImplementationHash matched to manifest";
    else
        provenance = "Successful RunID and ProtocolID matched; hash comes from manifest only, metric hash unavailable";
    end
    t.MetricProvenance = repmat(provenance, n, 1);
end

function value = explicit_mean(values)
    if isempty(values)
        value = NaN;
    else
        value = mean(values);
    end
end

function value = sample_sd(values)
    if numel(values) < 2 || any(~isfinite(values))
        value = NaN;
    else
        value = std(values, 0);
    end
end

function validate_scores(t, method)
    point = t{:, {'RMSE', 'MAE', 'NRMSE'}};
    if any(~isfinite(point), 'all') || any(point < 0, 'all')
        error('native:summary:Scores', 'A successful run contains invalid point-error metrics.');
    end
    constant = logical_values(t.R2UndefinedConstantTarget);
    if any(~isfinite(t.R2) & ~(isnan(t.R2) & constant)) || any(constant & ~isnan(t.R2))
        error('native:summary:R2', 'Only explicitly flagged constant targets may have undefined R2.');
    end
    if any(~isfinite(t.ResidualAIC) & t.ResidualAIC ~= -Inf)
        error('native:summary:AIC', 'ResidualAIC must be finite, or -Inf for perfect residual fits.');
    end
    uncertainty = t{:, {'LatentCoverage95', 'LatentWidth95', 'LatentCRPS', 'LatentWIS'}};
    if ismember(method, ["EnKF", "EnKPF"])
        if any(~isfinite(uncertainty), 'all') || any(uncertainty < 0, 'all') || any(t.LatentCoverage95 > 100)
            error('native:summary:LatentScores', 'A filter has invalid latent ensemble metrics.');
        end
    elseif any(~isnan(uncertainty), 'all')
        error('native:summary:BaselineScores', 'Point baselines must not report latent uncertainty metrics.');
    end
end

function values = logical_values(values)
    if islogical(values)
        return;
    elseif isnumeric(values) && all(ismember(values, [0, 1]))
        values = logical(values);
    else
        text = lower(string(values));
        if any(~ismember(text, ["true", "false", "1", "0"]))
            error('native:summary:Logical', 'An explicit logical flag contains an invalid value.');
        end
        values = text == "true" | text == "1";
    end
end

function t = normalize_text(t, names)
    for k = 1:numel(names)
        t.(names{k}) = string(t.(names{k}));
        if any(ismissing(t.(names{k})))
            error('native:summary:Metadata', 'Required metadata %s contains a missing value.', names{k});
        end
    end
end

function require_columns(t, names, source)
    missing = names(~ismember(names, t.Properties.VariableNames));
    if ~isempty(missing)
        error('native:summary:Schema', '%s is missing required columns: %s.', source, strjoin(missing, ', '));
    end
end

function status = reproduction_figure(folder, manifest)
    countries = ["Korea", "Japan", "Pakistan"];
    selected = zeros(3, 1);
    for k = 1:3
        rows = find(manifest.Country == countries(k));
        if numel(rows) ~= 1 || manifest.Status(rows) ~= "success"
            status = "Combined figure pending: each country requires its single declared successful reproduction run";
            write_figure_status(folder, status);
            return;
        end
        selected(k) = rows;
    end
    path = fullfile(folder, 'Forecast_Predictions.csv');
    if ~isfile(path)
        status = "Combined figure pending: Forecast_Predictions.csv is absent";
        write_figure_status(folder, status);
        return;
    end
    predictions = readtable(path, 'TextType', 'string');
    require_columns(predictions, {'RunID', 'Country', 'Method', 'Outcome', 'Date', 'ElapsedDay', 'ProtocolID', ...
        'TrainDays', 'TestDays', 'Observed', 'Mean', 'Low95', 'High95', 'MemberMin', 'MemberMax'}, ...
        'Forecast_Predictions.csv');
    predictions = normalize_text(predictions, {'RunID', 'Country', 'Method', 'Outcome', 'ProtocolID'});
    [found, location] = ismember(predictions.RunID, manifest.RunID);
    if any(~found) || any(manifest.Status(location) ~= "success")
        error('native:summary:StalePredictions', 'Predictions contain runs absent from the current successful manifest.');
    end
    if any(predictions.ProtocolID ~= manifest.ProtocolID(location))
        error('native:summary:PredictionProtocol', 'Predictions and manifest protocol identifiers disagree.');
    end
    predictionHashVerified = false;
    if ismember('ImplementationHash', predictions.Properties.VariableNames)
        if any(string(predictions.ImplementationHash) ~= manifest.ImplementationHash(location))
            error('native:summary:PredictionImplementation', 'Predictions and manifest implementation hashes disagree.');
        end
        predictionHashVerified = true;
    end
    if ~isdatetime(predictions.Date)
        predictions.Date = datetime(string(predictions.Date));
    end
    if any(isnat(predictions.Date))
        error('native:summary:FigureDates', 'Prediction dates contain missing or invalid dates.');
    end
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80, 80, 1700, 1180]);
    closer = onCleanup(@() close(fig)); %#ok<NASGU>
    layout = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(layout, 'Native MATLAB script reproduction: full-range latent ensembles', 'FontWeight', 'bold');
    subtitle(layout, 'Original country seeds; retrospective wave-1 peak origins; log(1 + count); bands are latent ensemble 95%, without future measurement noise');
    methods = ["EnKF", "EnKPF", "StaticLSM", "Persistence"];
    colors = [0.00, 0.36, 0.70; 0.85, 0.27, 0.12; 0.12, 0.55, 0.25; 0.55, 0.24, 0.65];
    labels = ["Q: active cases", "R: recovered cases"];
    outcomes = ["Q", "R"];
    for country = 1:3
        run = manifest(selected(country), :);
        nDays = run.TrainDays+run.TestDays;
        for outcome = 1:2
            ax = nexttile(layout, 2*(country-1)+outcome);
            hold(ax, 'on');
            panel = predictions(predictions.RunID == run.RunID & predictions.Outcome == outcomes(outcome), :);
            dates = [];
            truth = [];
            allCounts = [];
            lineHandles = gobjects(4, 1);
            bandHandles = gobjects(2, 1);
            for method = 1:4
                data = panel(panel.Method == methods(method), :);
                data = sortrows(data, 'ElapsedDay');
                if height(data) ~= nDays || ~isequal(data.ElapsedDay, (0:nDays-1)')
                    error('native:summary:FigureRows', 'Reproduction prediction rows are incomplete for %s/%s/%s.', run.Country, outcomes(outcome), methods(method));
                end
                if method == 1
                    dates = data.Date;
                    truth = data.Observed;
                    if any(~isfinite(truth)) || any(truth < 0)
                        error('native:summary:FigureTruth', 'Observed case counts must be finite and nonnegative.');
                    end
                    x = datenum(dates); %#ok<DATNM>
                elseif ~isequal(data.Date, dates) || ~isequal(data.Observed, truth)
                    error('native:summary:FigureTruth', 'Methods disagree on their observed dates or values.');
                end
                if method <= 2
                    values = data{:, {'Mean', 'Low95', 'High95', 'MemberMin', 'MemberMax'}};
                    if any(~isfinite(values), 'all') || any(values < 0, 'all')
                        error('native:summary:FigureEnsemble', 'Latent intervals and extrema must be finite and nonnegative.');
                    end
                    bandHandles(method) = fill(ax, [x; flipud(x)], ...
                        [log1p(data.Low95); flipud(log1p(data.High95))], colors(method, :), ...
                        'FaceAlpha', 0.15, 'EdgeColor', 'none');
                else
                    values = data.Mean;
                    expectedMissing = false(nDays, 1);
                    if method == 4, expectedMissing(1:run.TrainDays) = true; end
                    if any(~isfinite(values(~expectedMissing))) || any(values(~expectedMissing) < 0) || ...
                            any(~isnan(values(expectedMissing)))
                        error('native:summary:FigureBaseline', 'Baseline means contain unexpected missing or invalid values.');
                    end
                end
                allCounts = [allCounts; values(isfinite(values))]; %#ok<AGROW>
                lineHandles(method) = plot(ax, x, log1p(data.Mean), 'Color', colors(method, :), 'LineWidth', 1.35);
            end
            observedHandle = plot(ax, x, log1p(truth), 'k-', 'LineWidth', 1.4);
            originHandle = xline(ax, x(run.TrainDays), ':', 'Forecast origin', ...
                'Color', [0.3, 0.3, 0.3], 'LineWidth', 1.2, 'LabelVerticalAlignment', 'bottom');
            originHandle.HandleVisibility = 'off';
            yMax = max(log1p([truth; allCounts]));
            ylim(ax, [0, max(yMax, 1)*1.06]);
            xlim(ax, [x(1), x(end)]);
            tickIndices = unique(round(linspace(1, nDays, 5)));
            xticks(ax, x(tickIndices));
            xticklabels(ax, string(dates(tickIndices), 'dd MMM'));
            title(ax, sprintf('%s | %s | original seed %d', run.Country, labels(outcome), run.Seed));
            ylabel(ax, 'log(1 + count)');
            grid(ax, 'on');
            ax.FontSize = 10;
            if country == 3, xlabel(ax, 'Observation date'); end
            if country == 1 && outcome == 1
                legend(ax, [observedHandle; lineHandles; bandHandles], ...
                    {'Observed', 'EnKF mean', 'EnKPF mean', 'Static LSM', 'Persistence', ...
                    'EnKF latent 95%', 'EnKPF latent 95%'}, 'Location', 'southwest', 'FontSize', 8);
            end
        end
    end
    figureDir = fullfile(folder, 'Figures');
    if ~isfolder(figureDir), mkdir(figureDir); end
    stem = fullfile(figureDir, 'Native_Script_Reproduction_Three_Country_Log1p');
    exportgraphics(fig, [stem '.png'], 'Resolution', 300);
    exportgraphics(fig, [stem '.pdf'], 'ContentType', 'vector');
    savefig(fig, [stem '.fig']);
    status = "Combined PNG (300 dpi), vector PDF, and MATLAB FIG saved";
    if ~predictionHashVerified
        status = status+"; prediction hash unavailable (RunID/ProtocolID checked)";
    end
    write_figure_status(folder, status);
end

function write_figure_status(folder, status)
    if startsWith(status, "Combined figure pending")
        stem = fullfile(folder, 'Figures', 'Native_Script_Reproduction_Three_Country_Log1p');
        for extension = [".png", ".pdf", ".fig"]
            path = [stem, char(extension)];
            if isfile(path), delete(path); end
        end
    end
    t = table(string(status), 'VariableNames', {'FigureStatus'});
    writetable(t, fullfile(folder, 'Figure_Status.csv'));
end
