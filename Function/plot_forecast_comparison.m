function [fig, paths] = plot_forecast_comparison(dates, z_train, z_test, train_predictions, forecast_ensembles, label, filebase, figure_dir)
%PLOT_FORECAST_COMPARISON Publication figure with observed-scale and full views.
% train_predictions.EnKF/EnKPF: 2-by-training-day fitted means.
% forecast_ensembles.EnKF/EnKPF: 2-by-held-out-day-by-member predictions.
% Upper panels use a clearly stated observation-scaled linear window. Lower
% log1p panels show all means, 95% ensemble bands and member min/max envelopes.
% These ensemble intervals are descriptive, not calibrated prediction CIs.
% Returned paths contain png, tiff, pdf and notes. The caller closes fig.

methods = {'EnKF', 'EnKPF'};
colors = [0.00, 0.35, 0.65; 0.85, 0.33, 0.10];
z_train = double(z_train);
z_test = double(z_test);
if size(z_train, 1) ~= 2 || size(z_test, 1) ~= 2 || isempty(z_train) || isempty(z_test)
    error('plot_forecast_comparison:Observations', 'Both observation arrays must be nonempty 2-by-day matrices.');
end
nTrain = size(z_train, 2);
nTest = size(z_test, 2);
if ~isdatetime(dates)
    if isnumeric(dates)
        dates = datetime(dates, 'ConvertFrom', 'datenum');
    else
        dates = datetime(dates);
    end
end
dates = dates(:);
if numel(dates) ~= nTrain + nTest || any(isnat(dates)) || any(diff(dates) <= seconds(0))
    error('plot_forecast_comparison:Dates', 'dates must contain one increasing valid date per training and held-out observation.');
end
if any(~isfinite([z_train(:); z_test(:)])) || any([z_train(:); z_test(:)] < 0)
    error('plot_forecast_comparison:Data', 'Observed counts must be finite and nonnegative.');
end
statistics = struct();
for m = 1:numel(methods)
    name = methods{m};
    if ~isfield(train_predictions, name) || ~isfield(forecast_ensembles, name)
        error('plot_forecast_comparison:Methods', 'Both input structs require EnKF and EnKPF fields.');
    end
    fitted = double(train_predictions.(name));
    ensemble = double(forecast_ensembles.(name));
    if ~isequal(size(fitted), [2, nTrain]) || size(ensemble, 1) ~= 2 || size(ensemble, 2) ~= nTest || size(ensemble, 3) < 1
        error('plot_forecast_comparison:Dimensions', '%s predictions do not match the observation lengths.', name);
    end
    if any(~isfinite([fitted(:); ensemble(:)])) || any([fitted(:); ensemble(:)] < 0)
        error('plot_forecast_comparison:Prediction', '%s predictions must be finite and nonnegative.', name);
    end
    statistics.(name).fit = fitted;
    statistics.(name).mean = mean(ensemble, 3);
    statistics.(name).low = prctile(ensemble, 2.5, 3);
    statistics.(name).high = prctile(ensemble, 97.5, 3);
    statistics.(name).minimum = min(ensemble, [], 3);
    statistics.(name).maximum = max(ensemble, [], 3);
end
if ~isfolder(figure_dir)
    mkdir(figure_dir);
end
filebase = char(filebase);
if isempty(filebase) || contains(filebase, '/') || contains(filebase, '\')
    error('plot_forecast_comparison:Filename', 'filebase must be a nonempty filename stem without folders.');
end
paths.png = fullfile(figure_dir, [filebase '.png']);
paths.tiff = fullfile(figure_dir, [filebase '.tif']);
paths.pdf = fullfile(figure_dir, [filebase '.pdf']);
paths.notes = fullfile(figure_dir, [filebase '_figure_notes.txt']);
paths.clipping = struct();

% Font sizes are in points on a 6.9-inch publication canvas. Do not shrink
% the exported figure below this width without adjusting the typography.
fig = figure('Color', 'w', 'Visible', 'off', 'Units', 'inches', ...
    'Position', [1, 1, 6.9, 7.4], 'PaperUnits', 'inches', ...
    'PaperPosition', [0, 0, 6.9, 7.4], 'PaperSize', [6.9, 7.4]);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(layout, char(label), 'Interpreter', 'none', 'FontName', 'Arial', 'FontSize', 11, 'FontWeight', 'bold');
subtitle(layout, {'Solid: training fit; dashed: held-out mean; vertical line: forecast origin.', ...
    'Shading: 95% ensemble interval. Lower dotted envelopes: all member minima/maxima.'}, ...
    'FontName', 'Arial', 'FontSize', 9, 'Interpreter', 'none');
outcomes = {'Active cases, Q', 'Recovered cases, R'};
tags = {'A', 'B', 'C', 'D'};
testDates = dates(nTrain+1:end);
forecastDates = [dates(nTrain); testDates];
noteLines = {char(label); sprintf('Forecast origin: %s (last training observation).', char(dates(nTrain), 'yyyy-MM-dd')); ...
    sprintf('Training days: %d; held-out days: %d.', nTrain, nTest); ...
    'Solid curves show filtered training means; dashed curves show held-out ensemble means.'; ...
    'Shaded regions are empirical 2.5th and 97.5th ensemble percentiles; they are not guaranteed calibrated prediction intervals.'; ...
    'Lower panels use log1p(count), with tick labels expressed as counts, and include the minimum and maximum of every saved ensemble.'; ...
    'Upper panels are observation-scaled linear views; omitted portions remain visible in the lower full-range panels.'; ...
    'Canvas: 6.9 by 7.4 inches. Minimum text size: 9 points at the exported width.'; ...
    'PNG and RGB LZW-compressed TIFF: 600 dpi. PDF: vector export when supported.'};

for row = 1:2
    for outcome = 1:2
        ax = nexttile(layout, (row-1)*2 + outcome);
        hold(ax, 'on');
        observations = [z_train(outcome, :), z_test(outcome, :)];
        linearTop = 1.20 * max(max(observations), 1);
        if row == 1
            transform = @(x) x;
            viewName = 'observed-scale linear view';
        else
            transform = @(x) log1p(x);
            viewName = 'full-range log1p view';
        end
        fullMaximum = max(observations);
        for m = 1:2
            summary = statistics.(methods{m});
            low = transform(summary.low(outcome, :));
            high = transform(summary.high(outcome, :));
            fill(ax, [testDates; flipud(testDates)], [low(:); flipud(high(:))], ...
                colors(m, :), 'FaceAlpha', 0.16, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            if row == 2
                plot(ax, testDates, transform(summary.minimum(outcome, :)), ':', ...
                    'Color', colors(m, :), 'LineWidth', 0.55, 'HandleVisibility', 'off');
                plot(ax, testDates, transform(summary.maximum(outcome, :)), ':', ...
                    'Color', colors(m, :), 'LineWidth', 0.55, 'HandleVisibility', 'off');
            end
            fullMaximum = max([fullMaximum, summary.fit(outcome, :), summary.maximum(outcome, :)]);
        end
        plot(ax, dates(1:nTrain), transform(z_train(outcome, :)), '.', ...
            'Color', [0.40, 0.40, 0.40], 'MarkerSize', 4, 'HandleVisibility', 'off');
        observedHandle = plot(ax, testDates, transform(z_test(outcome, :)), '.', ...
            'Color', [0.10, 0.10, 0.10], 'MarkerSize', 5, 'DisplayName', 'Observed');
        meanHandles = gobjects(1, 2);
        for m = 1:2
            summary = statistics.(methods{m});
            plot(ax, dates(1:nTrain), transform(summary.fit(outcome, :)), '-', ...
                'Color', colors(m, :), 'LineWidth', 0.9, 'HandleVisibility', 'off');
            joinedMean = [summary.fit(outcome, end), summary.mean(outcome, :)];
            meanHandles(m) = plot(ax, forecastDates, transform(joinedMean), '--', ...
                'Color', colors(m, :), 'LineWidth', 1.25, 'DisplayName', methods{m});
        end
        xline(ax, dates(nTrain), '--', 'Color', [0.30, 0.30, 0.30], ...
            'LineWidth', 0.9, 'HandleVisibility', 'off');
        % Each panel owns every legend handle; no handle from another axes is
        % reused. The band color follows its corresponding method's curve.
        intervalHandle = patch(ax, NaN, NaN, [0.75, 0.75, 0.75], ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', '95% ensemble interval');
        legend(ax, [observedHandle, meanHandles, intervalHandle], ...
            {'Observed', 'EnKF', 'EnKPF', '95% ensemble interval'}, ...
            'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off', ...
            'FontName', 'Arial', 'FontSize', 9, 'Interpreter', 'none');
        ax.FontName = 'Arial';
        ax.FontSize = 9;
        ax.LineWidth = 0.65;
        ax.TickDir = 'out';
        ax.Box = 'off';
        ax.XGrid = 'off';
        ax.YGrid = 'on';
        ax.GridAlpha = 0.15;
        ax.Layer = 'top';
        xlim(ax, [dates(1), dates(end)]);
        tickIndices=unique(round(linspace(1,numel(dates),4)));
        xticks(ax,dates(tickIndices));
        if days(dates(end)-dates(1))<90
            xtickformat(ax,'dd MMM');
        else
            xtickformat(ax,'MMM yy');
        end
        xlabel(ax, 'Reporting date', 'FontSize', 9);
        ylabel(ax, outcomes{outcome}, 'FontSize', 10, 'Interpreter', 'none');
        title(ax, sprintf('%s  %s', tags{(row-1)*2 + outcome}, viewName), ...
            'FontSize', 10, 'FontWeight', 'bold', 'Interpreter', 'none');
        if row == 1
            ylim(ax, [0, linearTop]);
            counts = zeros(2, 2);
            for m = 1:2
                summary = statistics.(methods{m});
                means = [summary.fit(outcome, :), summary.mean(outcome, :)];
                counts(m, 1) = sum(means > linearTop);
                counts(m, 2) = sum(summary.low(outcome, :) > linearTop) + sum(summary.high(outcome, :) > linearTop);
            end
            if any(counts(:)>0)
                text(ax, 0.02, 0.98, {sprintf('Mean outside: EnKF %d | EnKPF %d', counts(1, 1), counts(2, 1)), ...
                sprintf('Band ends: EnKF %d | EnKPF %d', counts(1, 2), counts(2, 2))}, ...
                'Units', 'normalized', 'VerticalAlignment', 'top', 'FontName', 'Arial', ...
                'FontSize', 9, 'Interpreter', 'none', 'BackgroundColor', 'w', 'Margin', 2);
            end
            field = sprintf('Outcome%d', outcome);
            paths.clipping.(field).linear_limits = [0, linearTop];
            paths.clipping.(field).mean_points_outside = counts(:, 1)';
            paths.clipping.(field).interval_endpoints_outside = counts(:, 2)';
            noteLines{end+1, 1} = sprintf('%s linear window: [0, %.8g]. Mean points outside (train plus test): EnKF %d, EnKPF %d. Interval endpoints outside (test only): EnKF %d, EnKPF %d.', ...
                outcomes{outcome}, linearTop, counts(1, 1), counts(2, 1), counts(1, 2), counts(2, 2));
        else
            ylim(ax, [0, 1.04*log1p(max(fullMaximum, 1))]);
            maxExponent = floor(log10(max(fullMaximum, 1)));
            exponents = unique(round(linspace(0, maxExponent, min(maxExponent+1, 5))));
            rawTicks = [0, 10.^exponents];
            ax.YTick = log1p(rawTicks);
            labels = cell(1, numel(rawTicks));
            labels{1} = '0';
            for j = 1:numel(exponents)
                if exponents(j) < 3
                    labels{j+1} = sprintf('%g', 10^exponents(j));
                else
                    labels{j+1} = sprintf('10^{%d}', exponents(j));
                end
            end
            ax.YTickLabel = labels;
            ax.TickLabelInterpreter = 'tex';
        end
    end
end
drawnow;
exportgraphics(fig, paths.png, 'Resolution', 600, 'BackgroundColor', 'white');
try
    exportgraphics(fig, paths.pdf, 'ContentType', 'vector', 'BackgroundColor', 'white');
catch pdfError
    warning('plot_forecast_comparison:PDF', 'Vector PDF export unavailable: %s', pdfError.message);
    paths.pdf = '';
    noteLines{end+1, 1} = ['Vector PDF export unavailable: ' pdfError.message];
end

% Rasterize once, then write a three-channel losslessly compressed TIFF.
% This avoids the large, uncompressed RGBA TIFF produced by direct exports.
[rgb, colorMap, alpha] = imread(paths.png);
if ~isempty(colorMap)
    rgb = uint8(round(255 * ind2rgb(rgb, colorMap)));
elseif ~isa(rgb, 'uint8')
    if isa(rgb, 'uint16')
        rgb = uint8(round(double(rgb) / 257));
    else
        rgb = uint8(round(255 * double(rgb)));
    end
end
if size(rgb, 3) == 1
    rgb = repmat(rgb, 1, 1, 3);
end
if ~isempty(alpha)
    opacity = double(alpha);
    if isinteger(alpha)
        opacity = opacity / double(intmax(class(alpha)));
    end
    rgb = uint8(round(double(rgb(:, :, 1:3)) .* opacity + 255 .* (1-opacity)));
else
    rgb = rgb(:, :, 1:3);
end
tiffWriter = Tiff(paths.tiff, 'w');
tiffCleanup = onCleanup(@() close(tiffWriter));
tagsTiff.ImageLength = size(rgb, 1);
tagsTiff.ImageWidth = size(rgb, 2);
tagsTiff.Photometric = Tiff.Photometric.RGB;
tagsTiff.BitsPerSample = 8;
tagsTiff.SamplesPerPixel = 3;
tagsTiff.Compression = Tiff.Compression.LZW;
tagsTiff.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
tagsTiff.RowsPerStrip = min(256, size(rgb, 1));
tagsTiff.XResolution = 600;
tagsTiff.YResolution = 600;
tagsTiff.ResolutionUnit = Tiff.ResolutionUnit.Inch;
setTag(tiffWriter, tagsTiff);
write(tiffWriter, rgb);
clear tiffCleanup;

noteFile = fopen(paths.notes, 'w', 'n', 'UTF-8');
if noteFile < 0
    error('plot_forecast_comparison:Notes', 'Could not create the figure notes file.');
end
noteCleanup = onCleanup(@() fclose(noteFile));
fprintf(noteFile, '%s\n', noteLines{:});
clear noteCleanup;
end
