function amm_verify_forecast_scores()
%AMM_VERIFY_FORECAST_SCORES Deterministic checks; no fits or simulations.
% Run from this folder, or add this folder to the MATLAB path, then call:
%   amm_verify_forecast_scores
%
% Checks hand-calculated degenerate/weighted cases, normalization invariance,
% tied support, horizon handling and rejection of nonfinite/malformed inputs.

    observed = [2,4,6; 1,3,5];
    latent = repmat(observed, 1, 1, 3);
    predictive = repmat(observed, 1, 1, 4);
    perfect = amm_score_forecast(observed, latent, [1,2,3], predictive, ...
        [1,2,3,4], [2,4], [1,2,3,4]);
    assert(height(perfect) == 6, 'Only fully available horizons must be scored.');
    assert(isequal(perfect.Horizon, [1;1;2;2;3;3]));
    assert(isequal(perfect.Outcome, ["Q";"R";"Q";"R";"Q";"R"]));
    zeroColumns = {'RMSE','MAE','NRMSE','CRPS','WIS','LatentWidth95','PredictiveWidth95'};
    assert_close(perfect{:,zeroColumns}, zeros(6,numel(zeroColumns)));
    assert_close(perfect.LatentCoverage95, ones(6,1));
    assert_close(perfect.PredictiveCoverage95, ones(6,1));
    assert(all(isnan(perfect.R2(1:2))), 'One-day R2 must be undefined.');
    assert_close(perfect.R2(3:end), ones(4,1));

    % Distribution: P(X=0)=3/4, P(X=4)=1/4. Its mean is 1.
    % At observations 1 and 2, CRPS is respectively 3/4 and 5/4.
    % The inverse-CDF median is 0, the 50% interval is [0,0], and the
    % 80%/95% intervals are [0,4]. WIS is respectively 4/7 and 1.
    y = [1;2];
    members = zeros(2,1,2);
    members(:,:,2) = 4;
    weighted = amm_score_forecast(y, members, [3,1], members, [3,1], [1,2], 1);
    assert_close(weighted.RMSE, [0;1]);
    assert_close(weighted.MAE, [0;1]);
    assert_close(weighted.NRMSE, [0;0.5]);
    assert_close(weighted.CRPS, [0.75;1.25]);
    assert_close(weighted.WIS, [4/7;1]);
    assert_close(weighted.LatentCoverage95, [1;1]);
    assert_close(weighted.PredictiveCoverage95, [1;1]);
    assert_close(weighted.LatentWidth95, [4;4]);
    assert_close(weighted.PredictiveWidth95, [4;4]);

    rescaled = amm_score_forecast(y, members, [30,10], members, [3e100,1e100], [1,2], 1);
    assert_close(weighted{:,3:end}, rescaled{:,3:end});
    tiedMembers = zeros(2,1,3);
    tiedMembers(:,:,3) = 4;
    tied = amm_score_forecast(y, tiedMembers, [1,2,1], tiedMembers, [1,2,1], [1,2], 1);
    assert_close(weighted{:,3:end}, tied{:,3:end});

    % Point errors must use the latent mean; probabilistic scores must use
    % the separate predictive distribution, not the latent point masses.
    separate = amm_score_forecast(y, y, 1, members, [3,1], [1,2], 1);
    assert_close(separate.RMSE, [0;0]);
    assert_close(separate.CRPS, [0.75;1.25]);
    assert_close(separate.WIS, [4/7;1]);
    assert_close(separate.LatentWidth95, [0;0]);

    unavailable = amm_score_forecast(y, y, 1, y, 1, [1,1], [2,7]);
    assert(height(unavailable) == 0 && width(unavailable) == 12);
    badPredictive = members;
    badPredictive(1,1,2) = NaN;
    assert_throws(@() amm_score_forecast(y, members, [3,1], badPredictive, [3,1], [1,2], 1), ...
        'amm:forecastscore:NonFinite');
    assert_throws(@() amm_score_forecast(y, members, [-1,2], members, [3,1], [1,2], 1), ...
        'amm:forecastscore:Weights');
    assert_throws(@() amm_score_forecast(y, members, [0,0], members, [3,1], [1,2], 1), ...
        'amm:forecastscore:Weights');
    assert_throws(@() amm_score_forecast(y, members, [3,1], members, [3,1], [0,2], 1), ...
        'amm:forecastscore:Scales');
    assert_throws(@() amm_score_forecast(y, members, [3,1], members, [3,1], [1,2], 1.5), ...
        'amm:forecastscore:Horizons');
    disp('amm_score_forecast: all deterministic verification checks passed.');
    disp(weighted);
end


function assert_close(actual, expected)
    assert(isequal(size(actual), size(expected)), 'Verification shape mismatch.');
    assert(isequal(isnan(actual), isnan(expected)), 'Verification NaN pattern mismatch.');
    selected = ~isnan(expected);
    errors = abs(actual(selected)-expected(selected));
    assert(all(errors <= 1e-12*max(1,max(abs(expected(selected))))), ...
        'Verification numerical mismatch.');
end


function assert_throws(action, expectedIdentifier)
    try
        action();
    catch exception
        assert(strcmp(exception.identifier, expectedIdentifier), ...
            'Unexpected error identifier: %s', exception.identifier);
        return;
    end
    error('amm:forecastscore:Verification', 'Expected error %s was not raised.', expectedIdentifier);
end
