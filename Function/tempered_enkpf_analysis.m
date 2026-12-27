function [analyzed, diagnostics] = tempered_enkpf_analysis( ...
    forecast_coordinates, y, observationCov, options)
%TEMPERED_ENKPF_ANALYSIS Tempered-likelihood Gaussian-mixture EnKPF update.
% Frei & Kuensch, Bridging the ensemble Kalman and particle filters (2013),
% Biometrika 100(4), 781-800; primary preprint https://arxiv.org/pdf/1208.0463.
% Implements equations (3),(5)-(10) and Algorithm 1 by directly drawing from
% the conditional Gaussian mixture in (7). Likelihood powers gamma and
% 1-gamma sum to one: observations are not applied twice at full strength.
% Coordinates are [N,S,I,Q,R,log(beta),log(beta_f),log(mu_f),log(I0)].
% H selects physical Q,R. Population is fixed within each mixture component;
% its cross-covariances are zeroed and its sampled coordinate stays exact.
% Physical-domain projection and parameter bounds are applied by the caller,
% after this analysis; those constraints modify the unconstrained update.

if nargin < 4 || isempty(options), options = struct(); end
if ~isstruct(options) || ~isscalar(options)
    error('tempered_enkpf_analysis:Options', 'options must be a scalar structure.');
end
X = double(forecast_coordinates);
y = double(y(:));
R = double(observationCov);
if ~isreal(X) || size(X,1) ~= 9 || size(X,2) < 2 || any(~isfinite(X(:))) ...
        || numel(y) ~= 2 || ~isreal(y) || any(~isfinite(y)) ...
        || ~isequal(size(R),[2,2]) || ~isreal(R) || any(~isfinite(R(:)))
    error('tempered_enkpf_analysis:Input', 'Supply finite 9-by-member coordinates, two observations, and a 2-by-2 covariance.');
end
R = (R+R')/2;
[observationFactor,observationFlag] = chol(R,'lower');
if observationFlag ~= 0
    error('tempered_enkpf_analysis:ObservationCovariance', 'Observation covariance must be positive definite.');
end
gammaGrid = get_option('HybridGammaGrid',[.01,.05,.15,.30,.50,.70,.85,.95,.995,1]);
targetFraction = get_option('HybridTargetESSFraction',.50);
gammaGrid = double(gammaGrid(:)');
if isempty(gammaGrid) || any(~isfinite(gammaGrid)) || any(gammaGrid <= 0 | gammaGrid > 1) ...
        || ~isscalar(targetFraction) || ~isfinite(targetFraction) || targetFraction <= 0 || targetFraction > 1
    error('tempered_enkpf_analysis:Tempering', 'Gamma grid must lie in (0,1]; target ESS fraction must lie in (0,1].');
end
% The EnKF endpoint supplies a finite, uniform-weight fallback independently
% of observation values. Search the grid without assuming ESS monotonicity.
gammaGrid = unique([gammaGrid,1]);
n = size(X,2);
H = zeros(2,9); H(1,4)=1; H(2,5)=1;
anomalies = X-mean(X,2);
forecastCov = anomalies*anomalies'/(n-1);
forecastCov = (forecastCov+forecastCov')/2;
forecastCov(1,:)=0; forecastCov(:,1)=0;
observedForecastCov = H*forecastCov*H';
observedForecastCov = (observedForecastCov+observedForecastCov')/2;
targetESS = targetFraction*n;
gammaESS = NaN(size(gammaGrid));
selectedIndex = 0;

for gridIndex = 1:numel(gammaGrid)
    gamma = gammaGrid(gridIndex);
    % K(gamma P) and the proposal component means, paper equations (3),(5).
    innovationCov = gamma*observedForecastCov+R;
    gainGamma = (gamma*forecastCov*H')/innovationCov;
    gainGamma(1,:)=0;
    proposalMeans = X+gainGamma*(y-H*X);
    % Shared proposal covariance Q(gamma,P), paper equation (6).
    proposalFactor = gainGamma*observationFactor/sqrt(gamma);
    proposalCov = proposalFactor*proposalFactor';
    proposalCov = (proposalCov+proposalCov')/2;
    proposalCov(1,:)=0; proposalCov(:,1)=0;
    if gamma == 1
        weights = ones(1,n)/n;
    else
        weightCov = H*proposalCov*H'+R/(1-gamma);
        weightCov = (weightCov+weightCov')/2;
        [cholWeight,weightFlag] = chol(weightCov,'lower');
        if weightFlag ~= 0
            error('tempered_enkpf_analysis:WeightCovariance', 'Tempered mixture weight covariance is not positive definite.');
        end
        whitenedResidual = cholWeight\(y-H*proposalMeans);
        % Common normalization/log-determinant terms cancel across components.
        logWeights = -.5*sum(whitenedResidual.^2,1);
        if any(~isfinite(logWeights))
            error('tempered_enkpf_analysis:Weights', 'Nonfinite tempered mixture weights; inspect forecast scaling.');
        end
        weights = exp(logWeights-max(logWeights));
        weights = weights/sum(weights);
    end
    ess = 1/sum(weights.^2);
    gammaESS(gridIndex) = ess;
    if ess >= targetESS-10*eps(n)
        selectedIndex = gridIndex;
        break;
    end
end
if selectedIndex == 0
    error('tempered_enkpf_analysis:TemperingFailure', 'No gamma achieved the target ESS, including the EnKF endpoint.');
end

if gamma == 1
    componentMeans = proposalMeans;
    conditionalFactor = proposalFactor;
else
    % Analytic remaining-likelihood correction, paper equations (9),(10).
    remainingInnovationCov = (1-gamma)*H*proposalCov*H'+R;
    gainRemaining = ((1-gamma)*proposalCov*H')/remainingInnovationCov;
    gainRemaining(1,:)=0;
    componentMeans = proposalMeans+gainRemaining*(y-H*proposalMeans);
    % Low-rank Joseph/two-noise factor. Its covariance equals equation (10)
    % Q-K_remaining*H*Q, while avoiding cancellation or a mixed-unit eig
    % decomposition across population counts and log-parameter coordinates.
    conditionalFactor = [(eye(9)-gainRemaining*H)*proposalFactor, ...
        gainRemaining*observationFactor/sqrt(1-gamma)];
end
conditionalFactor(1,:)=0;
conditionalCov = conditionalFactor*conditionalFactor';
conditionalCov = (conditionalCov+conditionalCov')/2;
conditionalCov(1,:)=0; conditionalCov(:,1)=0;
if any(~isfinite(conditionalFactor(:))) || any(~isfinite(conditionalCov(:)))
    error('tempered_enkpf_analysis:Covariance', 'The low-rank conditional covariance factor contains nonfinite values.');
end
parents = systematic_components(weights);
% Balanced component selection followed by independent Gaussian component
% draws gives the conditional mixture (7), with no parameter jitter kernel.
analyzed = componentMeans(:,parents)+conditionalFactor*randn(size(conditionalFactor,2),n);
analyzed(1,:) = X(1,parents);
if any(~isfinite(analyzed(:)))
    error('tempered_enkpf_analysis:Analysis', 'The Gaussian-mixture analysis contains nonfinite coordinates.');
end
diagnostics.ESS = ess;
diagnostics.Gamma = gamma;
diagnostics.UniqueParents = numel(unique(parents));
diagnostics.ResamplingPerformed = any(abs(weights-1/n) > 10*eps(1/n));
diagnostics.TargetESSReached = ess >= targetESS-10*eps(n);
diagnostics.TargetESS = targetESS;
diagnostics.GammaGrid = gammaGrid;
diagnostics.GammaGridESS = gammaESS;
diagnostics.Weights = weights;
diagnostics.ParentIndices = parents;
diagnostics.ForecastCovariance = forecastCov;
diagnostics.ProposalCovariance = proposalCov;
diagnostics.ConditionalCovariance = conditionalCov;
diagnostics.ConditionalCovarianceDiagnostics = struct( ...
    'FactorColumns',size(conditionalFactor,2), ...
    'FactorConstruction','Low-rank Joseph form; Algorithm 1 independent observation noises', ...
    'PSDByConstruction',true);
diagnostics.AnalysisMethod = 'Frei-Kuensch tempered-likelihood Gaussian-mixture EnKPF';
diagnostics.Reference = 'Frei and Kuensch (2013), Biometrika 100(4):781-800, equations (3),(5)-(10), Algorithm 1';
diagnostics.PrimarySource = 'https://arxiv.org/pdf/1208.0463';
diagnostics.LikelihoodPowerTotal = gamma+(1-gamma);
diagnostics.PopulationUpdatedWithinComponent = false;

    function value = get_option(name,default)
        if isfield(options,name), value = options.(name); else, value = default; end
    end
end

function parents = systematic_components(weights)
    n = numel(weights);
    cumulative = cumsum(weights); cumulative(end)=1;
    positions = (rand()+(0:n-1))/n;
    parents = zeros(1,n);
    component = 1;
    for i = 1:n
        while component < n && positions(i) >= cumulative(component)
            component = component+1;
        end
        parents(i)=component;
    end
end
