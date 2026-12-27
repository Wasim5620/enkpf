function [analyzed, diagnostics] = hybrid_residual_correction(members, y, options)
%HYBRID_RESIDUAL_CORRECTION Empirical post-analysis residual resampling.
% Apply only to ALREADY PHYSICALLY PROJECTED augmented coordinates
% [N,S,I,Q,R,beta,beta_f,mu_f,I0]. This is an optional additional use of the
% same observations after an analysis update. It is not a complementary
% likelihood power and has no claim of posterior equivalence.
%
% s = std((y-HX)(:))/ResidualDivisor (default 9), and the scalar Gaussian
% score is exp(-||y-HX_i||^2/(2*s^2)). Scores are normalized in log space.
% This deliberately repairs the old normpdf underflow-to-uniform fallback;
% diagnostics report whether that old fallback would have been triggered
% and the discrepancy from its normalized weights. Below ESS=.5*N, perform
% systematic resampling followed by UNCENTERED parameter-only Gaussian
% jitter with covariance .05*cov(parameters)+1e-10*I (legacy settings).
% The nonzero finite-sample jitter mean is not artificially removed.
% Final physical projection is applied and its diagnostics are returned.
if nargin < 3 || isempty(options), options = struct(); end
if ~isstruct(options) || ~isscalar(options)
    error('hybrid_residual_correction:Options','options must be a scalar structure.');
end
X = double(members); y = double(y(:));
if ~isnumeric(members) || ~isreal(X) || size(X,1) ~= 9 || size(X,2) < 2 ...
        || any(~isfinite(X(:))) || numel(y) ~= 2 || ~isreal(y) || any(~isfinite(y))
    error('hybrid_residual_correction:Input','Supply finite 9-by-N members and two observations.');
end
sf = X(1,:)-sum(X(2:5,:),1);
if any(X(:) < 0) || any(X(1,:) < 1) || any(sf < 0)
    error('hybrid_residual_correction:UnprojectedInput', ...
        'Project the physical members before calculating residual weights.');
end
c = option('ResidualDivisor',9);
alpha = option('ResidualESSFraction',.5);
jitterFraction = option('ResidualJitterCovarianceFraction',.05);
jitterFloor = option('ResidualJitterFloor',1e-10);
if ~isscalar(c) || ~isfinite(c) || c <= 0 ...
        || ~isscalar(alpha) || ~isfinite(alpha) || alpha <= 0 || alpha > 1 ...
        || ~isscalar(jitterFraction) || ~isfinite(jitterFraction) || jitterFraction < 0 ...
        || ~isscalar(jitterFloor) || ~isfinite(jitterFloor) || jitterFloor < 0
    error('hybrid_residual_correction:Settings','Require positive c, ESS fraction in (0,1], and nonnegative jitter settings.');
end
n = size(X,2); residual = y-X(4:5,:);
scale = std(residual(:),0)/c;
scaleFloorUsed = ~isfinite(scale) || scale <= 0;
if scaleFloorUsed, scale = 1e-6; end
logScores = -.5*sum((residual/scale).^2,1);
if any(~isfinite(logScores))
    error('hybrid_residual_correction:ResidualScale', ...
        'Squared scalar residual scores overflowed; inspect the ensemble and residual scale.');
end
weights = exp(logScores-max(logScores)); weights = weights/sum(weights);
% Include the common normal-density factor solely to audit old underflow.
legacyScores = exp(logScores-log(scale)-.5*log(2*pi));
legacySum = sum(legacyScores);
legacyFallback = ~isfinite(legacySum) || legacySum <= 0;
if legacyFallback, legacyWeights = ones(1,n)/n;
else, legacyWeights = legacyScores/legacySum; end
ess = 1/sum(weights.^2); parents = 1:n;
resampled = ess < alpha*n;
analyzed = X; jitterCovariance = zeros(4); jitterMean = zeros(4,1);
if resampled
    A = X(6:9,:)-mean(X(6:9,:),2);
    parameterCov = A*A'/(n-1); parameterCov = (parameterCov+parameterCov')/2;
    jitterCovariance = jitterFraction*parameterCov+jitterFloor*eye(4);
    cumulative = cumsum(weights); cumulative(end) = 1;
    positions = (rand()+(0:n-1))/n; component = 1;
    for member = 1:n
        while component < n && positions(member) >= cumulative(component)
            component = component+1;
        end
        parents(member) = component;
    end
    analyzed = X(:,parents);
    [jitterFactor,flag] = chol(jitterCovariance,'lower');
    if flag ~= 0
        [U,D] = eig((jitterCovariance+jitterCovariance')/2,'vector');
        tolerance = 100*eps(max(1,norm(jitterCovariance,2)));
        if any(~isfinite(D)) || min(D) < -tolerance
            error('hybrid_residual_correction:JitterCovariance','Parameter jitter covariance is not positive semidefinite.');
        end
        jitterFactor = U.*sqrt(max(D',0));
    end
    jitter = jitterFactor*randn(4,n);
    analyzed(6:9,:) = analyzed(6:9,:)+jitter;
    jitterMean = mean(jitter,2);
end
[analyzed,projection] = project_epidemic_state(analyzed);
diagnostics = struct('ESS',ess,'TargetESS',alpha*n, ...
    'ResamplingPerformed',resampled,'UniqueParents',numel(unique(parents)), ...
    'ResidualScale',scale,'ResidualScaleFloorUsed',scaleFloorUsed, ...
    'ResidualDivisor',c,'ResidualESSFraction',alpha, ...
    'Weights',weights,'ParentIndices',parents, ...
    'ZeroNormalizedWeights',nnz(weights == 0), ...
    'LegacyUnderflowUniformFallbackWouldTrigger',legacyFallback, ...
    'LegacyWeightMaximumAbsoluteDifference',max(abs(weights-legacyWeights)), ...
    'LogStabilizedWeights',true,'JitterCovariance',jitterCovariance, ...
    'JitterSampleMean',jitterMean,'JitterSampleMeanCentered',false, ...
    'JitterParameterRows',6:9,'CorrectedMembers',projection.corrected_count, ...
    'Projection',projection,'ReusesCurrentObservation',true, ...
    'PosteriorEquivalent',false, ...
    'AnalysisMethod','Empirical scalar residual weighting after an existing observation update');
    function value = option(name,default)
        if isfield(options,name), value = options.(name); else, value = default; end
    end
end
