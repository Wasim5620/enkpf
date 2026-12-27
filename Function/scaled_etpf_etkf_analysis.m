function [analyzed, diagnostics] = scaled_etpf_etkf_analysis( ...
    members, y, observationCov, options)
%SCALED_ETPF_ETKF_ANALYSIS Scaled PF-first ETPF-ETKF with parameter jitter.
% Implements the transport/ETKF likelihood split of Chustagulprom, Reich &
% Reinhardt (2016), equations (25)-(40), using an exact transportation LP.
% CoordinateScales must be fixed from a declared prior/training-only design.
% Infinite scales omit coordinates from the transport metric. This function
% does not infer scales from observations or tune settings to held-out data.
%
% Physical augmented coordinates: [N,S,I,Q,R,beta,beta_f,mu_f,I0].
% Defaults: TargetESSFraction=.5, RejuvenationBeta=.2, and
% RejuvenationMode='parameters'. The latter changes equation (40) by adding
% its prior-anomaly noise only to rows 6:9. Rows 1:5, including their mean
% and covariance, are exactly unchanged by this added noise. Rejuvenation
% in parameter rows has zero ensemble mean. Mode 'all' supplies the old
% whole-vector comparator; 'none' disables rejuvenation.
% No physical projection is applied inside this algebraic function. The
% caller must project physical coordinates after analysis. Projection can
% change moments and must be recorded separately.
if nargin < 4 || isempty(options), options = struct(); end
if ~isstruct(options) || ~isscalar(options)
    error('scaled_etpf_etkf_analysis:Options','options must be a scalar structure.');
end
X = double(members); y = double(y(:)); R = double(observationCov);
if ~isnumeric(members) || ~isreal(X) || size(X,1) ~= 9 || size(X,2) < 2 ...
        || any(~isfinite(X(:))) || numel(y) ~= 2 || ~isreal(y) ...
        || any(~isfinite(y)) || ~isequal(size(R),[2,2]) || ~isreal(R) ...
        || any(~isfinite(R(:)))
    error('scaled_etpf_etkf_analysis:Input', ...
        'Supply finite 9-by-N physical augmented members, two observations, and 2-by-2 R.');
end
if ~isfield(options,'CoordinateScales')
    error('scaled_etpf_etkf_analysis:CoordinateScales', ...
        'Supply nine fixed prior/training-only CoordinateScales; scales are not estimated from current observations.');
end
coordinateScales = double(options.CoordinateScales(:));
if numel(coordinateScales) ~= 9 || ~isreal(coordinateScales) ...
        || any(isnan(coordinateScales)) || any(coordinateScales <= 0)
    error('scaled_etpf_etkf_analysis:CoordinateScales','CoordinateScales must contain nine positive values (Inf omits a coordinate).');
end
targetFraction = option('TargetESSFraction',.5);
beta = option('RejuvenationBeta',.2);
mode = lower(string(option('RejuvenationMode','parameters')));
if ~isscalar(targetFraction) || ~isfinite(targetFraction) ...
        || targetFraction <= 0 || targetFraction > 1 ...
        || ~isscalar(beta) || ~isfinite(beta) || beta < 0 ...
        || ~isscalar(mode) || ~any(mode == ["parameters","all","none"])
    error('scaled_etpf_etkf_analysis:Settings', ...
        'TargetESSFraction must be in (0,1], beta nonnegative, and mode parameters/all/none.');
end
R = (R+R')/2; [L,flag] = chol(R,'lower');
if flag ~= 0
    error('scaled_etpf_etkf_analysis:ObservationCovariance','Observation covariance must be positive definite.');
end
n = size(X,2); priorAnomalies = X-mean(X,2);
q = sum((L\(y-X(4:5,:))).^2,1);
if any(~isfinite(q))
    error('scaled_etpf_etkf_analysis:Residual','Whitened squared residuals overflowed; inspect coordinate scaling.');
end
target = targetFraction*n;
if ess_at(1) >= target
    pfPower = 1;
else
    lo = 0; hi = 1;
    for iteration = 1:45
        midpoint = (lo+hi)/2;
        if ess_at(midpoint) >= target, lo = midpoint; else, hi = midpoint; end
    end
    pfPower = lo;
end
weights = weights_at(pfPower);
if pfPower <= 1e-12
    transform = eye(n); transported = X;
    massError = 0; transportCost = 0; lpIterations = 0;
else
    costMatrix = zeros(n,n);
    for row = 1:9
        differences = (X(row,:)'-X(row,:))/coordinateScales(row);
        costMatrix = costMatrix+differences.^2;
    end
    if any(~isfinite(costMatrix(:)))
        error('scaled_etpf_etkf_analysis:Cost','Nonfinite scaled transportation costs.');
    end
    costScale = max(costMatrix,[],'all');
    if costScale == 0
        transform = repmat(weights(:),1,n); transported = X*transform;
        massError = 0; transportCost = 0; lpIterations = 0;
    else
        costs = costMatrix(:)/costScale;
        Arow = kron(sparse(ones(1,n)),speye(n));
        Acol = kron(speye(n),sparse(ones(1,n)));
        Aeq = [Arow;Acol(1:n-1,:)]; beq = [n*weights(:);ones(n-1,1)];
        lpOptions = optimoptions('linprog','Display','none', ...
            'Algorithm','dual-simplex-highs','ConstraintTolerance',1e-9, ...
            'OptimalityTolerance',1e-9);
        [solution,~,exitflag,output] = linprog( ...
            costs,[],[],Aeq,beq,zeros(n*n,1),[],lpOptions);
        if exitflag <= 0 || isempty(solution) || any(~isfinite(solution))
            error('scaled_etpf_etkf_analysis:TransportSolve','Transport LP failed: %s',output.message);
        end
        transform = reshape(solution,n,n);
        massError = max([max(abs(sum(transform,2)-n*weights(:))), ...
            max(abs(sum(transform,1)-1)),max(-transform,[],'all')]);
        if massError > 1e-6
            error('scaled_etpf_etkf_analysis:TransportMass','Transport mass residual %g exceeds tolerance.',massError);
        end
        transported = X*transform;
        transportCost = sum(costMatrix.*transform,'all');
        lpIterations = output.iterations;
    end
end
[analyzed,etkf] = hybrid_etkf_analysis(transported,y,R,1-pfPower);
stateBeforeJitter = analyzed(1:5,:);
if beta > 0 && mode ~= "none"
    noise = randn(n,n); noise = noise-mean(noise,2);
    if mode == "parameters"
        analyzed(6:9,:) = analyzed(6:9,:)+ ...
            beta/sqrt(n-1)*priorAnomalies(6:9,:)*noise;
    else
        analyzed = analyzed+beta/sqrt(n-1)*priorAnomalies*noise;
    end
end
if any(~isfinite(analyzed(:)))
    error('scaled_etpf_etkf_analysis:Analysis','Nonfinite transport/ETKF analysis.');
end
diagnostics = struct('PFPower',pfPower,'ESS',1/sum(weights.^2), ...
    'TargetESS',target,'TargetESSReached',1/sum(weights.^2) >= target-10*eps(n), ...
    'TransportMassError',massError,'TransportCost',transportCost, ...
    'LPIterations',lpIterations,'Weights',weights,'Transform',transform, ...
    'RejuvenationBeta',beta,'RejuvenationMode',char(mode), ...
    'PhysicalMeanBeforeJitter',mean(stateBeforeJitter,2), ...
    'PhysicalMeanAfterJitter',mean(analyzed(1:5,:),2), ...
    'NegativeObservedMembersBeforeJitter',sum(stateBeforeJitter(4:5,:) < 0,2), ...
    'NegativeObservedMembersAfterJitter',sum(analyzed(4:5,:) < 0,2), ...
    'StateJitterMaximumAbsoluteChange',max(abs(analyzed(1:5,:)-stateBeforeJitter),[],'all'), ...
    'StateMomentsPreservedByJitter',mode ~= "all" || beta == 0, ...
    'CoordinateScales',coordinateScales,'RemainingETKF',etkf, ...
    'LikelihoodPowerTotal',pfPower+(1-pfPower), ...
    'PhysicalProjectionApplied',false, ...
    'AnalysisMethod','Scaled PF-first ETPF-ETKF with declared rejuvenation mode', ...
    'Reference','Chustagulprom, Reich and Reinhardt (2016), equations (25)-(40)', ...
    'ParameterOnlyRejuvenationIsModification',mode == "parameters");
    function value = option(name,default)
        if isfield(options,name), value = options.(name); else, value = default; end
    end
    function w = weights_at(power)
        logWeights = -.5*power*q;
        w = exp(logWeights-max(logWeights)); w = w/sum(w);
    end
    function value = ess_at(power)
        w = weights_at(power); value = 1/sum(w.^2);
    end
end
