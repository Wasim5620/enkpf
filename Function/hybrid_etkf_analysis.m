function [analyzed, diagnostics] = hybrid_etkf_analysis(members, y, observationCov, power)
%HYBRID_ETKF_ANALYSIS Symmetric ETKF for a fractional Gaussian likelihood.
% Coordinates are [N,S,I,Q,R,beta,beta_f,mu_f,I0]; H selects Q,R.
% No positivity projection or rejuvenation is applied here. This is the
% equation-level ETKF used after the PF-first transport update, following
% Chustagulprom, Reich & Reinhardt (2016), equations (25)-(28).
if nargin < 4, power = 1; end
X = double(members); y = double(y(:)); R = double(observationCov);
if ~isnumeric(members) || ~isreal(X) || size(X,1) ~= 9 || size(X,2) < 2 ...
        || any(~isfinite(X(:))) || numel(y) ~= 2 || ~isreal(y) ...
        || any(~isfinite(y)) || ~isequal(size(R),[2,2]) || ~isreal(R) ...
        || any(~isfinite(R(:))) || ~isscalar(power) || ~isfinite(power) ...
        || power < 0 || power > 1
    error('hybrid_etkf_analysis:Input', ...
        'Supply finite 9-by-N members, two observations, SPD 2-by-2 R, and power in [0,1].');
end
R = (R+R')/2; [L,flag] = chol(R,'lower');
if flag ~= 0
    error('hybrid_etkf_analysis:ObservationCovariance','Observation covariance must be positive definite.');
end
n = size(X,2);
if power == 0
    analyzed = X;
    diagnostics = struct('MinimumEigenvalue',1,'MeanWeights',zeros(n,1), ...
        'Transform',eye(n),'LikelihoodPower',0);
    return;
end
A = X-mean(X,2); W = L\A(4:5,:);
C = eye(n)+power/(n-1)*(W'*W); C = (C+C')/2;
[U,D] = eig(C,'vector');
if any(~isfinite(D)) || min(D) <= 0
    error('hybrid_etkf_analysis:Covariance','ETKF square-root eigenvalues must be finite and positive.');
end
transform = (U.*(D'.^(-.5)))*U'; transform = (transform+transform')/2;
innovation = y-mean(X(4:5,:),2);
rhs = power/(n-1)*(W'*(L\innovation)); meanWeights = C\rhs;
analyzed = mean(X,2)+A*meanWeights+A*transform;
if any(~isfinite(analyzed(:)))
    error('hybrid_etkf_analysis:Analysis','Nonfinite ETKF analysis; inspect ensemble and observation scaling.');
end
diagnostics = struct('MinimumEigenvalue',min(D),'MeanWeights',meanWeights, ...
    'Transform',transform,'LikelihoodPower',power);
end
