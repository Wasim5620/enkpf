function [analyzed, diagnostics] = amm_tempered_analysis(X,y,R,options,resamplingUniform,mixtureNormal)
%AMM_TEMPERED_ANALYSIS Explicit-random-draw Frei--Kuensch reference update.
% Algebra is the same as Functions_new/tempered_enkpf_analysis.m, equations
% (3),(5)--(10), Algorithm 1 of Frei and Kuensch (2013), Biometrika 100,
% 781--800, https://arxiv.org/pdf/1208.0463. Only RNG access is replaced by
% supplied draws. X uses count states and four log parameters. Projection
% and declared parameter bounds are additional caller-side constraints.
if nargin < 4 || isempty(options), options=struct(); end
if ~isfield(options,'HybridGammaGrid')
    options.HybridGammaGrid=[.01,.05,.15,.30,.50,.70,.85,.95,.995,1];
end
if ~isfield(options,'HybridTargetESSFraction'), options.HybridTargetESSFraction=.5; end
n=size(X,2);
if size(X,1)~=9 || n<2 || any(~isfinite(X),'all') || numel(y)~=2 ...
        || ~isequal(size(R),[2,2]) || any(~isfinite(R),'all') ...
        || ~isscalar(resamplingUniform) || resamplingUniform<0 || resamplingUniform>=1 ...
        || size(mixtureNormal,2)~=n || any(~isfinite(mixtureNormal),'all')
    error('amm:TemperedInput','Invalid explicit-draw tempered reference inputs.');
end
y=y(:); R=(R+R')/2;
[L,flag]=chol(R,'lower');
if flag~=0, error('amm:ObservationCovariance','R must be positive definite.'); end
grid=unique([options.HybridGammaGrid(:)',1]);
if any(grid<=0 | grid>1) || options.HybridTargetESSFraction<=0 ...
        || options.HybridTargetESSFraction>1
    error('amm:TemperingOptions','Invalid gamma grid or target ESS.');
end
H=zeros(2,9); H(1,4)=1; H(2,5)=1;
A=X-mean(X,2); P=A*A'/(n-1); P=(P+P')/2;
P(1,:)=0; P(:,1)=0;
observedP=H*P*H'; observedP=(observedP+observedP')/2;
gridESS=NaN(size(grid));
for j=1:numel(grid)
    gamma=grid(j);
    gain=(gamma*P*H')/(gamma*observedP+R); gain(1,:)=0;
    proposalMeans=X+gain*(y-H*X);
    proposalFactor=gain*L/sqrt(gamma);
    proposalCov=proposalFactor*proposalFactor'; proposalCov=(proposalCov+proposalCov')/2;
    proposalCov(1,:)=0; proposalCov(:,1)=0;
    if gamma==1
        weights=ones(1,n)/n;
    else
        weightCov=H*proposalCov*H'+R/(1-gamma);
        weightCov=(weightCov+weightCov')/2;
        [weightFactor,flag]=chol(weightCov,'lower');
        if flag~=0, error('amm:TemperedWeightCovariance','Weight covariance is not positive definite.'); end
        residual=weightFactor\(y-H*proposalMeans);
        logWeights=-.5*sum(residual.^2,1);
        weights=exp(logWeights-max(logWeights)); weights=weights/sum(weights);
    end
    ess=1/sum(weights.^2); gridESS(j)=ess;
    if ess>=options.HybridTargetESSFraction*n-10*eps(n), break; end
end
if gamma==1
    componentMeans=proposalMeans;
    factor=proposalFactor;
else
    remainingCov=(1-gamma)*H*proposalCov*H'+R;
    remainingGain=((1-gamma)*proposalCov*H')/remainingCov; remainingGain(1,:)=0;
    componentMeans=proposalMeans+remainingGain*(y-H*proposalMeans);
    factor=[(eye(9)-remainingGain*H)*proposalFactor,remainingGain*L/sqrt(1-gamma)];
end
factor(1,:)=0;
if size(mixtureNormal,1)<size(factor,2)
    error('amm:TemperedDrawSize','Insufficient Gaussian coordinates for the mixture covariance factor.');
end
parents=systematic_parents(weights,resamplingUniform);
analyzed=componentMeans(:,parents)+factor*mixtureNormal(1:size(factor,2),:);
analyzed(1,:)=X(1,parents);
if any(~isfinite(analyzed),'all')
    error('amm:TemperedNonfinite','Tempered analysis is nonfinite.');
end
diagnostics=struct('ESS',ess,'Gamma',gamma,'UniqueParents',numel(unique(parents)), ...
    'ResamplingPerformed',any(abs(weights-1/n)>10*eps(1/n)), ...
    'Weights',weights,'ParentIndices',parents,'GammaGrid',grid,'GammaGridESS',gridESS, ...
    'ConditionalCovariance',factor*factor', ...
    'Reference','Frei and Kuensch (2013), equations (3),(5)-(10), Algorithm 1', ...
    'ExplicitRandomDraws',true,'LikelihoodPowerTotal',1);
end

function parents=systematic_parents(weights,u)
n=numel(weights); cumulative=cumsum(weights); cumulative(end)=1;
positions=(u+(0:n-1))/n; parents=zeros(1,n); component=1;
for i=1:n
    while component<n && positions(i)>=cumulative(component), component=component+1; end
    parents(i)=component;
end
end
