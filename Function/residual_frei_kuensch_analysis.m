function [analyzed, diagnostics] = residual_frei_kuensch_analysis( ...
    members, y, observationCov, options)
%RESIDUAL_FREI_KUENSCH_ANALYSIS Experimental tempered/residual cascade.
% Apply the existing tempered_enkpf_analysis unchanged, project physical
% coordinates, then apply hybrid_residual_correction. Inputs here use the
% physical augmented coordinates [N,S,I,Q,R,beta,beta_f,mu_f,I0]; the base
% tempered update is affine in these coordinates and performs no log/exp.
% This empirical additional residual stage REUSES the observation after the
% base likelihood powers sum to one. It is NOT the Frei-Kuensch algorithm
% and is NOT claimed to preserve the Bayesian posterior.
%
% Base options: HybridGammaGrid and HybridTargetESSFraction. For consistent
% new-run declarations TargetESSFraction also sets HybridTargetESSFraction
% unless the latter is provided. Residual options are described in
% hybrid_residual_correction. Final physical projection is recorded.
if nargin < 4 || isempty(options), options = struct(); end
if ~isstruct(options) || ~isscalar(options)
    error('residual_frei_kuensch_analysis:Options','options must be a scalar structure.');
end
coreOptions = options;
if ~isfield(coreOptions,'HybridTargetESSFraction') && isfield(options,'TargetESSFraction')
    coreOptions.HybridTargetESSFraction = options.TargetESSFraction;
end
[core,coreInfo] = tempered_enkpf_analysis(members,y,observationCov,coreOptions);
% The base helper records NaN for gamma-grid entries it did not evaluate.
% Preserve that meaning explicitly, with finite numeric values and a mask.
coreInfo.GammaGridESSEvaluated = isfinite(coreInfo.GammaGridESS);
coreInfo.GammaGridESS(~coreInfo.GammaGridESSEvaluated) = 0;
[projected,preResidualProjection] = project_epidemic_state(core);
[analyzed,residualInfo] = hybrid_residual_correction(projected,y,options);
diagnostics = struct('Core',coreInfo,'Residual',residualInfo, ...
    'BeforeResidualProjection',preResidualProjection, ...
    'CorrectedMembers',preResidualProjection.corrected_count+residualInfo.CorrectedMembers, ...
    'ObservationUseCount',2,'ReusesCurrentObservation',true, ...
    'PosteriorEquivalent',false, ...
    'AnalysisMethod','Experimental Frei-Kuensch tempered update plus empirical residual correction');
end
