function [analyzed, diagnostics] = residual_scaled_etpf_etkf_analysis( ...
    members, y, observationCov, options)
%RESIDUAL_SCALED_ETPF_ETKF_ANALYSIS Experimental transport/residual cascade.
% First apply scaled_etpf_etkf_analysis with parameter-only rejuvenation by
% default, then physical projection, then hybrid_residual_correction.
% The added residual stage reuses the current observation. This empirical
% cascade is NOT the published ETPF-ETKF and is NOT a posterior-equivalent
% or complementary-tempering update. All settings must be declared before
% evaluating held-out observations. Options are passed to the two helpers.
if nargin < 4 || isempty(options), options = struct(); end
[core,coreInfo] = scaled_etpf_etkf_analysis(members,y,observationCov,options);
[projected,preResidualProjection] = project_epidemic_state(core);
[analyzed,residualInfo] = hybrid_residual_correction(projected,y,options);
diagnostics = struct('Core',coreInfo,'Residual',residualInfo, ...
    'BeforeResidualProjection',preResidualProjection, ...
    'CorrectedMembers',preResidualProjection.corrected_count+residualInfo.CorrectedMembers, ...
    'ObservationUseCount',2,'ReusesCurrentObservation',true, ...
    'PosteriorEquivalent',false, ...
    'AnalysisMethod','Experimental scaled ETPF-ETKF plus empirical residual correction');
end
