function result = new_hybrid_candidate_filter(z,Q,V,x0,parameters,n,method,protocol)
%NEW_HYBRID_CANDIDATE_FILTER Constrained Nov-2026 development candidates.
% This does not change the archived filters. All three candidates use the
% same initializer, process noise, observation covariance and physical domain
% as the expanded comparison. Only the declared analysis rule is changed.
T = size(z,2);
[members,initial] = initialize_epidemic_ensemble(x0,parameters,V,n);
diagnostics = epidemic_constraint_diagnostics(initial,T);
diagnostics.ESS = nan(1,T);
diagnostics.unique_parents = n*ones(1,T);
diagnostics.resampled = false(1,T);
diagnostics.residual_scale = nan(1,T);
diagnostics.weight_underflow_uniform_fallback = false(1,T);
diagnostics.legacy_weight_underflow_risk = false(1,T);
diagnostics.tempering_gamma = nan(1,T);
diagnostics.PFPower = nan(1,T);
diagnostics.TransportMassError = zeros(1,T);
diagnostics.TransportLPIterations = zeros(1,T);
diagnostics.core_observed_mean_before_jitter = nan(2,T);
diagnostics.core_observed_mean_after_jitter = nan(2,T);
diagnostics.core_observed_mean_after_projection = nan(2,T);
diagnostics.negative_observed_members_before_jitter = nan(2,T);
diagnostics.negative_observed_members_after_jitter = nan(2,T);
means = zeros(2,T); stateMean = zeros(9,T);
covariance = zeros(9,9,T); low = zeros(2,T); high = low;
options = struct('CoordinateScales',transport_scales(Q,V), ...
    'TargetESSFraction',protocol.ESSFraction, ...
    'RejuvenationBeta',protocol.RejuvenationBeta, ...
    'RejuvenationMode','parameters', ...
    'ResidualDivisor',protocol.ResidualDivisor, ...
    'ResidualESSFraction',protocol.ESSFraction, ...
    'ResidualJitterCovarianceFraction',.05, ...
    'ResidualJitterFloor',1e-10, ...
    'HybridGammaGrid',protocol.FKGrid, ...
    'HybridTargetESSFraction',protocol.ESSFraction);
for t = 1:T
    if t > 1
        if iscell(Q), C = Q{t}; else, C = Q; end
        noise = mvnrnd(zeros(1,9),C,n)';
        for i = 1:n
            members(:,i) = propagate_epidemic_state(@modeleq,[t-2,t-1], ...
                members(:,i),members(6:end,i));
        end
        [members,d] = project_epidemic_state(members+noise);
        diagnostics.prediction_corrected_members(t) = d.corrected_count;
    end
    y = z(:,t);
    R = diag(max(protocol.ObservationRelativeSD*abs(y),1).^2);
    switch method
        case 'Scaled_ParameterJitter'
            [members,a] = scaled_etpf_etkf_analysis(members,y,R,options);
            core = a;
        case 'Residual_Scaled_Transport'
            [members,a] = residual_scaled_etpf_etkf_analysis(members,y,R,options);
            core = a.Core;
        case 'Residual_Frei_Kuensch'
            [members,a] = residual_frei_kuensch_analysis(members,y,R,options);
            core = a.Core;
        otherwise
            error('newHybrid:Method','Unknown candidate %s.',method);
    end
    if isfield(core,'PFPower'), diagnostics.PFPower(t) = core.PFPower; end
    if isfield(core,'Gamma'), diagnostics.tempering_gamma(t) = core.Gamma; end
    if isfield(core,'ESS'), diagnostics.ESS(t) = core.ESS; end
    if isfield(core,'UniqueParents'), diagnostics.unique_parents(t) = core.UniqueParents; end
    if isfield(core,'ResamplingPerformed'), diagnostics.resampled(t) = core.ResamplingPerformed; end
    if isfield(core,'TransportMassError'), diagnostics.TransportMassError(t) = core.TransportMassError; end
    if isfield(core,'LPIterations'), diagnostics.TransportLPIterations(t) = core.LPIterations; end
    if isfield(core,'PhysicalMeanBeforeJitter')
        diagnostics.core_observed_mean_before_jitter(:,t) = core.PhysicalMeanBeforeJitter(4:5);
        diagnostics.core_observed_mean_after_jitter(:,t) = core.PhysicalMeanAfterJitter(4:5);
        diagnostics.negative_observed_members_before_jitter(:,t) = core.NegativeObservedMembersBeforeJitter;
        diagnostics.negative_observed_members_after_jitter(:,t) = core.NegativeObservedMembersAfterJitter;
    end
    if isfield(a,'Residual')
        residual = a.Residual;
        diagnostics.ESS(t) = residual.ESS;
        diagnostics.unique_parents(t) = residual.UniqueParents;
        diagnostics.resampled(t) = residual.ResamplingPerformed;
        diagnostics.residual_scale(t) = residual.ResidualScale;
        if isfield(residual,'LegacyUnderflowUniformFallbackWouldTrigger')
            diagnostics.legacy_weight_underflow_risk(t) = residual.LegacyUnderflowUniformFallbackWouldTrigger;
        end
    end
    % Wrappers may project before residual scoring as well as after jitter.
    % Count their explicitly reported corrections without inferring counts.
    if isfield(a,'CorrectedMembers')
        diagnostics.analysis_corrected_members(t) = a.CorrectedMembers;
    end
    [members,d] = project_epidemic_state(members);
    if strcmp(method,'Scaled_ParameterJitter')
        diagnostics.core_observed_mean_after_projection(:,t) = mean(members(4:5,:),2);
    end
    diagnostics.resampling_corrected_members(t) = d.corrected_count;
    means(:,t) = mean(members(4:5,:),2);
    stateMean(:,t) = mean(members,2);
    A = members-stateMean(:,t); covariance(:,:,t) = A*A'/(n-1);
    low(:,t) = prctile(members(4:5,:),2.5,2);
    high(:,t) = prctile(members(4:5,:),97.5,2);
    diagnostics.minimum_Sf(t) = min(members(1,:)-sum(members(2:5,:),1));
    diagnostics.minimum_population(t) = min(members(1,:));
end
result = struct('TrainingMean',means,'StateMean',stateMean, ...
    'StateCovariance',covariance,'TrainingLow',low,'TrainingHigh',high, ...
    'OriginMembers',members,'Diagnostics',diagnostics, ...
    'TransportScales',options.CoordinateScales,'AnalysisOptions',options);
end

function scales = transport_scales(Q,V)
% Same fixed input-derived scales as eh_transport_scales; no test values.
if iscell(Q), Q = Q{1}; end
q = max(diag(Q),0); v = max(diag(V),0);
scales = ones(9,1); scales(1) = Inf;
scales(2:5) = max(sqrt(q(2:5)+[v(4);v(4);0;0]),1);
scales(6:9) = max(sqrt(v),[1e-6;1e-6;1e-6;1]);
end
