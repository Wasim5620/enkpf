function result=eh_filter(z,Q,V,x0,p,n,method,protocol)
%EH_FILTER Instrumented reference updates; stored moments do not draw RNG.
h=@(x,theta)x(:,4:5);
if strcmp(method,'EnKF')
    [stateMean,means,~,covariance,~,members,history,~,diagnostics]= ...
        enkfnew2026(z,h,Q,V,x0,p,n,@modeleq,protocol.ObservationRelativeSD);
    T=size(z,2); low=zeros(2,T); high=low;
    for t=1:T
        low(:,t)=prctile(history(4:5,:,t),2.5,2);
        high(:,t)=prctile(history(4:5,:,t),97.5,2);
    end
    result=struct('TrainingMean',means,'StateMean',stateMean, ...
        'StateCovariance',covariance,'TrainingLow',low,'TrainingHigh',high, ...
        'OriginMembers',members,'Diagnostics',diagnostics);
    return;
end
T=size(z,2); [members,initial]=initialize_epidemic_ensemble(x0,p,V,n);
diagnostics=epidemic_constraint_diagnostics(initial,T);
diagnostics.ESS=nan(1,T); diagnostics.unique_parents=n*ones(1,T);
diagnostics.resampled=false(1,T); diagnostics.residual_scale=nan(1,T);
diagnostics.weight_underflow_uniform_fallback=false(1,T);
diagnostics.tempering_gamma=nan(1,T); diagnostics.PFPower=nan(1,T);
diagnostics.TransportMassError=zeros(1,T); diagnostics.TransportLPIterations=zeros(1,T);
means=zeros(2,T); stateMean=zeros(9,T); covariance=zeros(9,9,T);
low=zeros(2,T); high=low;
transportScales=ones(9,1);
if strcmp(method,'ETPF_ETKF_beta02_scaled'),transportScales=eh_transport_scales(Q,V);end
for t=1:T
    if t>1
        if iscell(Q), C=Q{t}; else, C=Q; end
        noise=mvnrnd(zeros(1,9),C,n)';
        for i=1:n
            members(:,i)=propagate_epidemic_state(@modeleq,[t-2,t-1],members(:,i),members(6:end,i));
        end
        [members,d]=project_epidemic_state(members+noise);
        diagnostics.prediction_corrected_members(t)=d.corrected_count;
    end
    y=z(:,t); R=diag(max(protocol.ObservationRelativeSD*abs(y),1).^2);
    switch method
        case 'Frei_Kuensch'
            opts=struct('HybridGammaGrid',protocol.FKGrid,'HybridTargetESSFraction',protocol.ESSFraction);
            [members,d]=tempered_enkpf_analysis(members,y,R,opts);
            diagnostics.ESS(t)=d.ESS; diagnostics.unique_parents(t)=d.UniqueParents;
            diagnostics.resampled(t)=d.ResamplingPerformed; diagnostics.tempering_gamma(t)=d.Gamma;
        case {'ETPF_ETKF_beta02_raw','ETPF_ETKF_beta02_scaled'}
            [members,d]=eh_transport_analysis(members,y,R,protocol.ESSFraction,protocol.RejuvenationBeta,transportScales);
            diagnostics.PFPower(t)=d.PFPower; diagnostics.ESS(t)=d.ESS;
            diagnostics.TransportMassError(t)=d.TransportMassError;
            diagnostics.TransportLPIterations(t)=d.LPIterations;
        case 'Residual_c9_a50'
            % Exact mv_filter ResidualLegacy operations, including sample Rek.
            if trace(cov(members(6:end,:)'))<1e-6
                members(6:end,:)=members(6:end,:)+1e-4*randn(4,n);
                [members,d]=project_epidemic_state(members);
                diagnostics.prediction_corrected_members(t)=diagnostics.prediction_corrected_members(t)+d.corrected_count;
            end
            v=mvnrnd(zeros(1,2),R,n)'; Rek=v*v'/(n-1);
            predicted=members(4:5,:); Ex=members-mean(members,2); Ey=predicted-mean(predicted,2);
            Pyy=Ey*Ey'/(n-1)+Rek; Pyy=(Pyy+Pyy')/2;
            if rcond(Pyy)<1e-12,Pyy=Pyy+max(1e-8,1e-6*norm(Pyy,'fro'))*eye(2);end
            Pxy=Ex*Ey'/(n-1);[L,flag]=chol(Pyy);
            if flag==0,gain=(Pxy/L)/L';else,gain=Pxy*pinv(Pyy,1e-12);end
            [members,d]=project_epidemic_state(members+gain*(y+v-predicted));
            diagnostics.analysis_corrected_members(t)=d.corrected_count;
            residual=y-members(4:5,:);scale=std(residual(:))/protocol.ResidualDivisor;
            if ~isfinite(scale)||scale<=0,scale=1e-6;end
            diagnostics.residual_scale(t)=scale;
            weights=normpdf(vecnorm(residual,2,1),0,scale);
            if ~isfinite(sum(weights))||sum(weights)<=0
                weights=ones(1,n)/n;diagnostics.weight_underflow_uniform_fallback(t)=true;
            else,weights=weights/sum(weights);end
            diagnostics.ESS(t)=1/sum(weights.^2);
            if diagnostics.ESS(t)<protocol.ESSFraction*n
                C=cov(members(6:end,:)');C=(C+C')/2;
                edges=[0,cumsum(weights)];edges(end)=1.0000001;
                indices=discretize((rand()+(0:n-1))/n,edges);
                diagnostics.unique_parents(t)=numel(unique(indices));diagnostics.resampled(t)=true;
                members=members(:,indices);
                jitter=mvnrnd(zeros(1,4),.05*C+1e-10*eye(4),n)';
                members(6:end,:)=members(6:end,:)+jitter;
            end
        otherwise,error('eh:Method','Unknown fixed protocol method %s.',method);
    end
    [members,d]=project_epidemic_state(members);
    diagnostics.resampling_corrected_members(t)=d.corrected_count;
    means(:,t)=mean(members(4:5,:),2);stateMean(:,t)=mean(members,2);
    A=members-stateMean(:,t);covariance(:,:,t)=A*A'/(n-1);
    low(:,t)=prctile(members(4:5,:),2.5,2);high(:,t)=prctile(members(4:5,:),97.5,2);
    diagnostics.minimum_Sf(t)=min(members(1,:)-sum(members(2:5,:),1));
    diagnostics.minimum_population(t)=min(members(1,:));
end
result=struct('TrainingMean',means,'StateMean',stateMean,'StateCovariance',covariance, ...
    'TrainingLow',low,'TrainingHigh',high,'OriginMembers',members,'Diagnostics',diagnostics, ...
    'TransportScales',transportScales);
end
