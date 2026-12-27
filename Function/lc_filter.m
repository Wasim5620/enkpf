function result=lc_filter(z,Q,V,x0,p,n,method,protocol)
%LC_FILTER Literature square-root/transport analyses with same forecast model.
T=size(z,2); [members,initial]=initialize_epidemic_ensemble(x0,p,V,n);
diagnostics=epidemic_constraint_diagnostics(initial,T);
diagnostics.PFPower=nan(1,T); diagnostics.ESS=nan(1,T);
diagnostics.TransportMassError=zeros(1,T); diagnostics.TransportLPIterations=zeros(1,T);
means=zeros(2,T);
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
    if strcmp(method,'ETKF')
        members=lc_etkf_analysis(members,y,R,1);
    else
        beta=0; if strcmp(method,'ETPF_ETKF_beta02'), beta=.2; end
        [members,d]=lc_transport_analysis(members,y,R,protocol.ESSFraction,beta);
        diagnostics.PFPower(t)=d.PFPower; diagnostics.ESS(t)=d.ESS;
        diagnostics.TransportMassError(t)=d.TransportMassError;
        diagnostics.TransportLPIterations(t)=d.LPIterations;
    end
    [members,d]=project_epidemic_state(members);
    diagnostics.analysis_corrected_members(t)=d.corrected_count;
    means(:,t)=mean(members(4:5,:),2);
    diagnostics.minimum_Sf(t)=min(members(1,:)-sum(members(2:5,:),1));
    diagnostics.minimum_population(t)=min(members(1,:));
end
result=struct('TrainingMean',means,'OriginMembers',members,'Diagnostics',diagnostics);
end
