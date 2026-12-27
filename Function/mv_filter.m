function result = mv_filter(z,y2fcn,Q,V,x0fcn,p,n,model,error1,setting)
%MV_FILTER Configurable, raw-coordinate copy of original enkfP_G update.
% c=9,alpha=.5,ResidualLegacy exactly retains original density/fallback rule.
% The original Functions_new files are not edited. All reported moments are
% unweighted after final projection/resampling, as in the original method.
p = abs(p(:)'); T = size(z,2); nObs=size(z,1); nParam=numel(p); nAug=5+nParam;
[members,initial] = initialize_epidemic_ensemble(x0fcn,p,V,n);
diagnostics = epidemic_constraint_diagnostics(initial,T);
diagnostics.ESS = nan(1,T);
diagnostics.unique_parents = n*ones(1,T);
diagnostics.weight_underflow_uniform_fallback = false(1,T);
diagnostics.resampled = false(1,T);
diagnostics.residual_scale = nan(1,T);
diagnostics.tempering_gamma = nan(1,T);
means=zeros(nObs,T);
for t=1:T
    if t>1
        if iscell(Q), processCov=Q{t}; else, processCov=Q; end
        w=mvnrnd(zeros(1,nAug),processCov,n)';
        for i=1:n
            members(:,i)=propagate_epidemic_state(model,[t-2,t-1],members(:,i),members(6:end,i));
        end
        [members,correction]=project_epidemic_state(members+w);
        diagnostics.prediction_corrected_members(t)=correction.corrected_count;
    end
    y=z(:,t); R=diag(max(error1*abs(y),1).^2);
    if strcmp(setting.Rule,'Tempered')
        opts=struct('HybridGammaGrid',setting.GammaGrid, ...
            'HybridTargetESSFraction',setting.TargetESSFraction);
        % Same raw coordinates as all other benchmark methods; the helper's
        % H-based Gaussian-mixture equations do not require log coordinates.
        [members,tempered]=tempered_enkpf_analysis(members,y,R,opts);
        diagnostics.ESS(t)=tempered.ESS;
        diagnostics.unique_parents(t)=tempered.UniqueParents;
        diagnostics.resampled(t)=tempered.ResamplingPerformed;
        diagnostics.tempering_gamma(t)=tempered.Gamma;
    else
        if trace(cov(members(6:end,:)'))<1e-6
            members(6:end,:)=members(6:end,:)+1e-4*randn(nParam,n);
            [members,correction]=project_epidemic_state(members);
            diagnostics.prediction_corrected_members(t)= ...
                diagnostics.prediction_corrected_members(t)+correction.corrected_count;
        end
        v=mvnrnd(zeros(1,nObs),R,n)';
        Rek=v*v'/(n-1);
        predicted=observe(members,y2fcn,nObs);
        Ex=members-mean(members,2); Ey=predicted-mean(predicted,2);
        Pyy=Ey*Ey'/(n-1)+Rek; Pyy=(Pyy+Pyy')/2;
        if rcond(Pyy)<1e-12, Pyy=Pyy+max(1e-8,1e-6*norm(Pyy,'fro'))*eye(nObs); end
        Pxy=Ex*Ey'/(n-1); [L,flag]=chol(Pyy);
        if flag==0, gain=(Pxy/L)/L'; else, gain=Pxy*pinv(Pyy,1e-12); end
        [members,correction]=project_epidemic_state(members+gain*(y+v-predicted));
        diagnostics.analysis_corrected_members(t)=correction.corrected_count;
        predicted=observe(members,y2fcn,nObs); residual=y-predicted;
        if strcmp(setting.Rule,'GaussianLikelihood')
            whitening=chol(R,'lower')\residual;
            logWeights=-.5*sum(whitening.^2,1);
            weights=stable_weights(logWeights);
        else
            scale=std(residual(:))/setting.ResidualDivisor;
            if ~isfinite(scale) || scale<=0, scale=1e-6; end
            diagnostics.residual_scale(t)=scale;
            if strcmp(setting.Rule,'ResidualStable')
                logWeights=-.5*(vecnorm(residual,2,1)/scale).^2;
                weights=stable_weights(logWeights);
            else
                weights=normpdf(vecnorm(residual,2,1),0,scale);
                if ~isfinite(sum(weights)) || sum(weights)<=0
                    weights=ones(1,n)/n;
                    diagnostics.weight_underflow_uniform_fallback(t)=true;
                else
                    weights=weights/sum(weights);
                end
            end
        end
        diagnostics.ESS(t)=1/sum(weights.^2);
        if diagnostics.ESS(t)<setting.ESSFraction*n
            C=cov(members(6:end,:)'); C=(C+C')/2;
            edges=[0,cumsum(weights)]; edges(end)=1.0000001;
            indices=discretize((rand()+(0:n-1))/n,edges);
            diagnostics.unique_parents(t)=numel(unique(indices));
            diagnostics.resampled(t)=true;
            members=members(:,indices);
            jitter=mvnrnd(zeros(1,nParam),.05*C+1e-10*eye(nParam),n)';
            members(6:end,:)=members(6:end,:)+jitter;
        end
    end
    [members,correction]=project_epidemic_state(members);
    diagnostics.resampling_corrected_members(t)=correction.corrected_count;
    means(:,t)=mean(observe(members,y2fcn,nObs),2);
    diagnostics.minimum_Sf(t)=min(members(1,:)-sum(members(2:5,:),1));
    diagnostics.minimum_population(t)=min(members(1,:));
end
result=struct('TrainingMean',means,'OriginMembers',members,'Diagnostics',diagnostics);
end

function values=observe(members,h,nObs)
values=zeros(nObs,size(members,2));
for i=1:size(members,2), values(:,i)=h(members(1:5,i)',members(6:end,i)'); end
end

function weights=stable_weights(logWeights)
if any(~isfinite(logWeights))
    error('mv:NonfiniteLogWeight','A nonfinite log score is a numerical failure; it is not silently replaced by uniform weights.');
end
weights=exp(logWeights-max(logWeights)); weights=weights/sum(weights);
end
