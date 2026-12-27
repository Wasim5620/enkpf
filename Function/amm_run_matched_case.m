function result=amm_run_matched_case(fit,zTrain,horizon,options,seed)
%AMM_RUN_MATCHED_CASE Controlled state/parameter filtering comparison.
% No future observations are accepted. The named residual hybrid is a
% harmonized heuristic, not the conventional tempered-likelihood EnKPF.
n=options.EnsembleSize; nt=size(zTrain,2); total=nt+horizon;
if size(zTrain,1)~=2 || any(~isfinite(zTrain),'all') || any(zTrain<0,'all')
    error('amm:TrainingObservations','Expected finite nonnegative 2-by-time data.');
end
stream=RandStream('mt19937ar','Seed',seed);
initNormal=randn(stream,4,n);
flowNormal=randn(stream,6,n,total);
rateNormal=randn(stream,3,n,total);
obsNormal=randn(stream,2,n,nt);
resampleU=rand(stream,1,nt);
jitterNormal=randn(stream,4,n,nt);
measurementNormal=randn(stream,2,horizon,n,options.MeasurementReplicates);
mixtureStream=RandStream('mt19937ar','Seed',seed+1000000);
mixtureNormal=randn(mixtureStream,4,n,nt);
C=(fit.info.logCovariance+fit.info.logCovariance')/2;
[V,D]=eig(C); factor=V*diag(sqrt(max(diag(D),0)));
logParameters=fit.info.logParameterMean(:)+factor*initNormal;
parameters=exp(min(max(logParameters,log(options.ParameterLower(:))), ...
    log(options.ParameterUpper(:))));
budget=fit.N-fit.Q0-fit.R0-parameters(4,:);
if isnan(fit.S0), susceptible=budget; else, susceptible=min(fit.S0,budget); end
initial=[repmat(fit.N,1,n);susceptible;parameters(4,:); ...
    repmat(fit.Q0,1,n);repmat(fit.R0,1,n);parameters];
initial=project_epidemic_state(initial);
result=struct();
for methodIndex=1:numel(options.Methods)
    method=options.Methods{methodIndex};
    X=initial; weights=ones(1,n)/n;
    trainingMean=zeros(2,nt); trainingStateMean=zeros(9,nt);
    latent=zeros(2,horizon,n);
    essHistory=zeros(1,nt); uniqueParents=n*ones(1,nt);
    gammaHistory=NaN(1,nt); resampled=false(1,nt);
    projectionCount=0; boundCount=0; rejectedSteps=0; roundoffRepairs=0; fallbackCount=0;
    minSf=inf; maxSfViolation=0; minComponent=inf;
    for k=1:total
        if k>1
            [X,pd]=amm_propagate_members(X,1,options.TimeStep);
            rejectedSteps=rejectedSteps+pd.rejected_steps;
            roundoffRepairs=roundoffRepairs+pd.roundoff_stage_repairs;
            projectionCount=projectionCount+pd.initial_projection_count+pd.final_projection_count;
            X=transition_noise(X,flowNormal(:,:,k),rateNormal(:,:,k),options);
            [X,nd,bc]=constrain(X,options,false);
            projectionCount=projectionCount+nd; boundCount=boundCount+bc;
        end
        if k<=nt
            y=zTrain(:,k); sd=max(options.ObservationRelativeSD*abs(y),1);
            R=diag(sd.^2);
            if strcmp(method,'PF')
                residual=(y-X(4:5,:))./sd;
                lw=log(max(weights,realmin))-.5*sum(residual.^2,1);
                weights=normalize_log_weights(lw);
                ess=1/sum(weights.^2);
                if ess<n/2
                    parents=systematic(weights,resampleU(k));
                    X=X(:,parents); weights=ones(1,n)/n;
                    uniqueParents(k)=numel(unique(parents)); resampled(k)=true;
                end
            elseif strcmp(method,'LegacyOperatorSensitivity')
                % Post-primary implementation sensitivity, not a literal
                % rerun: common bounded initializer/transition law retained.
                if trace(cov(X(6:9,:)'))<1e-6
                    X(6:9,:)=X(6:9,:)+1e-4*jitterNormal(:,:,k);
                    [X,nd,bc]=constrain(X,options,false);
                    projectionCount=projectionCount+nd; boundCount=boundCount+bc;
                end
                perturbation=sd.*obsNormal(:,:,k);
                A=X-mean(X,2); Y=X(4:5,:); B=Y-mean(Y,2);
                innov=B*B'/(n-1)+perturbation*perturbation'/(n-1);
                innov=(innov+innov')/2;
                if rcond(innov)<1e-12
                    innov=innov+max(1e-8,1e-6*norm(innov,'fro'))*eye(2);
                end
                gain=(A*B'/(n-1))/innov;
                [X,nd,bc]=constrain(X+gain*(y+perturbation-Y),options,false);
                projectionCount=projectionCount+nd; boundCount=boundCount+bc;
                residual=y-X(4:5,:); scoreScale=std(residual(:),0)/9;
                if ~isfinite(scoreScale) || scoreScale<=0, scoreScale=1e-6; end
                density=exp(-.5*sum(residual.^2,1)/scoreScale^2)/(sqrt(2*pi)*scoreScale);
                if ~isfinite(sum(density)) || sum(density)<=0
                    rw=ones(1,n)/n; fallbackCount=fallbackCount+1;
                else
                    rw=density/sum(density);
                end
                ess=1/sum(rw.^2);
                if ess<n/2
                    covariance=cov(X(6:9,:)');
                    jitterCov=.05*(covariance+covariance')/2+1e-10*eye(4);
                    [U,E]=eig(jitterCov);
                    parents=systematic(rw,resampleU(k)); X=X(:,parents);
                    X(6:9,:)=X(6:9,:)+U*diag(sqrt(max(diag(E),0)))*jitterNormal(:,:,k);
                    [X,nd,bc]=constrain(X,options,false);
                    projectionCount=projectionCount+nd; boundCount=boundCount+bc;
                    uniqueParents(k)=numel(unique(parents)); resampled(k)=true;
                end
            elseif strcmp(method,'TemperedEnKPF')
                Z=[X(1:5,:);log(X(6:9,:))];
                [Z,td]=amm_tempered_analysis(Z,y,R,options,resampleU(k),mixtureNormal(:,:,k));
                gammaHistory(k)=td.Gamma; ess=td.ESS;
                uniqueParents(k)=td.UniqueParents; resampled(k)=td.ResamplingPerformed;
                [X,nd,bc]=from_coordinates(Z,options,k==1);
                projectionCount=projectionCount+nd; boundCount=boundCount+bc;
            else
                Z=[X(1:5,:);log(X(6:9,:))];
                A=Z-mean(Z,2); Y=Z(4:5,:); B=Y-mean(Y,2);
                cross=A*B'/(n-1); innov=B*B'/(n-1)+R;
                gain=cross/((innov+innov')/2); gain(1,:)=0;
                Z=Z+gain*(y+sd.*obsNormal(:,:,k)-Y);
                [X,nd,bc]=from_coordinates(Z,options,k==1);
                projectionCount=projectionCount+nd; boundCount=boundCount+bc;
                ess=n;
                if ~strcmp(method,'EnKF')
                    residual=y-X(4:5,:);
                    scoreScale=max(std(residual(:),0)/9,sqrt(eps));
                    lw=-.5*sum(residual.^2,1)/(scoreScale^2);
                    residualWeights=normalize_log_weights(lw);
                    ess=1/sum(residualWeights.^2);
                    if ess<n/2
                        % Preserve the source algorithm's rejuvenation order:
                        % covariance is computed BEFORE ancestor selection.
                        lpBefore=log(X(6:9,:)); Aparam=lpBefore-mean(lpBefore,2);
                        jitterCov=.05*(Aparam*Aparam'/(n-1))+1e-10*eye(4);
                        if ~strcmp(method,'JitterGateControl')
                            parents=systematic(residualWeights,resampleU(k));
                            X=X(:,parents);
                            uniqueParents(k)=numel(unique(parents)); resampled(k)=true;
                        end
                        if ~strcmp(method,'HybridNoJitter')
                            lp=log(X(6:9,:));
                            [U,E]=eig((jitterCov+jitterCov')/2);
                            lp=lp+U*diag(sqrt(max(diag(E),0)))*jitterNormal(:,:,k);
                            X(6:9,:)=exp(min(max(lp,log(options.ParameterLower(:))), ...
                                log(options.ParameterUpper(:))));
                            [X,nd,bc]=constrain(X,options,k==1);
                            projectionCount=projectionCount+nd; boundCount=boundCount+bc;
                        end
                    end
                end
            end
            essHistory(k)=ess;
            trainingMean(:,k)=X(4:5,:)*weights';
            trainingStateMean(:,k)=X*weights';
            if k==nt, originMembers=X; end
        else
            latent(:,k-nt,:)=reshape(X(4:5,:),2,1,n);
        end
        sf=X(1,:)-sum(X(2:5,:),1);
        minSf=min(minSf,min(sf)); maxSfViolation=max(maxSfViolation,max(-sf));
        minComponent=min(minComponent,min(X(2:5,:),[],'all'));
    end
    % Conditional measurement replicates do not increase the number of
    % structural particles: each replicate retains its parent's weight/M.
    predictive=zeros(2,horizon,n*options.MeasurementReplicates);
    for rep=1:options.MeasurementReplicates
        noise=measurementNormal(:,:,:,rep);
        predicted=latent+max(options.ObservationRelativeSD*abs(latent),1).*noise;
        predictive(:,:,((rep-1)*n+1):(rep*n))=max(predicted,0);
    end
    result.(method)=struct('training_mean',trainingMean, ...
        'training_state_mean',trainingStateMean,'forecast_latent',latent, ...
        'forecast_predictive',predictive,'forecast_weights',weights, ...
        'predictive_weights',repmat(weights,1,options.MeasurementReplicates)/options.MeasurementReplicates, ...
        'origin_members',originMembers,'final_members',X,'diagnostics',struct('ESS',essHistory, ...
        'UniqueParents',uniqueParents,'Resampled',resampled,'Gamma',gammaHistory, ...
        'ProjectionCount',projectionCount,'BoundCount',boundCount, ...
        'RejectedODESteps',rejectedSteps,'RoundoffStageRepairs',roundoffRepairs,'MinimumSf',minSf, ...
        'UnderflowFallbacks',fallbackCount, ...
        'MaximumSfViolation',maxSfViolation,'MinimumComponent',minComponent));
end
end

function X=transition_noise(X,flowNormal,rateNormal,options)
N=X(1,:); S=X(2,:); I=X(3,:); Q=X(4,:); R=X(5,:);
Sf=max(N-S-I-Q-R,0); beta=X(6,:);
flows=[beta.*S.*I./N;.02*beta.*Sf.*I./N; ...
    X(7,:).*S.*(-expm1(-Q/1000));X(8,:).*Sf.*(S+R)./N;I/4;Q/14];
flowSD=min(options.FlowRelativeSD*abs(flows),options.MaximumFlowPopulationFraction*N);
transitions=[0,0,0,0,0,0;-1,0,-1,1,0,0;1,1,0,0,-1,0; ...
    0,0,0,0,1,-1;0,0,0,0,0,1];
X(1:5,:)=X(1:5,:)+transitions*(flowSD.*flowNormal);
lp=log(X(6:8,:))+options.LogRateRandomWalkSD*rateNormal;
X(6:8,:)=exp(min(max(lp,log(options.ParameterLower(1:3)')), ...
    log(options.ParameterUpper(1:3)')));
end

function [X,count,boundCount]=from_coordinates(Z,options,couple)
lp=Z(6:9,:);
if any(~isfinite(Z),'all'), error('amm:NonfiniteAnalysis','Nonfinite analysis coordinate.'); end
bounded=min(max(lp,log(options.ParameterLower(:))),log(options.ParameterUpper(:)));
boundCount=sum(any(bounded~=lp,1));
X=[Z(1:5,:);exp(bounded)];
[X,count,bc]=constrain(X,options,couple); boundCount=boundCount+bc;
end

function [X,count,boundCount]=constrain(X,options,couple)
before=X;
X(6:9,:)=min(max(X(6:9,:),options.ParameterLower(:)),options.ParameterUpper(:));
boundCount=sum(any(X(6:9,:)~=before(6:9,:),1));
if couple
    oldI=X(3,:); X(3,:)=X(9,:);
    X(2,:)=max(X(2,:)+oldI-X(3,:),0);
end
[X,d]=project_epidemic_state(X); count=d.corrected_count;
end

function w=normalize_log_weights(lw)
if any(~isfinite(lw)), error('amm:Weights','Nonfinite log score.'); end
w=exp(lw-max(lw)); w=w/sum(w);
end

function parents=systematic(w,u)
n=numel(w); c=cumsum(w); c(end)=1; p=(u+(0:n-1))/n;
parents=zeros(1,n); j=1;
for i=1:n
    while j<n && p(i)>=c(j), j=j+1; end
    parents(i)=j;
end
end
