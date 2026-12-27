function completed=lc_run_job(job,p)
cached=load(job.InputPath,'input'); input=cached.input; fit=input.Fit;
z=input.Observations(:,1:input.TrainDays); nTrain=input.TrainDays; N=input.Population;
x0=@(theta)[N,N-z(1,1)-z(2,1)-theta(4),theta(4),z(1,1),z(2,1)]; h=@(x,theta)x(:,4:5);
rng(job.Seed,'twister'); timer=tic;
switch job.Method
    case 'EnKF'
        [~,means,~,~,~,members,~,~,d]=enkfnew2026(z,h,fit.ProcessCovariance,fit.ParameterCovariance,x0,fit.Parameters,p.EnsembleSize,@modeleq,p.ObservationRelativeSD);
        f=struct('TrainingMean',means,'OriginMembers',members,'Diagnostics',d);
    case {'Residual_c9_a50','Frei_Kuensch'}
        rule='ResidualLegacy'; if strcmp(job.Method,'Frei_Kuensch'),rule='Tempered';end
        setting=struct('Rule',rule,'ResidualDivisor',9,'ESSFraction',.5, ...
            'GammaGrid',p.FKGrid,'TargetESSFraction',.5);
        f=mv_filter(z,h,fit.ProcessCovariance,fit.ParameterCovariance,x0,fit.Parameters,p.EnsembleSize,@modeleq,p.ObservationRelativeSD,setting);
    otherwise
        f=lc_filter(z,fit.ProcessCovariance,fit.ParameterCovariance,x0,fit.Parameters,p.EnsembleSize,job.Method,p);
end
options=odeset('RelTol',p.ForecastRelTol,'AbsTol',p.ForecastAbsTol);
[Y,~,fd]=forecast_epidemic_ensemble(f.OriginMembers,p.Horizon,@modeleq,h,options,nTrain-1);
pred=mean(Y,3); truth=input.Observations(:,nTrain+(1:p.Horizon));
rows=cell(2,1); outcomes={'Q','R'};
for k=1:2
    rmse=sqrt(mean((z(k,:)-f.TrainingMean(k,:)).^2));
    lam=max(f.TrainingMean(k,:),eps); nll=sum(lam-z(k,:).*log(lam)+gammaln(z(k,:)+1));
    rmse14=sqrt(mean((truth(k,:)-pred(k,:)).^2)); scale=max(sqrt(mean(z(k,:).^2)),1);
    rows{k}=table(string(job.ID),string(job.Country),string(job.Method),job.Seed,p.EnsembleSize,string(outcomes{k}),nTrain,rmse,8+2*nll,rmse14,scale,rmse14/scale,fit.OptimizerExitFlag, ...
        'VariableNames',{'RunID','Country','Method','Seed','EnsembleSize','Outcome','TrainDays','FittedRMSE','FullPoissonCriterion','ForecastRMSE14','TrainingRMS','ForecastNRMSE14','InitializerExitFlag'});
end
scores=vertcat(rows{:}); if any(~isfinite(scores{:,8:12}),'all'),error('lc:Score','Nonfinite score.');end
completed=struct('Job',job,'Scores',scores,'Filter',f,'ForecastMean',pred,'ForecastDiagnostics',fd,'ElapsedSeconds',toc(timer),'ProtocolID',p.ID);
save(job.Checkpoint,'completed','-v7');
end
