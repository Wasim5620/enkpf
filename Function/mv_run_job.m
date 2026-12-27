function completed = mv_run_job(job, protocol)
%MV_RUN_JOB One configuration/case/seed; test observations only enter scores.
cached=load(job.InputPath,'input'); input=cached.input; fit=input.Fit;
nTrain=input.TrainDays; zTrain=input.Observations(:,1:nTrain);
N=input.Population; Q0=zTrain(1,1); R0=zTrain(2,1);
x0fcn=@(p) [N,N-Q0-R0-p(4),p(4),Q0,R0];
h=@(x,p) x(:,4:5);
callerRNG=rng; restore=onCleanup(@() rng(callerRNG)); %#ok<NASGU>
rng(job.Seed,'twister'); clockStart=tic;
if strcmp(job.Setting.Rule,'EnKF')
    [~,trainingMean,~,~,~,origin,~,~,diagnostics]=enkfnew2026( ...
        zTrain,h,fit.ProcessCovariance,fit.ParameterCovariance,x0fcn, ...
        fit.Parameters,protocol.EnsembleSize,@modeleq,protocol.ObservationRelativeSD);
    filterResult=struct('TrainingMean',trainingMean,'OriginMembers',origin,'Diagnostics',diagnostics);
else
    filterResult=mv_filter(zTrain,h,fit.ProcessCovariance,fit.ParameterCovariance,x0fcn, ...
        fit.Parameters,protocol.EnsembleSize,@modeleq,protocol.ObservationRelativeSD,job.Setting);
end
solver=odeset('RelTol',protocol.ForecastRelTol,'AbsTol',protocol.ForecastAbsTol);
[forecastEnsemble,~,forecastDiagnostics]=forecast_epidemic_ensemble( ...
    filterResult.OriginMembers,protocol.ForecastHorizon,@modeleq,h,solver,nTrain-1);
forecastMean=mean(forecastEnsemble,3);
% The first use of held-out observations is the following score calculation.
truth=input.Observations(:,nTrain+(1:protocol.ForecastHorizon));
rows=cell(2,1); outcomes={'Q','R'};
for outcome=1:2
    trainRMSE=sqrt(mean((zTrain(outcome,:)-filterResult.TrainingMean(outcome,:)).^2));
    lambda=max(filterResult.TrainingMean(outcome,:),eps);
    fullNLL=sum(lambda-zTrain(outcome,:).*log(lambda)+gammaln(zTrain(outcome,:)+1));
    poissonCriterion=2*numel(fit.Parameters)+2*fullNLL;
    forecastRMSE=sqrt(mean((truth(outcome,:)-forecastMean(outcome,:)).^2));
    trainingRMS=max(sqrt(mean(zTrain(outcome,:).^2)),1);
    d=filterResult.Diagnostics;
    if isfield(d,'ESS'), meanESS=mean(d.ESS); else, meanESS=NaN; end
    if isfield(d,'resampled'), resampled=sum(d.resampled); else, resampled=0; end
    if isfield(d,'weight_underflow_uniform_fallback')
        fallbacks=sum(d.weight_underflow_uniform_fallback);
    else, fallbacks=0; end
    rows{outcome}=table(string(job.RunID),string(input.Country),1,string(job.Setting.ID), ...
        string(job.Setting.Rule),job.Setting.ResidualDivisor,job.Setting.ESSFraction, ...
        job.Seed,protocol.EnsembleSize,string(outcomes{outcome}),nTrain,protocol.ForecastHorizon, ...
        trainRMSE,poissonCriterion,fullNLL,forecastRMSE,trainingRMS,forecastRMSE/trainingRMS, ...
        meanESS,resampled,fallbacks,fit.OptimizerExitFlag, ...
        'VariableNames',{'RunID','Country','Wave','Configuration','Rule','ResidualDivisor', ...
        'ESSFraction','Seed','EnsembleSize','Outcome','TrainDays','ForecastDays', ...
        'FittedRMSE','FullPoissonCriterion','FullPoissonNLL','ForecastRMSE14', ...
        'TrainingRMS','ForecastNRMSE14','MeanESS','ResampledDates','UniformFallbackDates', ...
        'InitializerExitFlag'});
end
scores=vertcat(rows{:});
if any(~isfinite(scores{:,{'FittedRMSE','FullPoissonCriterion','ForecastRMSE14','ForecastNRMSE14'}}),'all')
    error('mv:Score','A nonfinite score must be recorded as a failed run.');
end
completed=struct('Job',job,'Scores',scores,'TrainingMean',filterResult.TrainingMean, ...
    'OriginMembers',filterResult.OriginMembers,'FilterDiagnostics',filterResult.Diagnostics, ...
    'ForecastMean',forecastMean,'ForecastEnsemble',forecastEnsemble, ...
    'ForecastDiagnostics',forecastDiagnostics,'ElapsedSeconds',toc(clockStart), ...
    'InitializerExitFlag',fit.OptimizerExitFlag,'InitializerSHA256',input.CachedInitializerSHA256, ...
    'ProtocolID',protocol.ProtocolID,'ProtocolHash',protocol.ProtocolHash);
save(job.Checkpoint,'completed','-v7');
end
