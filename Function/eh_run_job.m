function completed=eh_run_job(job,p)
%EH_RUN_JOB A whole matched fit or frozen-origin forecast with full audit data.
cached=load(job.InputPath,'input');input=cached.input;fit=input.Fit;
nTrain=input.TrainDays;z=input.Observations(:,1:nTrain);N=input.Population;
if isfield(fit,'InitialStateMode')&&strcmp(fit.InitialStateMode,'CappedArchivedSusceptible')
    x0=@(theta)[N,min(fit.InitialSusceptible,max(N-z(1,1)-z(2,1)-theta(4),0)),theta(4),z(1,1),z(2,1)];
elseif isfield(fit,'InitialStateMode')&&strcmp(fit.InitialStateMode,'FixedArchivedSusceptible')
    x0=@(theta)[N,fit.InitialSusceptible,theta(4),z(1,1),z(2,1)];
else
    x0=@(theta)[N,N-z(1,1)-z(2,1)-theta(4),theta(4),z(1,1),z(2,1)];
end
rng(job.Seed,'twister');timer=tic;
f=eh_filter(z,fit.ProcessCovariance,fit.ParameterCovariance,x0,fit.Parameters, ...
    p.EnsembleSize,job.Method,p);
[fitScores,fitJoint]=eh_score(job,p,z,f.TrainingMean,f.TrainingLow,f.TrainingHigh,z,'Fitted');
completed=struct('Job',job,'ProtocolID',p.ID,'FitScores',fitScores,'FitJointScores',fitJoint, ...
    'Filter',f,'Observations',input.Observations,'TrainDays',nTrain, ...
    'InitializerParameters',fit.Parameters,'InitializerExitFlag',fit.OptimizerExitFlag);
if isfield(input,'DateISO'),completed.DateISO=input.DateISO;
elseif isfield(input,'Dates'),completed.DateISO=cellstr(string(input.Dates,'yyyy-MM-dd'));end
if contains(job.Design,'Forecast')
    nTest=size(input.Observations,2)-nTrain;h=@(x,theta)x(:,4:5);
    options=odeset('RelTol',p.ForecastRelTol,'AbsTol',p.ForecastAbsTol);
    [Y,X,d]=forecast_epidemic_ensemble(f.OriginMembers,nTest,@modeleq,h,options,nTrain-1);
    meanForecast=mean(Y,3);lo=prctile(Y,2.5,3);hi=prctile(Y,97.5,3);
    truth=input.Observations(:,nTrain+(1:nTest));
    [score14,joint14]=eh_score(job,p,truth(:,1:14),meanForecast(:,1:14),lo(:,1:14),hi(:,1:14),z,'First14Days');
    [scoreFull,jointFull]=eh_score(job,p,truth,meanForecast,lo,hi,z,'FullHeldOut');
    completed.ForecastScores=[score14;scoreFull];completed.ForecastJointScores=[joint14;jointFull];
    completed.Forecast=struct('Mean',meanForecast,'Low',lo,'High',hi,'Ensemble',Y, ...
        'StateMean',mean(X,3),'Minimum',min(Y,[],3),'Maximum',max(Y,[],3),'Diagnostics',d);
end
completed.ElapsedSeconds=toc(timer);
save(job.Checkpoint,'completed','-v7');
end
