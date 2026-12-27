function controls=eh_forecast_controls(input,p,country,design,wave)
%EH_FORECAST_CONTROLS Train-only static and persistence forecasts, no MC seeds.
nTrain=input.TrainDays;nTest=size(input.Observations,2)-nTrain;
z=input.Observations(:,1:nTrain);truth=input.Observations(:,nTrain+(1:nTest));
fit=input.Fit;origin=fit.StateTrajectory(end,:)';
odeOptions=odeset('RelTol',p.ForecastRelTol,'AbsTol',p.ForecastAbsTol);
[static,~,staticDiagnostics]=forecast_epidemic_ensemble(origin,nTest,@modeleq,@(x,theta)x(:,4:5),odeOptions,nTrain-1);
forecasts={reshape(static,2,nTest),repmat(z(:,end),1,nTest)};
names={'Static_LSM','Persistence'};rows=cell(2,1);jointRows=rows;
for m=1:2
    job=struct('ID',sprintf('%s_W%d_%s_%s',country,wave,design,names{m}), ...
        'Design',[design 'Control'],'Country',country,'Wave',wave,'Method',names{m},'Seed',NaN);
    [s14,j14]=eh_score(job,p,truth(:,1:14),forecasts{m}(:,1:14),[],[],z,'First14Days');
    [sFull,jFull]=eh_score(job,p,truth,forecasts{m},[],[],z,'FullHeldOut');
    rows{m}=[s14;sFull];jointRows{m}=[j14;jFull];
end
controls=struct('Country',country,'Scores',vertcat(rows{:}),'JointScores',vertcat(jointRows{:}), ...
    'StaticMean',forecasts{1},'PersistenceMean',forecasts{2},'StaticDiagnostics',staticDiagnostics);
controls.Scores.EnsembleSize(:)=1;controls.JointScores.EnsembleSize(:)=1;
end
