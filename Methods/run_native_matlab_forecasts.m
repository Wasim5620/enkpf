function run_native_matlab_forecasts(projectRoot, mode, selectedCountries)
%RUN_NATIVE_MATLAB_FORECASTS Native country algorithms, checkpointed exports.
% Modes: script_reproduction, peak_stability, fixed_origins, all, export_only.
% No old country script, result, manuscript or AMM benchmark is overwritten.
if nargin<1 || isempty(projectRoot)
    projectRoot = github_root();
end
if nargin<2, mode='all'; end
if nargin<3, selectedCountries={'Korea','Japan','Pakistan'}; end
projectRoot=char(projectRoot); mode=char(mode);
addpath(fullfile(projectRoot,'Function'));
addpath(fullfile(projectRoot,'Function'));
[protocol,countries]=native_forecast_config();
protocol.ParentProtocolID=protocol.ProtocolID;
protocol.ProtocolID='Github2026_RelocatedNativeForecasts_v1';
if ~all(ismember(string(selectedCountries),string({countries.Name})))
    error('native:Country','Use Korea, Japan or Pakistan.');
end
validModes={'script_reproduction','peak_stability','fixed_origins','all','export_only'};
if ~ismember(mode,validModes), error('native:Mode','Unknown mode %s.',mode); end
base=fullfile(projectRoot,'Results','Reproduction','Native_Forecasts');
resultDir=fullfile(base,'results');
if ~isfolder(resultDir), mkdir(resultDir); end
inventory=source_inventory(projectRoot,countries);
protocol.ImplementationHash=hash_text(jsonencode(inventory));
protocol.SourceInventory=inventory;
protocolPath=fullfile(base,'protocol.json');
write_json(protocolPath,protocol);
versions=fullfile(base,'protocol_versions');
if ~isfolder(versions), mkdir(versions); end
write_json(fullfile(versions,[protocol.ImplementationHash '.json']),protocol);
if strcmp(mode,'all') || strcmp(mode,'export_only')
    modes={'script_reproduction','peak_stability','fixed_origins'};
else
    modes={mode};
end
fprintf('\nNative MATLAB protocol %s | implementation %s\n', ...
    protocol.ProtocolID,protocol.ImplementationHash(1:12));
fprintf('Authentic filters; no stochastic post-cutoff dynamics; no test tuning.\n');
if ~strcmp(mode,'export_only') && license('test','Distrib_Computing_Toolbox') && isempty(gcp('nocreate'))
    parpool('Processes',min(8,feature('numcores')));
end
for mi=1:numel(modes)
    currentMode=modes{mi};
    output=fullfile(resultDir,currentMode);
    jobsDir=fullfile(output,'jobs');
    if ~isfolder(jobsDir), mkdir(jobsDir); end
    writetable(struct2table(inventory),fullfile(output,'Source_Inventory.csv'));
    write_json(fullfile(output,'Protocol.json'),protocol);
    [jobs,fitRequests]=build_jobs(projectRoot,countries,currentMode,protocol);
    if ~strcmp(mode,'export_only')
        prepare_initializers(projectRoot,countries,fitRequests,selectedCountries,protocol);
        pending=find(ismember(string({jobs.Country}),string(selectedCountries)));
        queue=parallel.pool.DataQueue;
        afterEach(queue,@(s) fprintf('%s\n',s));
        fprintf('\n%s: %d declared pairs; processing %d requested country jobs.\n', ...
            currentMode,numel(jobs),numel(pending));
        parfor j=1:numel(pending)
            job=jobs(pending(j));
            checkpoint=job_path(output,job,protocol);
            if isfile(checkpoint)
                send(queue,sprintf('Cached %s',job.RunID));
                continue;
            end
            tic;
            try
                run_one(projectRoot,output,job,protocol);
                send(queue,sprintf('Completed %s (%.1fs)',job.RunID,toc));
            catch errorInfo
                failure=struct('Identifier',errorInfo.identifier,'Reason',errorInfo.message, ...
                    'Stack',errorInfo.stack,'RunID',job.RunID,'Protocol',protocol);
                github_save_failure(strrep(checkpoint,'.mat','_FAILED.mat'),failure);
                send(queue,sprintf('FAILED %s: %s',job.RunID,errorInfo.message));
            end
        end
    end
    aggregate_mode(output,jobs,protocol);
end
fprintf('\nNative MATLAB outputs saved under %s\n',resultDir);
end

function inventory=source_inventory(root,countries)
relative={'Function/github_save_failure.m','Function/enkfnew2026.m','Function/enkfP_G.m', ...
 'Function/run_legacy_forecast_pair.m','Function/initialize_epidemic_ensemble.m', ...
 'Function/forecast_epidemic_ensemble.m','Function/propagate_epidemic_state.m', ...
 'Function/project_epidemic_state.m','Function/fit_legacy_forecast_covariance.m', ...
 'Function/sirCost_LSM.m','Function/MiniFisher1.m','Function/modeleq.m', ...
 'Function/epidemic_constraint_diagnostics.m', ...
 'Methods/run_native_matlab_forecasts.m', ...
 'Function/native_forecast_config.m', ...
 'Function/native_fit_initializer.m', ...
 'Function/native_forecast_exports.m', ...
 'Function/native_file_hash.m'};
for k=1:numel(countries)
    relative=[relative,{countries(k).ReferenceScript,['Data/Case_Data/' countries(k).DataFile]}]; %#ok<AGROW>
end
for k=1:numel(relative)
    inputRoot = root; if startsWith(relative{k},'Data/'), inputRoot = github_inputs_root(); end
    inventory(k)=struct('Path',relative{k},'SHA256',native_file_hash(fullfile(inputRoot,relative{k}))); %#ok<AGROW>
end
end

function value=hash_text(text)
engine=java.security.MessageDigest.getInstance('SHA-256');
engine.update(unicode2native(text,'UTF-8'));
value=lower(reshape(dec2hex(typecast(engine.digest(),'uint8'),2)',1,[]));
end

function write_json(path,value)
file=fopen(path,'w');
if file<0, error('native:Write','Cannot write %s.',path); end
closer=onCleanup(@() fclose(file)); %#ok<NASGU>
fwrite(file,jsonencode(value,PrettyPrint=true),'char');
end

function [jobs,requests]=build_jobs(root,countries,mode,protocol)
jobParts={}; requestParts={};
for ci=1:numel(countries)
    country=countries(ci);
    data=readtable(fullfile(github_inputs_root(),'Data','Case_Data',country.DataFile));
    if strcmp(mode,'fixed_origins'), waves=1:3; else, waves=1; end
    for wave=waves
        range=country.WaveRows(wave,1):country.WaveRows(wave,2);
        z=[data.Active_cases(range),data.(country.RecoveredColumn)(range)]';
        dates=data.date(range);
        if ~isdatetime(dates)
            if isnumeric(dates), dates=datetime(dates,'ConvertFrom','excel'); else, dates=datetime(dates); end
        end
        dates=dates(:);
        dates.Format='yyyy-MM-dd';
        if any(~isfinite(z),'all') || any(z<0,'all') || any(isnat(dates)) || any(days(diff(dates))~=1)
            error('native:Data','Finite nonnegative daily Q/R data required for %s wave %d.',country.Name,wave);
        end
        if strcmp(mode,'fixed_origins')
            cutoffs=round(protocol.TrainingFractions*size(z,2));
            labels=compose('Fraction_%02d',round(100*protocol.TrainingFractions));
            type='FixedFraction';
        else
            if strcmp(country.Name,'Korea')
                [~,locations]=findpeaks(z(1,:),'MinPeakProminence',300);
                if numel(locations)<2, error('native:Peak','Korea requires two declared peaks.'); end
                cutoffs=locations(2); labels="Peak2_Cutoff";
            else
                [~,cutoffs]=max(z(1,:)); labels="Peak_Cutoff";
            end
            type='RetrospectivePeak';
        end
        if strcmp(mode,'script_reproduction'), seeds=country.ScriptSeed; else, seeds=protocol.Seeds; end
        for oi=1:numel(cutoffs)
            train=cutoffs(oi); test=size(z,2)-train;
            if train<2 || test<1, error('native:Split','Invalid declared cutoff.'); end
            fitID=sprintf('%s_W%d_D%d',country.Name,wave,train);
            requestParts{end+1}=struct('ID',fitID,'Country',country.Name,'Wave',wave,'TrainDays',train); %#ok<AGROW>
            for seed=seeds
                id=sprintf('%s_W%d_%s_S%d_N%d',country.Name,wave,char(labels(oi)),seed,protocol.EnsembleSize);
                jobParts{end+1}=struct('RunID',id,'Country',country.Name,'Wave',wave, ...
                    'Experiment',char(labels(oi)),'OriginType',type,'Seed',seed, ...
                    'EnsembleSize',protocol.EnsembleSize,'TrainDays',train,'TestDays',test, ...
                    'FitID',fitID,'Dates',dates,'Observations',z); %#ok<AGROW>
            end
        end
    end
end
jobs=[jobParts{:}];
requests=[requestParts{:}];
end

function path=fit_path(root,id,protocol)
folder=fullfile(root,'Results','Reproduction','Native_Forecasts','results','initializers',protocol.ImplementationHash(1:12));
if ~isfolder(folder), mkdir(folder); end
path=fullfile(folder,[id '.mat']);
end

function prepare_initializers(root,countries,requests,selected,protocol)
active=find(ismember(string({countries.Name}),string(selected)));
parfor index=1:numel(active)
    country=countries(active(index));
    data=readtable(fullfile(github_inputs_root(),'Data','Case_Data',country.DataFile));
    these=requests(strcmp({requests.Country},country.Name));
    preceding=[];
    for wave=1:max([these.Wave])
        range=country.WaveRows(wave,1):country.WaveRows(wave,2);
        z=[data.Active_cases(range),data.(country.RecoveredColumn)(range)]';
        targets=unique([these([these.Wave]==wave).TrainDays]);
        for train=targets
            id=sprintf('%s_W%d_D%d',country.Name,wave,train);
            path=fit_path(root,id,protocol);
            if ~isfile(path)
                try
                    fit=native_fit_initializer(z(:,1:train),country,preceding,protocol);
                    fit.StaticForecast=static_forecast(fit,size(z,2)-train,protocol);
                    save_initializer(path,fit,protocol);
                    fprintf('Initializer %s: exitflag %d, SSE %.6g\n',id,fit.OptimizerExitFlag,fit.Objective);
                catch errorInfo
                    warning('native:FitFailure','%s: %s',id,errorInfo.message);
                end
            end
        end
        % A later-wave origin may use the complete preceding wave because
        % every preceding date is already observed at that later origin.
        if wave<max([these.Wave])
            id=sprintf('%s_W%d_FullStatic',country.Name,wave);
            path=fit_path(root,id,protocol);
            if isfile(path)
                loaded=load(path,'fit'); preceding=loaded.fit;
            else
                preceding=native_fit_initializer(z,country,preceding,protocol);
                save_initializer(path,preceding,protocol);
            end
        end
    end
end
end

function save_initializer(path,fit,protocol)
save(path,'fit','protocol','-v7');
end

function y=static_forecast(fit,horizon,protocol)
state=fit.StateTrajectory(end,:)';
opts=odeset('RelTol',protocol.ForecastRelTol,'AbsTol',protocol.ForecastAbsTol,'NonNegative',1:5);
y=zeros(2,horizon);
for day=1:horizon
    t=size(fit.StateTrajectory,1)-1+[day-1,day];
    [actual,trajectory]=ode45(@(time,x) modeleq(time,x,fit.Parameters),t,state,opts);
    if abs(actual(end)-t(end))>1e-9, error('native:StaticForecast','Incomplete ODE integration.'); end
    state=project_epidemic_state(trajectory(end,:)');
    y(:,day)=state(4:5);
end
end

function path=job_path(output,c,protocol)
path=fullfile(output,'jobs',[c.RunID '_' protocol.ImplementationHash(1:12) '.mat']);
end

function run_one(root,output,c,protocol)
addpath(fullfile(root,'Function'));
addpath(fullfile(root,'Function'));
loaded=load(fit_path(root,c.FitID,protocol),'fit'); fit=loaded.fit;
opts=struct('EnsembleSize',c.EnsembleSize,'Seed',c.Seed, ...
    'ObservationRelativeSD',protocol.ObservationRelativeSD, ...
    'ODEOptions',odeset('RelTol',protocol.ForecastRelTol,'AbsTol',protocol.ForecastAbsTol));
result=run_legacy_forecast_pair(c.Observations(:,1:c.TrainDays),c.TestDays, ...
    fit.Parameters,fit.ParameterCovariance,fit.ProcessCovariance,fit.X0Function, ...
    @modeleq,fit.ObservationFunction,opts);
exports=native_forecast_exports(result,c,fit,protocol);
path=job_path(output,c,protocol);
save(path,'result','c','fit','protocol','exports','-v7');
end

function aggregate_mode(output,jobs,protocol)
predictions={}; metrics={}; diagnostics={}; parameters={}; fits={}; manifest={};
for k=1:numel(jobs)
    c=jobs(k); checkpoint=job_path(output,c,protocol); reason=""; status="not_run";
    if isfile(checkpoint)
        loaded=load(checkpoint,'exports','fit'); ex=loaded.exports; fit=loaded.fit;
        predictions{end+1}=ex.predictions; metrics{end+1}=ex.metrics; %#ok<AGROW>
        diagnostics{end+1}=ex.diagnostics; parameters{end+1}=ex.parameters; %#ok<AGROW>
        status="success";
        info=fit.CovarianceInfo;
        fits{end+1}=table(string(c.RunID),string(c.Country),c.Wave,c.TrainDays, ...
            fit.OptimizerExitFlag,fit.OptimizerIterations,fit.OptimizerEvaluations, ...
            fit.Objective,info.effectiveRank,info.varianceScale,info.regularizedDirections, ...
            fit.RawMinimumSf,fit.RawMinimumCompartment,fit.TrajectoryProjection.corrected_count, ...
            fit.ObjectiveInitialSf,fit.InitialProjection.corrected_count, ...
            fit.InitialProjection.maximum_absolute_change,string(fit.RawTrajectoryDescription), ...
            fit.Parameters(1),fit.Parameters(2),fit.Parameters(3),fit.Parameters(4), ...
            'VariableNames',{'RunID','Country','Wave','TrainDays','OptimizerExitFlag', ...
            'Iterations','Evaluations','ResidualSSE','InformationRank','VarianceScale', ...
            'CovarianceFlooredDirections','RawLSMMinimumSf','RawLSMMinimumCompartment', ...
            'ProjectedLSMDates','ObjectiveInitialSf','InitialProjectedCount','InitialProjectionMaximumChange', ...
            'RawTrajectoryDescription','beta','beta_f','mu_f','I0'}); %#ok<AGROW>
    elseif isfile(strrep(checkpoint,'.mat','_FAILED.mat'))
        loaded=load(strrep(checkpoint,'.mat','_FAILED.mat'),'failure');
        status="failed"; reason=string(loaded.failure.Reason);
    end
    manifest{end+1}=table(string(c.RunID),string(c.Country),c.Wave,string(c.Experiment), ...
        string(c.OriginType),c.Seed,c.EnsembleSize,c.TrainDays,c.TestDays,status,reason, ...
        string(protocol.ProtocolID),string(protocol.ImplementationHash), ...
        'VariableNames',{'RunID','Country','Wave','Experiment','OriginType','Seed', ...
        'EnsembleSize','TrainDays','TestDays','Status','Reason','ProtocolID','ImplementationHash'}); %#ok<AGROW>
end
writetable(vertcat(manifest{:}),fullfile(output,'Run_Manifest.csv'));
names={'Forecast_Predictions','Forecast_Metrics','Filter_Diagnostics','Parameter_Trajectories','Fit_Diagnostics'};
tables={predictions,metrics,diagnostics,parameters,fits};
if isempty(metrics)
    % A fresh all-failed/not-run manifest must never point to stale tables.
    previous=fullfile(output,'superseded_exports',char(datetime('now','Format','yyyyMMdd_HHmmss')));
    old=[strcat(names,'.csv'),{'Native_Forecast_Results.xlsx'}];
    for file=old
        source=fullfile(output,file{1});
        if isfile(source)
            if ~isfolder(previous), mkdir(previous); end
            movefile(source,fullfile(previous,file{1}));
        end
    end
end
for k=1:numel(names)
    if ~isempty(tables{k}), writetable(vertcat(tables{k}{:}),fullfile(output,[names{k} '.csv'])); end
end
if ~isempty(metrics)
    scoreTable=vertcat(metrics{:});
    % One common workbook per completed mode. Failures remain in the manifest.
    workbook=fullfile(output,'Native_Forecast_Results.xlsx');
    writetable(vertcat(manifest{:}),workbook,'Sheet','Run_Manifest','WriteMode','overwritesheet');
    writetable(scoreTable,workbook,'Sheet','Metrics','WriteMode','overwritesheet');
    writetable(vertcat(fits{:}),workbook,'Sheet','Fit_Diagnostics','WriteMode','overwritesheet');
end
state=vertcat(manifest{:});
fprintf('%s: %d/%d successful; %d failed; %d not run.\n',output, ...
    sum(state.Status=="success"),height(state),sum(state.Status=="failed"),sum(state.Status=="not_run"));
end
