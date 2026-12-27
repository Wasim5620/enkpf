function amm_run_benchmark(root,which)
%AMM_RUN_BENCHMARK Execute/checkpoint every locked case, without best-run selection.
if nargin<2, which='all'; end
addpath(fullfile(root,'Function')); addpath(fullfile(root,'Function'));
loaded=load(fullfile(root,'Results','Reproduction','AMM_Validation','fits','all_cases.mat'),'cases','protocol');
cases=loaded.cases; protocol=loaded.protocol;
assert(exist(fullfile(root,'Results','Reproduction','AMM_Validation','Kernel_Verification.json'),'file')==2, ...
    'Verify implementation before running the benchmark.');
options=amm_options(protocol); jobs={};
for ci=1:numel(cases)
    c=cases{ci};
    if ismember(which,{'all','primary','legacy'})
        for seed=protocol.seeds(:)'
            runOptions=options; setting='Primary';
            if strcmp(which,'legacy')
                runOptions.Methods={'LegacyOperatorSensitivity'};
                setting='ExploratoryLegacy';
            end
            jobs{end+1}=struct('caseIndex',ci,'seed',seed,'options',runOptions, ...
                'setting',setting); %#ok<AGROW>
        end
    end
    if ismember(which,{'all','sensitivity'}) && abs(c.fraction-.65)<1e-8
        for seed=protocol.sensitivity.seeds(:)'
            for n=protocol.sensitivity.ensemble_sizes(:)'
                changed=options; changed.EnsembleSize=n;
                jobs{end+1}=struct('caseIndex',ci,'seed',seed,'options',changed, ...
                    'setting',sprintf('Ensemble%d',n)); %#ok<AGROW>
            end
            for flow=protocol.sensitivity.flow_relative_sd(:)'
                changed=options; changed.FlowRelativeSD=flow;
                jobs{end+1}=struct('caseIndex',ci,'seed',seed,'options',changed, ...
                    'setting',sprintf('Flow%03d',round(1000*flow))); %#ok<AGROW>
            end
        end
    end
end
out=fullfile(root,'Results','Reproduction','AMM_Validation','benchmark_corrected');
if strcmp(which,'legacy'), out=fullfile(root,'Results','Reproduction','AMM_Validation','legacy_operator_sensitivity'); end
if ~exist(out,'dir'), mkdir(out); end
queue=parallel.pool.DataQueue; afterEach(queue,@(s) fprintf('%s\n',s));
fprintf('Executing %d checkpointed jobs (%s); six arms per job.\n',numel(jobs),which);
parfor ji=1:numel(jobs)
    job=jobs{ji}; c=cases{job.caseIndex};
    id=sprintf('%s_%s_S%d',c.id,job.setting,job.seed);
    path=fullfile(out,[id '.mat']);
    if exist(path,'file'), continue; end
    try
        tic;
        raw=amm_run_matched_case(c.fit,c.zTrain,c.horizon,job.options,job.seed);
        elapsed=toc;
        [metrics,diagnostics]=score_case(raw,c,job,elapsed);
        example=[];
        if strcmp(job.setting,'Primary') && job.seed==protocol.seeds(1) && abs(c.fraction-.65)<1e-8
            example=raw;
        end
        checkpoint(path,metrics,diagnostics,example);
        if mod(ji,12)==0, send(queue,sprintf('Completed job %d/%d: %s (%.2fs).',ji,numel(jobs),id,elapsed)); end
    catch err
        failure=table(string(id),string(err.identifier),string(err.message), ...
            'VariableNames',{'Job','Identifier','Message'});
        writetable(failure,fullfile(out,[id '_FAILED.csv']));
        send(queue,sprintf('FAILED %s: %s',id,err.message));
    end
end
files=dir(fullfile(out,'*.mat')); allMetrics=cell(numel(files),1); allDiagnostics=allMetrics;
for k=1:numel(files)
    r=load(fullfile(files(k).folder,files(k).name),'metrics','diagnostics');
    allMetrics{k}=r.metrics; allDiagnostics{k}=r.diagnostics;
end
prefix=''; if strcmp(which,'legacy'), prefix='Legacy_Operator_'; end
writetable(vertcat(allMetrics{:}),fullfile(root,'Results','Reproduction','AMM_Validation',[prefix 'Forecast_Scores_All.csv']));
writetable(vertcat(allDiagnostics{:}),fullfile(root,'Results','Reproduction','AMM_Validation',[prefix 'Filter_Diagnostics_All.csv']));
fprintf('Saved %d successful checkpoint jobs. Inspect any *_FAILED.csv explicitly.\n',numel(files));
end

function [metrics,diagnostics]=score_case(raw,c,job,elapsed)
names=fieldnames(raw); rows=cell(numel(names)+2,1); diagRows=cell(numel(names),1);
horizons=[7,14,28]; horizons=horizons(horizons<=c.horizon);
scales=c.fit.info.streamScales;
for k=1:numel(names)
    name=names{k}; a=raw.(name);
    t=amm_score_forecast(c.zTest(:,1:c.horizon),a.forecast_latent, ...
        a.forecast_weights,a.forecast_predictive,a.predictive_weights,scales,horizons);
    rows{k}=tag(t,c,job,name);
    d=a.diagnostics;
    trainRMSE=sqrt(mean((a.training_mean-c.zTrain).^2,2));
    diagRows{k}=table(string(c.country),c.wave,c.fraction,string(job.setting), ...
        job.seed,string(name),job.options.EnsembleSize,job.options.FlowRelativeSD, ...
        elapsed/numel(names),trainRMSE(1),trainRMSE(2), ...
        mean(d.ESS)/job.options.EnsembleSize,min(d.ESS)/job.options.EnsembleSize, ...
        mean(d.UniqueParents),sum(d.Resampled),d.ProjectionCount,d.BoundCount, ...
        d.RejectedODESteps,d.RoundoffStageRepairs,d.MinimumSf,d.MaximumSfViolation, ...
        d.MinimumComponent,mean(d.Gamma,'omitnan'),d.UnderflowFallbacks, ...
        'VariableNames',{'Country','Wave','TrainingFraction','Setting','Seed','Method', ...
        'EnsembleSize','FlowRelativeSD','AverageArmRuntimeSeconds','TrainRMSE_Q','TrainRMSE_R', ...
        'MeanNormalizedESS','MinimumNormalizedESS','MeanUniqueParents','ResamplingSteps', ...
        'ProjectionEvents','BoundEvents','RejectedODESteps','RoundoffStageRepairs', ...
        'MinimumSf','MaximumSfViolation','MinimumComponent','MeanGamma','UnderflowFallbacks'});
end
initial=c.fit.trajectory(end,:)';
static=zeros(2,c.horizon);
for h=1:c.horizon
    initial=amm_propagate_members(initial,1,.25); static(:,h)=initial(4:5);
end
predictions={static,repmat(c.zTrain(:,end),1,c.horizon)};
baselineNames={'StaticLSM','Persistence'};
for k=1:2
    t=amm_score_forecast(c.zTest(:,1:c.horizon),predictions{k},1,predictions{k},1,scales,horizons);
    probability={'CRPS','WIS','LatentCoverage95','LatentWidth95','PredictiveCoverage95','PredictiveWidth95'};
    t{:,probability}=NaN(height(t),numel(probability));
    rows{numel(names)+k}=tag(t,c,job,baselineNames{k});
end
metrics=vertcat(rows{:}); diagnostics=vertcat(diagRows{:});
end

function t=tag(t,c,job,name)
n=height(t);
t=addvars(t,repmat(string(c.country),n,1),repmat(c.wave,n,1), ...
    repmat(c.fraction,n,1),repmat(string(job.setting),n,1),repmat(job.seed,n,1), ...
    repmat(string(name),n,1),repmat(c.train_days,n,1), ...
    repmat(job.options.EnsembleSize,n,1),repmat(job.options.FlowRelativeSD,n,1), ...
    'Before',1,'NewVariableNames',{'Country','Wave','TrainingFraction','Setting','Seed', ...
    'Method','TrainDays','EnsembleSize','FlowRelativeSD'});
end

function checkpoint(path,metrics,diagnostics,example)
save(path,'metrics','diagnostics','example','-v7');
end
