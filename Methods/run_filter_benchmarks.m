function status = run_filter_benchmarks(options)
%RUN_FILTER_BENCHMARKS Eight methods, 21 matched conditions, five fixed seeds.
% Default: inspect frozen checkpoint presence without running any model.
% Recompute explicitly:
%   run_filter_benchmarks(RunModels=true)
% Select a subset, without replacing the declared design:
%   run_filter_benchmarks(RunModels=true, Methods={'Residual_Frei_Kuensch'}, ...
%       Countries={'Japan'}, Designs={'PeakForecast'}, Seeds=123)
% Every new checkpoint goes into Results/Reproduction, never Results/Raw.
arguments
    options.RunModels (1,1) logical = false
    options.Methods cell = {}
    options.Countries cell = {'Korea','Japan','Pakistan'}
    options.Designs cell = {'FullFit','Train70Forecast','PeakForecast'}
    options.Seeds double = [0,1,123,2026,202601]
end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'Function'));
original = eh_protocol(); candidates = nh_protocol();
allMethods = [original.Methods,candidates.Methods];
if isempty(options.Methods), options.Methods = allMethods; end
assert(all(ismember(options.Methods,allMethods)),'github:Method','Unknown method.');
assert(all(ismember(options.Countries,original.Countries)),'github:Country','Unknown country.');
assert(all(ismember(options.Designs,{'FullFit','Train70Forecast','PeakForecast'})),'github:Design','Unknown design.');
assert(all(ismember(options.Seeds,original.Seeds)),'github:Seed','Use the declared seeds.');
inputDir = fullfile(github_inputs_root(),'Data','Frozen_Inputs','Expanded');
jobs = struct('ID',{},'Design',{},'Country',{},'Wave',{},'Method',{},'Seed',{},'InputPath',{},'Checkpoint',{});
statusRows = {};
for c = 1:numel(original.Countries)
    country = original.Countries{c};
    for wave = 1:3
        append('FullFit',country,wave,sprintf('%s_W%d_Full.mat',country,wave));
        append('Train70Forecast',country,wave,sprintf('%s_W%d_Train70.mat',country,wave));
    end
    day = 108; if strcmp(country,'Korea'), day = 130; elseif strcmp(country,'Japan'), day = 56; end
    append('PeakForecast',country,1,sprintf('%s_W1_D%d.mat',country,day));
end
assert(numel(jobs)==840,'github:Design','The complete design must contain 840 runs.');
status = cell2table(statusRows,'VariableNames', ...
    {'RunID','Country','Wave','Design','Method','Seed','HistoricalStudy','SavedCheckpointPresent','Selected'});
fprintf('Declared 840 runs: 525 original + 315 development candidates.\n');
fprintf('Frozen saved checkpoints present: %d/840. Selected for optional rerun: %d.\n', ...
    sum(status.SavedCheckpointPresent),sum(status.Selected));
if ~options.RunModels
    fprintf('Read-only inventory completed. No model was executed.\n');
    return;
end
runRoot = fullfile(root,'Results','Reproduction','Eight_Method_Benchmarks');
jobsDir = fullfile(runRoot,'jobs'); if ~isfolder(jobsDir), mkdir(jobsDir); end
protocol = struct('ID','Github2026_RelocatedEightMethods_v1', ...
    'ParentProtocolIDs',{{original.ID,candidates.ID}}, ...
    'OriginalProtocol',original,'CandidateProtocol',candidates, ...
    'Scope','Path-relocated reproduction of frozen protocols. Previously inspected data; no new independent validation.', ...
    'ExpectedCompleteDesignRuns',840,'NumericalModelExecuted',true, ...
    'Outputs','Results/Reproduction only; original checkpoints remain immutable.', ...
    'InputInventory',struct('Path',{},'SHA256',{}), ...
    'SourceInventory',struct('Path',{},'SHA256',{}));
paths = unique({jobs.InputPath});
for k = 1:numel(paths)
    assert(isfile(paths{k}),'github:MissingInput','Missing frozen input %s.',paths{k});
    protocol.InputInventory(end+1) = struct('Path',relative(paths{k}),'SHA256',mv_hash(paths{k},true));
end
sources = [dir(fullfile(root,'Function','*.m'));dir(fullfile(root,'Methods','*.m'))];
for k = 1:numel(sources)
    source = fullfile(sources(k).folder,sources(k).name);
    protocol.SourceInventory(end+1) = struct('Path',relative(source),'SHA256',mv_hash(source,true));
end
lock = fullfile(runRoot,'Protocol.json');
if isfile(lock)
    prior = jsondecode(fileread(lock));
    assert(strcmp(prior.ID,protocol.ID) && ...
        isequaln(prior.InputInventory,protocol.InputInventory(:)) && ...
        isequaln(prior.SourceInventory,protocol.SourceInventory(:)), ...
        'github:Lock','Inputs or code changed after this rerun was locked. Use a new output version.');
else
    f = fopen(lock,'w'); assert(f>=0,'github:Write','Cannot write protocol.');
    cleanup = onCleanup(@()fclose(f)); fwrite(f,jsonencode(protocol,PrettyPrint=true),'char'); clear cleanup;
end
for k = find(status.Selected(:))'
    job = jobs(k); job.Checkpoint = fullfile(jobsDir,[job.ID '.mat']);
    if isfile(job.Checkpoint), fprintf('Cached reproduction: %s\n',job.ID); continue; end
    p = original; candidate = ismember(job.Method,candidates.Methods);
    if candidate, p = candidates; end
    p.ParentProtocolID = p.ID; p.ID = protocol.ID;
    try
        if candidate, nh_run_job(job,p); else, eh_run_job(job,p); end
        fprintf('Completed %s\n',job.ID);
    catch problem
        failure = struct('Job',job,'ProtocolID',p.ID,'Identifier',problem.identifier, ...
            'Message',problem.message,'Stack',problem.stack); %#ok<NASGU>
        save(strrep(job.Checkpoint,'.mat','_FAILED.mat'),'failure','-v7');
        fprintf('FAILED %s: %s\n',job.ID,problem.message);
    end
end
% Baselines are deterministic: calculate once per origin, never fabricate seeds.
forecastJobs = jobs(~strcmp({jobs.Design},'FullFit'));
[~,uniqueOrigin] = unique(strcat({forecastJobs.Country},string([forecastJobs.Wave]),{forecastJobs.Design}),'stable');
for k = uniqueOrigin(:)'
    job = forecastJobs(k);
    if ~ismember(job.Country,options.Countries) || ~ismember(job.Design,options.Designs), continue; end
    target = fullfile(runRoot,sprintf('%s_W%d_%s_Controls.mat',job.Country,job.Wave,job.Design));
    if isfile(target), continue; end
    cached = load(job.InputPath,'input');
    controls = eh_forecast_controls(cached.input,original,job.Country,job.Design,job.Wave); %#ok<NASGU>
    save(target,'controls','-v7');
end
fprintf('Rerun checkpoints saved under %s. Use export_reproduction_scores for CSV exports.\n',runRoot);

    function append(design,country,wave,inputFile)
        for m = 1:numel(allMethods)
            method = allMethods{m}; study = 'Expanded_Hybrid_Evaluation_20261102';
            if ismember(method,candidates.Methods), study = 'New_Hybrid_Candidates_20261103'; end
            for seed = original.Seeds
                id = sprintf('%s_W%d_%s_%s_S%d_N%d',country,wave,design,method,seed,original.EnsembleSize);
                historical = fullfile(github_inputs_root(),'Results','Raw',study,'jobs',[id '.mat']);
                jobs(end+1) = struct('ID',id,'Design',design,'Country',country,'Wave',wave, ...
                    'Method',method,'Seed',seed,'InputPath',fullfile(inputDir,inputFile),'Checkpoint',''); %#ok<AGROW>
                selected = ismember(method,options.Methods) && ismember(country,options.Countries) && ...
                    ismember(design,options.Designs) && ismember(seed,options.Seeds);
                statusRows(end+1,:) = {id,country,wave,design,method,seed,study,isfile(historical),selected}; %#ok<AGROW>
            end
        end
    end
    function value = relative(path)
        value = strrep(path,[root filesep],''); value = strrep(value,'\','/');
    end
end
