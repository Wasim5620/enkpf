function status = run_weight_sensitivity(options)
%RUN_WEIGHT_SENSITIVITY Reproduce the professor's 190-run setting/weight study.
% Default inventories frozen results; RunModels=true executes declared jobs.
% c={3,9,27}, ESS fractions={.25,.5,.75}, five seeds, three peak origins;
% plus EnKF/Gaussian-likelihood/log-stable residual references, and tempered
% Frei-Kuensch for Korea/Japan only. Fixed Ne=200; first14 forecast days.
arguments
    options.RunModels (1,1) logical = false
end
root = fileparts(fileparts(mfilename('fullpath'))); addpath(fullfile(root,'Function'));
p = mv_protocol(); settings = mv_settings(p); parentID = p.ProtocolID;
p.ParentProtocolID = parentID; p.ProtocolID = 'Github2026_RelocatedWeightSensitivity_v1';
p.SourceInventory = github_source_inventory();
p.InputInventory = struct('Country',{},'Path',{},'SHA256',{});
runRoot = fullfile(root,'Results','Reproduction','Weight_Sensitivity');
jobsDir = fullfile(runRoot,'jobs'); rows = {}; jobs = {};
raw = fullfile(github_inputs_root(),'Results','Raw','Method_Validation_20261102');
for country = {'Korea','Japan','Pakistan'}
    name = country{1}; day = 108;
    if strcmp(name,'Korea'), day = 130; elseif strcmp(name,'Japan'), day = 56; end
    relative = fullfile('Data','Frozen_Inputs','Expanded',sprintf('%s_W1_D%d.mat',name,day));
    inputPath = fullfile(github_inputs_root(),relative);
    assert(isfile(inputPath),'github:Input','Missing %s.',inputPath);
    p.InputInventory(end+1) = struct('Country',name,'Path',strrep(relative,'\','/'),'SHA256',mv_hash(inputPath,true)); %#ok<AGROW>
    for k = 1:numel(settings)
        if strcmp(settings(k).Rule,'Tempered') && ~ismember(name,p.TemperedCountries), continue; end
        for seed = p.Seeds
            id = sprintf('%s_%s_S%d_N%d',name,settings(k).ID,seed,p.EnsembleSize);
            matches = dir(fullfile(raw,'**',[id '.mat']));
            assert(numel(matches)<=1,'github:Ambiguous','Duplicate frozen checkpoint for %s.',id);
            jobs{end+1} = struct('RunID',id,'Country',name,'Seed',seed,'InputPath',inputPath, ...
                'Setting',settings(k),'Checkpoint',fullfile(jobsDir,[id '.mat'])); %#ok<AGROW>
            rows(end+1,:) = {id,name,settings(k).ID,seed,numel(matches)==1}; %#ok<AGROW>
        end
    end
end
status = cell2table(rows,'VariableNames',{'RunID','Country','Configuration','Seed','SavedCheckpointPresent'});
assert(height(status)==190,'github:Design','Expected 190 fixed sensitivity jobs.');
fprintf('Weight sensitivity: %d/190 frozen checkpoints present.\n',sum(status.SavedCheckpointPresent));
if ~options.RunModels, fprintf('No models executed.\n'); return; end
p.ProtocolHash = mv_hash(jsonencode(p)); github_lock_protocol(runRoot,p);
if ~isfolder(jobsDir), mkdir(jobsDir); end
for k = 1:numel(jobs)
    job = jobs{k}; if isfile(job.Checkpoint), continue; end
    try
        mv_run_job(job,p); fprintf('Completed %s\n',job.RunID);
    catch problem
        failure = struct('Job',job,'Identifier',problem.identifier,'Message',problem.message,'Stack',problem.stack); %#ok<NASGU>
        save(strrep(job.Checkpoint,'.mat','_FAILED.mat'),'failure','-v7');
        fprintf('FAILED %s: %s\n',job.RunID,problem.message);
    end
end
fprintf('Use export_reproduction_scores to collect the new CSV score tables.\n');
end
