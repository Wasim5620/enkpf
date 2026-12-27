function status = run_literature_benchmarks(options)
%RUN_LITERATURE_BENCHMARKS Original limited 60-run, Ne100 literature comparison.
% This is a separate earlier two-country experiment, not part of the840 arm.
% Default inventories saved checkpoints; RunModels=true reruns in isolation.
arguments
    options.RunModels (1,1) logical = false
end
root = fileparts(fileparts(mfilename('fullpath'))); addpath(fullfile(root,'Function'));
p = lc_protocol(); p.ParentProtocolID = p.ID;
p.ID = 'Github2026_RelocatedLiteratureComparison_v1';
p.SourceInventory = github_source_inventory();
p.InputInventory = struct('Country',{},'Path',{},'SHA256',{});
runRoot = fullfile(root,'Results','Reproduction','Literature_Comparison');
jobsDir = fullfile(runRoot,'jobs'); rows = {}; jobs = {};
raw = fullfile(github_inputs_root(),'Results','Raw','Literature_Comparison_20261102');
for k = 1:numel(p.Countries)
    country = p.Countries{k}; day = 56; if strcmp(country,'Korea'), day = 130; end
    relative = fullfile('Data','Frozen_Inputs','Expanded',sprintf('%s_W1_D%d.mat',country,day));
    inputPath = fullfile(github_inputs_root(),relative);
    assert(isfile(inputPath),'github:Input','Missing %s.',inputPath);
    p.InputInventory(end+1) = struct('Country',country,'Path',strrep(relative,'\','/'),'SHA256',mv_hash(inputPath,true)); %#ok<AGROW>
    for m = 1:numel(p.Methods)
        for seed = p.Seeds
            id = sprintf('%s_%s_S%d_N%d',country,p.Methods{m},seed,p.EnsembleSize);
            matches = dir(fullfile(raw,'**',[id '.mat']));
            assert(numel(matches)<=1,'github:Ambiguous','Duplicate frozen checkpoint for %s.',id);
            jobs{end+1} = struct('ID',id,'Country',country,'Method',p.Methods{m},'Seed',seed, ...
                'InputPath',inputPath,'Checkpoint',fullfile(jobsDir,[id '.mat'])); %#ok<AGROW>
            rows(end+1,:) = {id,country,p.Methods{m},seed,numel(matches)==1}; %#ok<AGROW>
        end
    end
end
status = cell2table(rows,'VariableNames',{'RunID','Country','Method','Seed','SavedCheckpointPresent'});
assert(height(status)==60,'github:Design','Expected 60 fixed literature-comparison jobs.');
fprintf('Earlier literature experiment: %d/60 frozen checkpoints present.\n',sum(status.SavedCheckpointPresent));
if ~options.RunModels, fprintf('No models executed.\n'); return; end
github_lock_protocol(runRoot,p); if ~isfolder(jobsDir), mkdir(jobsDir); end
for k = 1:numel(jobs)
    job = jobs{k}; if isfile(job.Checkpoint), continue; end
    try
        lc_run_job(job,p); fprintf('Completed %s\n',job.ID);
    catch problem
        failure = struct('Job',job,'Identifier',problem.identifier,'Message',problem.message,'Stack',problem.stack); %#ok<NASGU>
        save(strrep(job.Checkpoint,'.mat','_FAILED.mat'),'failure','-v7');
        fprintf('FAILED %s: %s\n',job.ID,problem.message);
    end
end
fprintf('Use export_reproduction_scores to collect the new CSV score tables.\n');
end
