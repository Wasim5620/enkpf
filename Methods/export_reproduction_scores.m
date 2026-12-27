function files = export_reproduction_scores()
%EXPORT_REPRODUCTION_SCORES Collect new rerun scores; never alter frozen CSVs.
root = fileparts(fileparts(mfilename('fullpath'))); addpath(fullfile(root,'Function'));
studies = {'Eight_Method_Benchmarks','Weight_Sensitivity','Literature_Comparison'};
files = {};
for s = 1:numel(studies)
    folder = fullfile(root,'Results','Reproduction',studies{s});
    cached = dir(fullfile(folder,'jobs','*.mat'));
    fields = {'FitScores','FitJointScores','EarlyFitScores','EarlyFitJointScores', ...
        'ForecastScores','ForecastJointScores','Scores'};
    for k = 1:numel(fields)
        chunks = {};
        for j = 1:numel(cached)
            saved = load(fullfile(cached(j).folder,cached(j).name),'completed');
            if ~isfield(saved,'completed') || ~isfield(saved.completed,fields{k}), continue; end
            value = saved.completed.(fields{k});
            assert(istable(value),'github:Scores','Expected native score table in %s.',cached(j).name);
            chunks{end+1} = value; %#ok<AGROW>
        end
        if isempty(chunks), continue; end
        path = fullfile(folder,[fields{k} '.csv']); writetable(vertcat(chunks{:}),path);
        files{end+1,1} = path; %#ok<AGROW>
    end
    if strcmp(studies{s},'Eight_Method_Benchmarks')
        controls = dir(fullfile(folder,'*_Controls.mat')); points = {}; joints = {};
        for k = 1:numel(controls)
            saved = load(fullfile(controls(k).folder,controls(k).name),'controls');
            points{end+1} = saved.controls.Scores; joints{end+1} = saved.controls.JointScores; %#ok<AGROW>
        end
        if ~isempty(points)
            writetable(vertcat(points{:}),fullfile(folder,'ControlScores.csv'));
            writetable(vertcat(joints{:}),fullfile(folder,'ControlJointScores.csv'));
        end
    end
    failed = dir(fullfile(folder,'jobs','*_FAILED.mat')); rows = cell(0,3);
    for k = 1:numel(failed)
        saved = load(fullfile(failed(k).folder,failed(k).name),'failure');
        if ~isfield(saved,'failure'), continue; end
        rows(end+1,:) = {failed(k).name,saved.failure.Identifier,saved.failure.Message}; %#ok<AGROW>
    end
    if isfolder(folder)
        failureTable = cell2table(rows,'VariableNames',{'Checkpoint','Identifier','Message'});
        path = fullfile(folder,'Failures.csv'); writetable(failureTable,path); files{end+1,1} = path; %#ok<AGROW>
    end
end
end
