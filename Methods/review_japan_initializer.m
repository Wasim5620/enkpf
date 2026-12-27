function audit = review_japan_initializer(newRoot, originalRoot)
%REVIEW_JAPAN_INITIALIZER Compare the two Japan wave-3 PLE initializers.
% This deterministic, targeted audit does not rerun filters or overwrite
% original results. Both routes use the same saved preceding PLE trajectory,
% raw-parameter objective, data, optimizer tolerances and model. Only the
% fminsearch starting vector changes. Run in a dedicated MATLAB session.
if nargin < 1 || isempty(newRoot)
    newRoot = github_root();
end
if nargin < 2 || isempty(originalRoot), originalRoot = github_inputs_root(); end
addpath(fullfile(newRoot,'Function'));
source = fullfile(originalRoot,'Data','Japan','Results','Results_EnKPF_LSM','Jap_EnKPF_G_workspace.mat');
saved = load(source,'paramests2','paramests3','paramests3_LSM', ...
    'x_synthetic2','z_3','T3','N_pop','Q30','R30','fval3');
required = {'paramests2','paramests3','paramests3_LSM','x_synthetic2','z_3','T3','N_pop'};
for k = 1:numel(required)
    assert(isfield(saved,required{k}),'review:SavedVariables','Saved workspace lacks %s.',required{k});
end
S0 = saved.x_synthetic2(end,2);
Q0 = saved.z_3(1,1); R0 = saved.z_3(2,1); N = saved.N_pop;
x0 = @(p) [N,S0,p(4),Q0,R0];
observe = @(x,p) x(:,4:5);
objective = @(p) sirCost(saved.T3,p,saved.z_3',x0,observe,@modeleq);
options = optimset('Display','off','MaxFunEvals',5000,'MaxIter',5000);
route = {'Previous_wave_PLE','Same_wave_LSM'};
starts = [saved.paramests2(:)';saved.paramests3_LSM(:)'];
audit = struct(); audit.OriginalAuditDate = '2026-10-25'; audit.Date = char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd'));
audit.WorkspaceSource = source; audit.SourceSHA256 = sha256(source);
audit.Context = ['Targeted deterministic comparison conditional on the saved ' ...
    'wave-2 PLE susceptible endpoint. Only fminsearch start changes; no filter reruns.'];
audit.SavedWave3Parameters = saved.paramests3(:)';
audit.SavedWave3Objective = objective(saved.paramests3);
audit.Wave3StartSusceptible = S0;
audit.OptimizerOptions = options;
audit.MatchToleranceAbsolute = [1e-8,1e-8,1e-8,1e-3];
audit.MatchToleranceRelative = 1e-6;
rows = cell(2,1);
for k = 1:2
    fprintf('Japan wave-3 PLE route %s starting %s\n',route{k},mat2str(starts(k,:),9));
    started = tic;
    [p,fval,flag,details] = fminsearch(objective,starts(k,:),options);
    p = abs(p);
    relative = max(abs(p-saved.paramests3(:)')./max(abs(saved.paramests3(:)'),1e-12));
    tolerance = audit.MatchToleranceAbsolute+audit.MatchToleranceRelative*abs(saved.paramests3(:)');
    matches = all(abs(p-saved.paramests3(:)') <= tolerance);
    item = struct('Route',route{k},'StartingParameters',starts(k,:), ...
        'Parameters',p,'Objective',fval,'ExitFlag',flag, ...
        'Iterations',details.iterations,'Evaluations',details.funcCount, ...
        'ElapsedSeconds',toc(started),'MaximumRelativeDifferenceFromSaved',relative, ...
        'MatchesSavedWithinDeclaredTolerance',matches);
    audit.Routes(k) = item;
    rows{k} = table(string(route{k}),p(1),p(2),p(3),p(4),fval,flag, ...
        details.iterations,details.funcCount,relative,matches, ...
        'VariableNames',{'Route','beta','beta_f','mu_f','I0','Objective','ExitFlag', ...
        'Iterations','Evaluations','MaxRelativeDifferenceFromSaved','MatchesSavedWithinDeclaredTolerance'});
    fprintf('  result %s; exit %d, %d evaluations, relative saved difference %.6g\n', ...
        mat2str(p,9),flag,details.funcCount,relative);
end
audit.OriginalAuditNarrative = ['The original previous-wave PLE route exactly reproduces the saved ' ...
    'parameters in native MATLAB R2026a. The same-wave LSM route has the same objective ' ...
    'and matches within the declared mixed absolute/relative tolerance. The new source ' ...
    'retains the original route with explicit provenance. This is conditional on saved ' ...
    'earlier-wave fits and is not a global-optimum or cross-platform equivalence claim.'];
audit.Conclusion = sprintf('%d of two starting routes matched saved parameters within declared tolerances in this runtime; inspect flags and objectives. Earlier audit narrative is retained separately.',sum([audit.Routes.MatchesSavedWithinDeclaredTolerance]));
folder = fullfile(newRoot,'Results','Reproduction','Japan_Initializer_Audit'); if ~isfolder(folder), mkdir(folder); end
writetable(vertcat(rows{:}),fullfile(folder,'Japan_Initializer_Audit.csv'));
fid = fopen(fullfile(folder,'Japan_Initializer_Audit.json'),'w');
assert(fid >= 0,'review:Write','Cannot write initializer audit.');
finish = onCleanup(@() fclose(fid)); %#ok<NASGU>
fwrite(fid,jsonencode(audit,PrettyPrint=true),'char');
end

function value = sha256(path)
engine = java.security.MessageDigest.getInstance('SHA-256');
file = fopen(path,'r'); finish = onCleanup(@() fclose(file)); %#ok<NASGU>
while ~feof(file), engine.update(fread(file,2^20,'*uint8')); end
value = lower(reshape(dec2hex(typecast(engine.digest(),'uint8'),2)',1,[]));
end
