function run_synthetic_recovery(projectRoot, runMode)
%RUN_SYNTHETIC_RECOVERY Locked, idealized Q-only / joint-Q-R recovery study.
% Uses the existing MATLAB modeleq without modifying legacy code/results.
% Counts after day zero are independent Poisson draws by construction. This
% is an idealized model-correct experiment, not a surveillance-noise claim.
% Full fits never start at a generating truth. Profile nuisance fits may use
% the estimated expected-data optimum as an additional, documented warm start.
% Profile crossing brackets are grid diagnostics, not precise confidence limits.

if nargin < 1 || isempty(projectRoot)
    projectRoot = github_root();
end
if nargin < 2, runMode = 'full'; end
runMode = char(runMode);
addpath(fullfile(projectRoot, 'Function'));
protocolPath = fullfile(github_inputs_root(),'Data', 'Protocols', 'AMM_Validation_protocol.json');
protocol = jsondecode(fileread(protocolPath));
cfg = protocol.synthetic_recovery;
cfg.lower = double(protocol.parameter_lower(:)');
cfg.upper = double(protocol.parameter_upper(:)');
cfg.upper(4) = min(cfg.upper(4), cfg.population-cfg.initial_Q-cfg.initial_R);
cfg.maximumIterations = double(protocol.fit_max_iterations);
cfg.maximumEvaluations = double(protocol.fit_max_function_evaluations);
cfg.times = (0:cfg.duration_days)';
cfg.protocolID = protocol.protocol_id;
cfg.resultDir = fullfile(projectRoot, 'Results', 'Reproduction', 'Synthetic_Recovery');
if ~exist(cfg.resultDir, 'dir'), mkdir(cfg.resultDir); end
if exist('lsqnonlin','file') ~= 2
    error('synthetic:Optimizer', 'The declared bounded Poisson-deviance fit requires lsqnonlin.');
end
cfg.starts = fixed_starts(cfg.lower, cfg.upper);
cfg.solverOptions = odeset('RelTol',1e-8,'AbsTol',1e-9,'NonNegative',1:5);
cfg.optimizerOptions = optimoptions('lsqnonlin','Display','off', ...
    'MaxIterations',cfg.maximumIterations, ...
    'MaxFunctionEvaluations',cfg.maximumEvaluations, ...
    'FunctionTolerance',1e-9,'StepTolerance',1e-7, ...
    'OptimalityTolerance',1e-6,'FiniteDifferenceType','central', ...
    'FiniteDifferenceStepSize',1e-4,'UseParallel',false);
write_protocol(cfg, protocolPath);
if strcmp(runMode, 'verify')
    verify_small_case(cfg);
    return;
end
if ~ismember(runMode, {'full','recovery','profiles','summarize'})
    error('synthetic:Mode','Use full, recovery, profiles, summarize, or verify.');
end
if ismember(runMode, {'full','recovery','profiles'})
    pool = gcp('nocreate');
    if isempty(pool), parpool('Processes',4);
    elseif pool.NumWorkers > 4
        error('synthetic:Pool', 'Use a separate MATLAB process with at most four workers.');
    end
end
truths = double(cfg.truths);
if size(truths,2) ~= 4, truths = truths'; end
expected = cell(size(truths,1),1);
for truthID = 1:size(truths,1)
    [expected{truthID}, state, physical] = simulate(truths(truthID,:),cfg);
    save(fullfile(cfg.resultDir,sprintf('Truth_%02d.mat',truthID)), ...
        'state','physical','truths','truthID');
end

if ismember(runMode, {'full','recovery'})
    started = tic;
    nJobs = size(truths,1)*cfg.replicates;
    fprintf('Synthetic recovery: %d paired datasets, 120 daily dates after day zero.\n', nJobs);
    parfor job = 1:nJobs
        truthID = floor((job-1)/cfg.replicates)+1;
        replicate = mod(job-1,cfg.replicates)+1;
        path = fullfile(cfg.resultDir,sprintf('Recovery_T%02d_R%02d.mat',truthID,replicate));
        if exist(path,'file'), continue; end
        jobStarted = tic;
        seed = double(protocol.seeds(replicate))+10000*truthID;
        rng(seed,'twister');
        means = expected{truthID};
        observed = means;
        observed(2:end,:) = poissrnd(means(2:end,:));
        fits = cell(2,1);
        for target = 1:2
            fits{target} = fit_target(observed,target,cfg,cfg.starts,[],[]);
        end
        truth = truths(truthID,:);
        elapsed = toc(jobStarted);
        save_recovery(path,truthID,replicate,seed,truth,means,observed,fits,elapsed);
        fprintf('Recovery truth %d replicate %02d complete (%s / %s).\n', ...
            truthID,replicate,string(fits{1}.converged),string(fits{2}.converged));
    end
    fprintf('Synthetic paired recovery wall time: %.1f seconds.\n',toc(started));
end

if ismember(runMode, {'full','profiles'})
    reference = cell(size(truths,1),2);
    for truthID = 1:size(truths,1)
        means = expected{truthID};
        for target = 1:2
            path = fullfile(cfg.resultDir,sprintf('ExpectedFit_T%02d_Target%d.mat',truthID,target));
            if exist(path,'file')
                loaded = load(path,'fit'); fit = loaded.fit;
            else
                fit = fit_target(means,target,cfg,cfg.starts,[],[]);
                save(path,'fit','truthID','target');
            end
            reference{truthID,target} = fit;
        end
    end
    started = tic;
    fprintf('Expected-data profiles: 24 parameter/target contexts.\n');
    parfor job = 1:(size(truths,1)*2*4)
        parameter = mod(job-1,4)+1;
        target = mod(floor((job-1)/4),2)+1;
        truthID = floor((job-1)/8)+1;
        path = fullfile(cfg.resultDir,sprintf('Profile_T%02d_Target%d_Parameter%d.mat',truthID,target,parameter));
        if exist(path,'file'), continue; end
        fitted = reference{truthID,target};
        profile = profile_parameter(expected{truthID},target,parameter,fitted,cfg);
        save_profile(path,profile,truthID,target,parameter);
        fprintf('Profile truth %d target %d parameter %d complete.\n',truthID,target,parameter);
    end
    fprintf('Expected-data profile wall time: %.1f seconds.\n',toc(started));
end
summarize(cfg,truths,expected);
fprintf('SYNTHETIC RECOVERY EXPORT COMPLETE: %s\n',cfg.resultDir);
end

function starts = fixed_starts(lower,upper)
% One generic start and three fixed Latin-hypercube strata, independent of truth.
stream = RandStream('mt19937ar','Seed',20261020);
unit = zeros(3,4);
for j=1:4
    unit(:,j) = (randperm(stream,3)'-rand(stream,3,1))/3;
end
starts = [[.5,.1,.1,100]; exp(log(lower)+unit.*(log(upper)-log(lower)))];
starts = min(max(starts,lower),upper);
end

function [means,state,physical] = simulate(parameters,cfg)
initial = [cfg.population,cfg.population-cfg.initial_Q-cfg.initial_R-parameters(4), ...
    parameters(4),cfg.initial_Q,cfg.initial_R,parameters]';
if any(initial < 0) || any(~isfinite(initial))
    error('synthetic:Initial','Inadmissible initialization.');
end
[time,state] = ode45(@(t,x) modeleq(t,x,parameters),cfg.times,initial,cfg.solverOptions);
if numel(time) ~= numel(cfg.times) || any(~isfinite(state(:)))
    error('synthetic:ODE','Failed or nonfinite integration.');
end
sf = state(:,1)-sum(state(:,2:5),2);
tolerance = max(1e-5,1e-9*cfg.population);
if min(state(:,1)) <= 0 || min(state(:,2:5),[],'all') < -tolerance || min(sf) < -tolerance
    error('synthetic:Physical','Inadmissible ODE trajectory.');
end
means = max(state(:,4:5),0);
physical.minimumState = min(state(:,2:5),[],'all');
physical.minimumSf = min(sf);
physical.roundoffTolerance = tolerance;
end

function fit = fit_target(observed,target,cfg,starts,fixedParameter,fixedValue)
columns = 1:target;
data = observed(2:end,columns);
logLower = log(cfg.lower); logUpper = log(cfg.upper);
free = 1:4;
if ~isempty(fixedParameter), free(fixedParameter)=[]; end
startRecords = cell(size(starts,1),1);
bestObjective = Inf; best = NaN(1,4); selected = 0;
badEvaluations = 0;
started = tic;
for startID=1:size(starts,1)
    badEvaluations=0;
    initialLog = log(starts(startID,:));
    if ~isempty(fixedParameter), initialLog(fixedParameter)=log(fixedValue); end
    try
        [solution,resnorm,~,exitflag,output] = lsqnonlin(@residual, ...
            initialLog(free),logLower(free),logUpper(free),cfg.optimizerOptions);
        fullLog = initialLog; fullLog(free)=solution;
        estimate = exp(fullLog);
        [predicted,~,physical] = simulate(estimate,cfg);
        deviance = sum(poisson_residual(predicted(2:end,columns),data).^2,'all');
        success = isfinite(deviance);
        message = string(output.message);
        iterations = output.iterations; evaluations=output.funcCount;
    catch errorInfo
        estimate=NaN(1,4); deviance=Inf; resnorm=Inf; exitflag=-999;
        success=false; message=string(errorInfo.identifier)+": "+string(errorInfo.message);
        iterations=NaN; evaluations=NaN;
        physical=struct('minimumState',NaN,'minimumSf',NaN,'roundoffTolerance',NaN);
    end
    boundary = false;
    if success
        coordinates = (log(estimate)-logLower)./(logUpper-logLower);
        boundary = any(coordinates(free)<1e-4 | coordinates(free)>1-1e-4);
    end
    row=struct('Start',startID,'Deviance',deviance,'SolverResnorm',resnorm, ...
        'Exitflag',exitflag,'Iterations',iterations,'FunctionEvaluations',evaluations, ...
        'BadObjectiveEvaluations',badEvaluations,'Finite',success,'Boundary',boundary, ...
        'MinimumState',physical.minimumState,'MinimumSf',physical.minimumSf, ...
        'Message',message,'Estimate',estimate);
    startRecords{startID}=row;
    if success && deviance < bestObjective
        bestObjective=deviance; best=estimate; selected=startID;
    end
end
fit.estimate=best; fit.deviance=bestObjective; fit.selectedStart=selected;
fit.starts=startRecords; fit.elapsedSeconds=toc(started);
fit.failed=selected==0;
fit.converged=false; fit.boundary=false; fit.minimumSf=NaN; fit.minimumState=NaN;
fit.nll=NaN; fit.sse=NaN; fit.rmseObserved=[NaN NaN]; fit.predicted=[];
if selected>0
    chosen=startRecords{selected};
    fit.converged=chosen.Exitflag>0; fit.boundary=chosen.Boundary;
    fit.minimumSf=chosen.MinimumSf; fit.minimumState=chosen.MinimumState;
    [predicted,~,~]=simulate(best,cfg);
    fit.predicted=predicted;
    lambda=max(predicted(2:end,columns),realmin);
    fit.nll=sum(lambda-data.*log(lambda)+gammaln(data+1),'all');
    fit.sse=sum((lambda-data).^2,'all');
    fit.rmseObserved=sqrt(mean((predicted(2:end,:)-observed(2:end,:)).^2,1));
end
fit.anyConverged=any(cellfun(@(x) x.Exitflag>0,startRecords));

    function values=residual(freeLog)
        fullLog=initialLog; fullLog(free)=freeLog;
        try
            [prediction,~,~]=simulate(exp(fullLog),cfg);
            values=poisson_residual(prediction(2:end,columns),data);
            values=values(:);
            if any(~isfinite(values)), error('synthetic:Residual','Nonfinite residual.'); end
        catch
            badEvaluations=badEvaluations+1;
            values=1e10*ones(numel(data),1);
        end
    end
end

function residual=poisson_residual(lambda,data)
lambda=max(double(lambda),realmin); data=double(data);
difference=lambda-data;
divergence=lambda;
positive=data>0;
positiveData=data(positive);
positiveLambda=lambda(positive);
positiveDifference=difference(positive);
relative=positiveDifference./positiveData;
stable=relative>-.99;
local=zeros(size(relative));
local(stable)=positiveData(stable).*(relative(stable)-log1p(relative(stable)));
local(~stable)=positiveDifference(~stable)+ ...
    positiveData(~stable).*log(positiveData(~stable)./positiveLambda(~stable));
divergence(positive)=local;
residual=sign(difference).*sqrt(2*max(divergence,0));
end

function profile=profile_parameter(means,target,parameter,reference,cfg)
grid=exp(linspace(log(cfg.lower(parameter)),log(cfg.upper(parameter)),15));
if reference.failed, error('synthetic:Reference','No expected-data reference fit.'); end
grid=unique(sort([grid reference.estimate(parameter)]));
starts=[cfg.starts;reference.estimate];
rows=cell(numel(grid),1);
for k=1:numel(grid)
    fitted=fit_target(means,target,cfg,starts,parameter,grid(k));
    rows{k}=struct('Value',grid(k),'ExpectedDeviance',fitted.deviance, ...
        'LR',fitted.deviance-reference.deviance,'Converged',fitted.converged, ...
        'AnyStartConverged',fitted.anyConverged,'BoundaryNuisance',fitted.boundary, ...
        'Failed',fitted.failed,'ReferenceAnchor',abs(log(grid(k)/reference.estimate(parameter)))<1e-10, ...
        'BelowReference',fitted.deviance < reference.deviance-1e-5, ...
        'NuisanceEstimate',fitted.estimate,'MinimumSf',fitted.minimumSf, ...
        'SSE',fitted.sse,'ElapsedSeconds',fitted.elapsedSeconds);
end
profile.rows=rows; profile.reference=reference; profile.threshold=3.841;
profile.meaning='Expected-data profile; LR crossing grid brackets are not precise confidence limits.';
end

function save_recovery(path,truthID,replicate,seed,truth,means,observed,fits,elapsed)
save(path,'truthID','replicate','seed','truth','means','observed','fits','elapsed','-v7');
end

function save_profile(path,profile,truthID,target,parameter)
save(path,'profile','truthID','target','parameter','-v7');
end

function write_protocol(cfg,protocolPath)
metadata=struct('Protocol',cfg.protocolID,'SourceProtocol',protocolPath, ...
    'DateTimeUTC',char(datetime('now','TimeZone','UTC')), ...
    'Implementation','MATLAB shared modeleq; bounded log-parameter Poisson-deviance lsqnonlin', ...
    'Lower',cfg.lower,'Upper',cfg.upper,'Starts',cfg.starts, ...
    'InitialObservation','Exact Q0/R0; excluded from likelihood', ...
    'GenerativeAssumption','Independent Poisson counts after day zero, idealized model-correct data', ...
    'ReplicateSeedRule','protocol.seeds(replicate) + 10000*truthID; identical observations for both fitting targets', ...
    'ProfileGrid','15 fixed log-spaced bound points plus estimated expected-data MLE anchor; five nuisance starts including fitted reference', ...
    'Profiles','Expected-data likelihood profiles; only qualitative closed/open/grid-bracket diagnostics', ...
    'Threshold',3.841,'MaximumWorkers',4,'ODE_RelTol',1e-8,'ODE_AbsTol',1e-9);
fid=fopen(fullfile(cfg.resultDir,'Synthetic_Protocol.json'),'w');
closer=onCleanup(@() fclose(fid));
fprintf(fid,'%s',jsonencode(metadata,PrettyPrint=true));
end

function verify_small_case(cfg)
[means,~,physical]=simulate([.45 .05 .10 100],cfg);
zero=poisson_residual(means(2:end,:),means(2:end,:));
if max(abs(zero),[],'all')>1e-8 || physical.minimumSf < -physical.roundoffTolerance
    error('synthetic:Verification','Expected-data objective or physical check failed.');
end
checkY=[0 1 10 100]; checkLambda=[.2 .8 .001 99];
expected=2*sum(checkLambda-checkY+checkY.*log(max(checkY,1)./checkLambda));
actual=sum(poisson_residual(checkLambda,checkY).^2);
if abs(expected-actual)>1e-9
    error('synthetic:Verification','Stable Poisson-deviance check failed.');
end
pilot=cfg; pilot.times=(0:20)';
pilot.optimizerOptions=optimoptions(cfg.optimizerOptions,'MaxIterations',50, ...
    'MaxFunctionEvaluations',400);
pilotMeans=simulate([.45 .05 .10 100],pilot);
fit=fit_target(pilotMeans,2,pilot,cfg.starts(1,:),[],[]);
if fit.failed || ~isfinite(fit.deviance) || fit.deviance>1e-4
    error('synthetic:Verification','Small expected-data joint fit failed to recover the observable trajectory.');
end
fprintf('Synthetic numeric verification passed: model physical, stable Poisson deviance, pilot joint-fit deviance %.6g.\n',fit.deviance);
end

function summarize(cfg,truths,expected)
names={'beta','beta_f','mu_f','I0'}; targets={'Q_only','joint_QR'};
fitRows={}; parameterRows={}; startRows={}; profileRows={}; profileSummary={}; fimRows={};
for truthID=1:size(truths,1)
    for replicate=1:cfg.replicates
        path=fullfile(cfg.resultDir,sprintf('Recovery_T%02d_R%02d.mat',truthID,replicate));
        if ~exist(path,'file'), continue; end
        loaded=load(path);
        for target=1:2
            fit=loaded.fits{target};
            expectedRMSE=[NaN NaN];
            if ~fit.failed, expectedRMSE=sqrt(mean((fit.predicted(2:end,:)-expected{truthID}(2:end,:)).^2,1)); end
            common=struct('Truth',truthID,'Replicate',replicate,'Seed',loaded.seed,'Target',string(targets{target}));
            row=common; row.Deviance=fit.deviance; row.FullNLL=fit.nll;
            row.Converged=fit.converged; row.AnyStartConverged=fit.anyConverged;
            row.Failed=fit.failed; row.Boundary=fit.boundary; row.SelectedStart=fit.selectedStart;
            row.ElapsedSeconds=fit.elapsedSeconds; row.MinimumSf=fit.minimumSf;
            row.RMSE_Observed_Q=fit.rmseObserved(1); row.RMSE_Observed_R=fit.rmseObserved(2);
            row.RMSE_Expected_Q=expectedRMSE(1); row.RMSE_Expected_R=expectedRMSE(2);
            for p=1:4, row.([names{p} '_estimate'])=fit.estimate(p); end
            fitRows{end+1}=row;
            for p=1:4
                item=common; item.Parameter=string(names{p}); item.True=truths(truthID,p);
                item.Estimate=fit.estimate(p); item.Error=fit.estimate(p)-truths(truthID,p);
                item.RelativeErrorPercent=100*item.Error/truths(truthID,p);
                item.Converged=fit.converged; item.Failed=fit.failed; item.Boundary=fit.boundary;
                parameterRows{end+1}=item;
            end
            for s=1:numel(fit.starts)
                item=common; entry=fit.starts{s};
                fields={'Start','Deviance','Exitflag','Iterations','FunctionEvaluations','BadObjectiveEvaluations','Finite','Boundary','MinimumSf','Message'};
                for k=1:numel(fields), item.(fields{k})=entry.(fields{k}); end
                for p=1:4, item.([names{p} '_estimate'])=entry.Estimate(p); end
                startRows{end+1}=item;
            end
        end
    end
    for target=1:2
        [~,singular,condition,rank]=information(truths(truthID,:),target,cfg);
        for k=1:4
            fimRows{end+1}=struct('Truth',truthID,'Target',string(targets{target}), ...
                'Direction',k,'WeightedLogJacobianSingularValue',singular(k), ...
                'InformationEigenvalue',singular(k)^2,'ConditionNumber',condition, ...
                'NumericalRank',rank,'Regularized',false);
        end
        for p=1:4
            path=fullfile(cfg.resultDir,sprintf('Profile_T%02d_Target%d_Parameter%d.mat',truthID,target,p));
            if ~exist(path,'file'), continue; end
            loaded=load(path,'profile'); profile=loaded.profile;
            for k=1:numel(profile.rows)
                row=profile.rows{k};
                item=struct('Truth',truthID,'Target',string(targets{target}),'Parameter',string(names{p}));
                fields=fieldnames(row);
                for j=1:numel(fields)
                    if ~strcmp(fields{j},'NuisanceEstimate'), item.(fields{j})=row.(fields{j}); end
                end
                item.ReferenceDeviance=profile.reference.deviance;
                item.ReferenceConverged=profile.reference.converged;
                item.Threshold=3.841;
                profileRows{end+1}=item;
            end
            lr=cellfun(@(x) x.LR,profile.rows); values=cellfun(@(x) x.Value,profile.rows);
            anchor=profile.reference.estimate(p);
            valid=cellfun(@(x) x.Converged && ~x.Failed && isfinite(x.LR),profile.rows);
            lower=lr(values<anchor & valid); upper=lr(values>anchor & valid);
            lowerClosed=any(lower>3.841); upperClosed=any(upper>3.841);
            status='open_or_truncated_on_grid';
            if lowerClosed && upperClosed, status='closed_on_valid_explored_grid'; end
            if ~profile.reference.converged, status='unresolved_reference_optimizer'; end
            if any(cellfun(@(x) x.BelowReference,profile.rows)), status='reference_optimum_not_confirmed'; end
            profileSummary{end+1}=struct('Truth',truthID,'Target',string(targets{target}), ...
                'Parameter',string(names{p}),'ExpectedMLE',anchor, ...
                'ReferenceDeviance',profile.reference.deviance,'ReferenceConverged',profile.reference.converged, ...
                'LowerGridCrossing',lowerClosed,'UpperGridCrossing',upperClosed, ...
                'GridMinimum',min(values),'GridMaximum',max(values),'GridPoints',numel(values), ...
                'ProfileStatus',string(status),'AnyUnconvergedProfile',any(~cellfun(@(x) x.Converged,profile.rows)), ...
                'Threshold',3.841,'PreciseCIReported',false);
        end
    end
end
write_rows(fitRows,'Synthetic_Recovery_Fits.csv',cfg);
write_rows(parameterRows,'Synthetic_Recovery_Parameters.csv',cfg);
write_rows(startRows,'Synthetic_Recovery_All_Starts.csv',cfg);
write_rows(profileRows,'Synthetic_Expected_Profiles.csv',cfg);
write_rows(profileSummary,'Synthetic_Profile_Summary.csv',cfg);
write_rows(fimRows,'Synthetic_Unregularized_Information.csv',cfg);
if ~isempty(parameterRows)
    parameters=struct2table([parameterRows{:}]); summaryRows={};
    for truthID=1:size(truths,1)
        for target=1:2
            for p=1:4
                group=parameters(parameters.Truth==truthID & parameters.Target==targets{target} & parameters.Parameter==names{p},:);
                finite=isfinite(group.Estimate);
                summaryRows{end+1}=struct('Truth',truthID,'Target',string(targets{target}),'Parameter',string(names{p}), ...
                    'True',truths(truthID,p),'ExpectedReplicates',cfg.replicates,'SavedReplicates',height(group), ...
                    'FiniteEstimates',sum(finite),'ConvergedSelectedFits',sum(group.Converged), ...
                    'BoundaryFits',sum(group.Boundary),'FailedFits',sum(group.Failed), ...
                    'MeanEstimate',mean(group.Estimate,'omitnan'),'MedianEstimate',median(group.Estimate,'omitnan'), ...
                    'Bias',mean(group.Error,'omitnan'),'RMSE',sqrt(mean(group.Error.^2,'omitnan')), ...
                    'RelativeBiasPercent',mean(group.RelativeErrorPercent,'omitnan'), ...
                    'MedianAbsRelativeErrorPercent',median(abs(group.RelativeErrorPercent),'omitnan'));
            end
        end
    end
    write_rows(summaryRows,'Synthetic_Recovery_Summary.csv',cfg);
end
end

function [F,singular,condition,numericalRank]=information(parameters,target,cfg)
[means,~,~]=simulate(parameters,cfg); lambda=means(2:end,1:target);
J=zeros(numel(lambda),4); step=1e-4;
for p=1:4
    plus=parameters; minus=parameters;
    plus(p)=plus(p)*exp(step); minus(p)=minus(p)*exp(-step);
    yp=simulate(plus,cfg); ym=simulate(minus,cfg);
    derivative=(yp(2:end,1:target)-ym(2:end,1:target))/(2*step);
    J(:,p)=derivative(:);
end
weighted=J./sqrt(max(lambda(:),realmin));
singular=svd(weighted,'econ'); F=weighted'*weighted;
numericalRank=sum(singular>max(size(weighted))*eps(singular(1)));
if singular(end)==0, condition=Inf; else, condition=(singular(1)/singular(end))^2; end
end

function write_rows(rows,name,cfg)
if isempty(rows), return; end
writetable(struct2table([rows{:}]),fullfile(cfg.resultDir,name));
end
