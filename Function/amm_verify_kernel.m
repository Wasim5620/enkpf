function amm_verify_kernel(root)
addpath(fullfile(root,'Function')); addpath(fullfile(root,'Function'));
protocol=jsondecode(fileread(fullfile(github_inputs_root(),'Data','Protocols','AMM_Validation_protocol.json')));
options=amm_options(protocol);
f=load(fullfile(root,'Results','Reproduction','AMM_Validation','fits','Korea_W1_F65.mat'),'fit');
fit=f.fit;
data=readtable(fullfile(github_inputs_root(),'Data','Case_Data','Coviddata-korea1.xlsx'));
z=[data.Active_cases(27:142),data.Rec_Acc(27:142)]';
% Solver comparison concerns numerical integration, not forecast selection.
stream=RandStream('mt19937ar','Seed',77);
X=repmat(fit.trajectory(end,:)',1,17);
X(6:9,:)=X(6:9,:).*exp(.1*randn(stream,4,17));
coarse=amm_propagate_members(X,7,.25);
fine=amm_propagate_members(X,7,.125);
reference=zeros(size(X));
for i=1:size(X,2)
    opt=odeset('RelTol',1e-10,'AbsTol',1e-11,'NonNegative',1:5);
    [~,path]=ode45(@(t,x) modeleq(t,x,X(6:9,i)'),[0,7],X(:,i),opt);
    reference(:,i)=path(end,:)';
end
relative=max(abs(coarse(1:5,:)-reference(1:5,:))./max(abs(reference(1:5,:)),1),[],'all');
refinement=max(abs(coarse(1:5,:)-fine(1:5,:))./max(abs(fine(1:5,:)),1),[],'all');
assert(relative<1e-3,'RK4 discrepancy exceeds declared numerical tolerance.');
% Verify explicit-draw wrapper agrees with the existing conventional update.
Z=[X(1:5,:);log(X(6:9,:))]; y=mean(X(4:5,:),2); R=diag(max(.1*y,1).^2);
[~,tmp]=amm_tempered_analysis(Z,y,R,struct(),.1,zeros(4,size(X,2)));
columns=4; if tmp.Gamma==1, columns=2; end
rng(7301,'twister'); u=rand(); normals=randn(columns,size(X,2));
supplied=zeros(4,size(X,2)); supplied(1:columns,:)=normals;
rng(7301,'twister'); old=tempered_enkpf_analysis(Z,y,R,struct());
new=amm_tempered_analysis(Z,y,R,struct(),u,supplied);
temperedDifference=max(abs(old-new),[],'all');
assert(temperedDifference<1e-8,'Reference wrapper differs from original algebra/draws.');
% Two fixed seeds verify finite execution without tuning on their test scores.
tic;
globalBefore=rng;
a=amm_run_matched_case(fit,z,14,options,202601);
globalAfter=rng; assert(isequal(globalBefore,globalAfter),'Global RNG changed.');
b=amm_run_matched_case(fit,z,14,options,202602);
elapsed=toc;
for m=1:numel(options.Methods)
    name=options.Methods{m}; d=a.(name).diagnostics;
    assert(all(isfinite(a.(name).forecast_predictive),'all'));
    assert(d.MinimumSf>=0 && d.MinimumComponent>=0);
    assert(abs(sum(a.(name).forecast_weights)-1)<1e-12);
    assert(abs(sum(a.(name).predictive_weights)-1)<1e-12);
    assert(~isequal(a.(name).forecast_latent,b.(name).forecast_latent));
end
verification=struct('SolverMaximumRelativeError',relative, ...
    'StepHalvingMaximumRelativeDifference',refinement, ...
    'TemperedWrapperMaximumAbsoluteDifference',temperedDifference, ...
    'TwoSeedSixArmRuntimeSeconds',elapsed,'GlobalRNGUnchanged',true, ...
    'FiniteAndPhysicallyAdmissible',true,'PilotUsedForTuning',false);
save(fullfile(root,'Results','Reproduction','AMM_Validation','Kernel_Verification.mat'),'verification');
fid=fopen(fullfile(root,'Results','Reproduction','AMM_Validation','Kernel_Verification.json'),'w');
fprintf(fid,'%s',jsonencode(verification,PrettyPrint=true)); fclose(fid);
disp(verification);
end
