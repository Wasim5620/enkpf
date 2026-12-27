function [X, diagnostics] = amm_propagate_members(X, duration, maximumStep)
%AMM_PROPAGATE_MEMBERS Vectorized, physically admissible SS_fIQR RK4.
% X is [N,S,I,Q,R,beta,beta_f,mu_f,I0]-by-member in original units.
% Members whose trial stages leave the domain halve their own step. Only
% feasible stages are passed to the RHS. Roundoff-size domain excursions
% are projected before evaluating the RHS and counted explicitly.
if nargin < 3, maximumStep = 0.25; end
validateattributes(X,{'numeric'},{'real','finite','2d','nonempty'});
validateattributes(duration,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(maximumStep,{'numeric'},{'scalar','real','finite','positive','<=',0.25});
if size(X,1) ~= 9 || any(X(6:9,:) < 0,'all')
    error('amm:PropagationShape','Supply nine original-scale state/parameter coordinates.');
end
[X, initial] = project_epidemic_state(double(X));
n = size(X,2);
progress = zeros(1,n);
acceptedSteps = zeros(1,n);
rejectedSteps = zeros(1,n);
roundoffRepairs = zeros(1,n);
minimumStageSf = min(X(1,:)-sum(X(2:5,:),1));
while any(progress < duration-8*eps(max(duration,1)))
    active = find(progress < duration-8*eps(max(duration,1)));
    h = min(maximumStep,duration-progress(active));
    pending = true(size(active));
    while any(pending)
        local = find(pending);
        indices = active(local);
        [candidate, valid, repaired, stageSf] = trial(X(:,indices),h(local));
        minimumStageSf = min(minimumStageSf,stageSf);
        roundoffRepairs(indices) = roundoffRepairs(indices)+repaired;
        accepted = local(valid);
        if ~isempty(accepted)
            X(:,active(accepted)) = candidate(:,valid);
            progress(active(accepted)) = progress(active(accepted))+h(accepted);
            acceptedSteps(active(accepted)) = acceptedSteps(active(accepted))+1;
            pending(accepted) = false;
        end
        rejected = local(~valid);
        if ~isempty(rejected)
            rejectedSteps(active(rejected)) = rejectedSteps(active(rejected))+1;
            h(rejected) = h(rejected)/2;
            if any(h(rejected) < 1e-10)
                error('amm:RK4Domain','A member requires a step below 1e-10 day; inspect its parameters.');
            end
        end
    end
    if any(acceptedSteps > 100000)
        error('amm:RK4Cost','Excessive domain-preserving substeps.');
    end
end
[X, final] = project_epidemic_state(X);
diagnostics = struct('maximum_step',maximumStep, ...
    'accepted_steps',sum(acceptedSteps),'maximum_member_steps',max(acceptedSteps), ...
    'rejected_steps',sum(rejectedSteps),'roundoff_stage_repairs',sum(roundoffRepairs), ...
    'initial_projection_count',initial.corrected_count, ...
    'final_projection_count',final.corrected_count, ...
    'minimum_evaluated_stage_Sf',minimumStageSf, ...
    'minimum_final_Sf',min(X(1,:)-sum(X(2:5,:),1)));
end

function [candidate, valid, repairs, minimumSf] = trial(X,h)
n = size(X,2);
candidate = X;
repairs = zeros(1,n);
minimumSf = min(X(1,:)-sum(X(2:5,:),1));
k1 = rhs(X);
[stage, valid, repaired] = prepare_stage(X+.5*h.*k1);
repairs = repairs+repaired;
k2 = zeros(size(X));
if any(valid)
    minimumSf = min(minimumSf,min(stage(1,valid)-sum(stage(2:5,valid),1)));
    k2(:,valid) = rhs(stage(:,valid));
end
[stage, feasible, repaired] = prepare_stage(X+.5*h.*k2);
valid = valid & feasible; repairs = repairs+repaired;
k3 = zeros(size(X));
if any(valid)
    minimumSf = min(minimumSf,min(stage(1,valid)-sum(stage(2:5,valid),1)));
    k3(:,valid) = rhs(stage(:,valid));
end
[stage, feasible, repaired] = prepare_stage(X+h.*k3);
valid = valid & feasible; repairs = repairs+repaired;
k4 = zeros(size(X));
if any(valid)
    minimumSf = min(minimumSf,min(stage(1,valid)-sum(stage(2:5,valid),1)));
    k4(:,valid) = rhs(stage(:,valid));
end
[candidate, feasible, repaired] = prepare_stage(X+h.*(k1+2*k2+2*k3+k4)/6);
valid = valid & feasible; repairs = repairs+repaired;
end

function [X, feasible, repaired] = prepare_stage(X)
tolerance = 64*eps(max(abs(X(1,:)),1));
sf = X(1,:)-sum(X(2:5,:),1);
feasible = all(isfinite(X),1) & X(1,:)>0 ...
    & all(X(2:5,:)>=-tolerance,1) & sf>=-tolerance;
needsRepair = feasible & (any(X(2:5,:)<0,1) | sf<0);
repaired = double(needsRepair);
if any(needsRepair)
    X(:,needsRepair) = project_epidemic_state(X(:,needsRepair));
end
end

function d = rhs(X)
N=X(1,:); S=X(2,:); I=X(3,:); Q=X(4,:); R=X(5,:);
Sf=N-sum(X(2:5,:),1);
if any(Sf<0) || any(X(2:5,:)<0,'all')
    error('amm:UnphysicalStage','An inadmissible state reached the vectorized RHS.');
end
beta=X(6,:); betaF=X(7,:); muF=X(8,:);
birth=(5.9/1000)/365; death=(5.7/1000)/365;
infection=beta.*S.*I./N;
fearInfection=.02*beta.*Sf.*I./N;
awareness=betaF.*S.*(-expm1(-Q/1000));
relaxation=muF.*Sf.*(S+R)./N;
d=zeros(size(X));
d(1,:)=(birth-death)*N-.0221*Q;
d(2,:)=birth*N-infection-awareness+relaxation-death*S;
d(3,:)=infection+fearInfection-(.25+death)*I;
d(4,:)=.25*I-(death+1/14+.0221)*Q;
d(5,:)=Q/14-death*R;
end
