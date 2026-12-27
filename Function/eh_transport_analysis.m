function [Xa,info]=eh_transport_analysis(X,y,R,targetFraction,beta,coordinateScales)
%LC_TRANSPORT_ANALYSIS Published PF-first ETPF-ETKF equation implementation.
% Chustagulprom, Reich & Reinhardt2016 eq25-40, arxiv.org/abs/1509.06669.
% Exact LP replaces FastEMD. Raw or fixed training-only scaled coordinate cost.
% Infinite scale omits a coordinate; unit scales reproduce the prior raw arm.
% beta0 disables optional rejuvenation; beta.2 uses eq40 whole-vector noise.
if nargin<6,coordinateScales=ones(size(X,1),1);end
n=size(X,2); priorAnomalies=X-mean(X,2);
L=chol((R+R')/2,'lower'); q=sum((L\(y-X(4:5,:))).^2,1);
target=targetFraction*n;
if ess_at(1)>=target
    pfPower=1;
else
    lo=0; hi=1;
    for k=1:45
        middle=(lo+hi)/2;
        if ess_at(middle)>=target, lo=middle; else, hi=middle; end
    end
    pfPower=lo;
end
w=weights_at(pfPower);
if pfPower<=1e-12
    T=eye(n); transformed=X; lpViolation=0; cost=0; lpIterations=0;
else
    % Pairwise subtraction avoids catastrophic cancellation of large N terms.
    costMatrix=zeros(n,n);
    for row=1:size(X,1)
        differences=(X(row,:)'-X(row,:))/coordinateScales(row); costMatrix=costMatrix+differences.^2;
    end
    scale=max(costMatrix,[],'all');
    if scale==0
        T=repmat(w(:),1,n); transformed=X*T; lpViolation=0; cost=0; lpIterations=0;
    else
        costs=costMatrix(:)/scale;
        % Column-major vec(T): row sums Nw; column sums1; drop one redundant equation.
        Arow=kron(sparse(ones(1,n)),speye(n));
        Acol=kron(speye(n),sparse(ones(1,n)));
        Aeq=[Arow;Acol(1:n-1,:)]; beq=[n*w(:);ones(n-1,1)];
        opts=optimoptions('linprog','Display','none','Algorithm','dual-simplex-highs', ...
            'ConstraintTolerance',1e-9,'OptimalityTolerance',1e-9);
        [solution,~,flag,output]=linprog(costs,[],[],Aeq,beq,zeros(n*n,1),[],opts);
        if flag<=0, error('lc:TransportSolve','Transport LP failed: %s',output.message); end
        T=reshape(solution,n,n);
        lpViolation=max([max(abs(sum(T,2)-n*w(:))),max(abs(sum(T,1)-1)),max(-T,[],'all')]);
        if lpViolation>1e-6, error('lc:TransportMass','Transport mass residual%g.',lpViolation); end
        transformed=X*T; cost=sum(costMatrix.*T,'all'); lpIterations=output.iterations;
    end
end
% Recompute ensemble moments at Xh; likelihood powers sum exactly to one.
[Xa,etkf]=lc_etkf_analysis(transformed,y,R,1-pfPower);
if beta>0
    noise=randn(n,n); noise=noise-mean(noise,2);
    Xa=Xa+beta/sqrt(n-1)*priorAnomalies*noise;
end
info=struct('PFPower',pfPower,'ESS',1/sum(w.^2),'TransportMassError',lpViolation, ...
 'TransportCost',cost,'LPIterations',lpIterations,'Weights',w,'Transform',T, ...
 'RejuvenationBeta',beta,'RemainingETKF',etkf);
    function w0=weights_at(a)
        logw=-.5*a*q; w0=exp(logw-max(logw)); w0=w0/sum(w0);
    end
    function value=ess_at(a)
        w0=weights_at(a); value=1/sum(w0.^2);
    end
end
