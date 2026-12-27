function [Xa,info]=lc_etkf_analysis(X,y,R,power)
%LC_ETKF_ANALYSIS Symmetric ETKF; Chustagulprom et al.2016 eq25-28.
% H selects Q,R. No projection inside this algebraic analysis function.
if nargin<4, power=1; end
n=size(X,2); A=X-mean(X,2); Y=A(4:5,:);
if power==0, Xa=X; info.MinimumEigenvalue=1; return; end
L=chol((R+R')/2,'lower'); W=L\Y;
C=eye(n)+power/(n-1)*(W'*W); C=(C+C')/2;
[U,D]=eig(C,'vector');
if any(~isfinite(D))||min(D)<=0, error('lc:ETKFCovariance','Invalid square-root eigenvalues.'); end
S=(U.*(D'.^(-.5)))*U'; S=(S+S')/2;
innovation=y-mean(X(4:5,:),2);
rhs=power/(n-1)*(W'*(L\innovation));
weights=C\rhs;
Xa=mean(X,2)+A*weights+A*S;
info.MinimumEigenvalue=min(D);
info.MeanWeights=weights; info.Transform=S;
end
