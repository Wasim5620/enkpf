function dxdt =  modeleq(~ ,x,params)
        %% known Parameters
%% parameters

Lambda = (5.9/1000)*(1/365);
% mu    =(1/83)*(1/365);
mu = (5.7/1000)*(1/365);
rbeta = 0.02;
gamma  = 1/4;
alpha  = 1/14;
mmu   = 0.0221; %mortality rate due to disease
delta = 1/1000;
%% Variables
N =x(1);
S =x(2);
I =x(3);
Q =x(4);
R =x(5);
Sf = N -(S + I + Q + R);
%parameters that we want to estimate
beta=params(1);
betaf=params(2);
muf=params(3);




dxdt = zeros(9,1); %column vector for the state variables
dxdt(1) = Lambda*N - mu*N-mmu*Q;
dxdt(2) = Lambda*N - (beta*S*I /N) - betaf*S*(1-exp(-delta*Q)) + ((muf*Sf*(S+R))/N) - mu*S;
% dxdt(2) = -(rbeta*beta*Sf*I /N) + betaf*S*(1-exp(-delta*Q))-((muf*Sf*(S+R))/N)-mu*Sf;
dxdt(3) = (beta*S*I/ N)+(rbeta*beta*Sf*I/ N)-(gamma+mu)*I;
dxdt(4) = gamma*I-(mu+alpha+mmu)*Q;
dxdt(5) = alpha*Q-mu*R;
  for j=1:4
    dxdt(5+j) = 0;
  end
end
