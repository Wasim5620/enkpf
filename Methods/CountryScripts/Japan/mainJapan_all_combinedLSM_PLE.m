% Portable path/output adaptation; algorithm and numerical settings retained.
close all; clear;
rng(0);
addpath(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))),'Function'));


resultsDir = github_country_output('Japan','Results_LSM1');
if ~exist(resultsDir,'dir')
    mkdir(resultsDir);
end
figDir = github_country_output('Japan','Figures_LSM1');
if ~exist(figDir,'dir')
    mkdir(figDir);
end

%% === Load Data ===
Data = readtable(fullfile(github_inputs_root(),'Data','Case_Data','covid_data-Japan1.xlsx'));

% Extract 1st Peak (50:160)
Data_peak1 = Data(50:160,:);
Active1 = Data_peak1{:,"Active_cases"};
RecoverdAcc1 = Data_peak1{:,"RecAcc"};
Date1 = Data_peak1{:,"date"};

% Extract 2nd Peak (160:275)
Data_peak2 = Data(160:275,:);
Active2 = Data_peak2{:,"Active_cases"};
RecoverdAcc2 = Data_peak2{:,"RecAcc"};
Date2 = Data_peak2{:,"date"};

% Extract 3rd Peak (275:391)
Data_peak3 = Data(275:391,:);
Active3 = Data_peak3{:,"Active_cases"};
RecoverdAcc3 = Data_peak3{:,"RecAcc"};
Date3 = Data_peak3{:,"date"};

% Combine all data
Active_combined      = [Active1; Active2; Active3];
RecoverdAcc_combined = [RecoverdAcc1; RecoverdAcc2; RecoverdAcc3];
Date_combined        = [Date1; Date2; Date3];

z_1 = Active1';   % For single variable (Q only)
z_2 = Active2';
z_3 = Active3';

%% Common settings
y1fcn = @(x,params) x(:,4);   % Only Active Cases

N_pop = 12.58e07;
Q0 = Active1(1); R0 = RecoverdAcc1(1);
x0fcn_1 = @(params) [N_pop, N_pop-Q0-R0-params(4), params(4), Q0, R0];
params1 = [0.2,0.3,0.01,50]; %beta beta_f mu_f and I_0 

% params1 = [0.8354, 0.9435, 1.2096, 22];
tobs1 = length(Active1); T1 = 1:tobs1;
tobs2 = length(Active2); T2 = 1:tobs2;

Q20 = Active2(1); R20 = RecoverdAcc2(1);
Q30 = Active3(1); R30 = RecoverdAcc3(1);
tobs3 = length(Active3); T3 = 1:tobs3;

%% ====================== LSM METHOD (Only Q) ======================
disp('=== Running LSM Estimation (Only Q) ===');


[paramests1_LSM, ~] = fminsearch(@(p) sirCost_LSM(T1,p,Active1,x0fcn_1,y1fcn, @modeleq), params1, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests1_LSM = abs(paramests1_LSM);

[~,x_synthetic1_LSM] = ode45(@modeleq,T1,[x0fcn_1(paramests1_LSM), paramests1_LSM],[],paramests1_LSM);
y1est1_LSM = y1fcn(x_synthetic1_LSM,paramests1_LSM);

S20 = x_synthetic1_LSM(end,2);
x0fcn_2 = @(params) [N_pop, S20, params(4), Q20, R20];

[paramests2_LSM, ~] = fminsearch(@(p) sirCost_LSM(T2,p,Active2,x0fcn_2,y1fcn, @modeleq), paramests1_LSM, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests2_LSM = abs(paramests2_LSM);

[~,x_synthetic2_LSM] = ode45(@modeleq,T2,[x0fcn_2(paramests2_LSM), paramests2_LSM],[],paramests2_LSM);
y1est2_LSM = y1fcn(x_synthetic2_LSM,paramests2_LSM);

S30 = x_synthetic2_LSM(end,2);
x0fcn_3 = @(params) [N_pop, S30, params(4), Q30, R30];

[paramests3_LSM, ~] = fminsearch(@(p) sirCost_LSM(T3,p,Active3,x0fcn_3,y1fcn, @modeleq), paramests2_LSM, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests3_LSM = abs(paramests3_LSM);

[~,x_synthetic3_LSM] = ode45(@modeleq,T3,[x0fcn_3(paramests3_LSM), paramests3_LSM],[],paramests3_LSM);
y1est3_LSM = y1fcn(x_synthetic3_LSM,paramests3_LSM);

x_est_LSM = [x_synthetic1_LSM', x_synthetic2_LSM', x_synthetic3_LSM'];

%% ====================== PLE METHOD (Only Q) ======================
disp('=== Running PLE Estimation (Only Q) ===');




[paramests1, ~] = fminsearch(@(p) sirCost(T1,p,Active1,x0fcn_1,y1fcn, @modeleq), paramests1_LSM, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests1 = abs(paramests1);

[~,x_synthetic1] = ode45(@modeleq,T1,[x0fcn_1(paramests1), paramests1],[],paramests1);
y1est1_PLE = y1fcn(x_synthetic1,paramests1);

% Wave 2

S20 = x_synthetic1(end,2);
x0fcn_2 = @(params) [N_pop, S20, params(4), Q20, R20];


[paramests2, ~] = fminsearch(@(p) sirCost(T2,p,Active2,x0fcn_2,y1fcn, @modeleq), paramests1, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests2 = abs(paramests2);

[~,x_synthetic2] = ode45(@modeleq,T2,[x0fcn_2(paramests2), paramests2],[],paramests2);
y1est2_PLE = y1fcn(x_synthetic2,paramests2);

% Wave 3

S30 = x_synthetic2(end,2);
x0fcn_3 = @(params) [N_pop, S30, params(4), Q30, R30];


[paramests3, ~] = fminsearch(@(p) sirCost(T3,p,Active3,x0fcn_3,y1fcn, @modeleq), paramests2, ...
    optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000));
paramests3 = abs(paramests3);

[~,x_synthetic3] = ode45(@modeleq,T3,[x0fcn_3(paramests3), paramests3],[],paramests3);
y1est3_PLE = y1fcn(x_synthetic3,paramests3);

x_est_PLE = [x_synthetic1', x_synthetic2', x_synthetic3'];


%% ====================== COMBINED PLOT (Only Q) ======================
% Get colors
pl = plot(1:5,1:5,1:5,1:5); c = get(pl,'Color'); close(gcf);

fig1 = figure('Position',[360 98 720 320]);
hold on; grid on;




plot(Date_combined, Active_combined, 'k-o', 'MarkerSize',1.2, 'LineWidth',1.5, 'DisplayName','True Data');
plot(Date_combined, x_est_PLE(4,:), 'Color',c{1}, 'LineWidth',2.2, 'LineStyle','--', 'DisplayName','PLE');
plot(Date_combined, x_est_LSM(4,:),  'Color',c{2}, 'LineWidth',2.2, 'LineStyle','-.', 'DisplayName','LSM');

xlabel('Time (days)','FontWeight','bold','FontSize',16);
ylabel('Active Cases, Q','FontWeight','bold','FontSize',16);
legend('Location','NW','FontSize',11,'Box','off');
xline(Date1(end), '--k', '2nd wave start','HandleVisibility','off');
xline(Date2(end), '--k', '3rd wave start','HandleVisibility','off');
axis tight; 
box on;
tightfig(gcf);

exportgraphics(fig1, fullfile(figDir,'Jap_Combined_OnlyQ.png'),'Resolution',300);
close(fig1);

%% ====================== METRICS TABLES ======================

%% RMSE
rmse1_PLE = sqrt(mean((Active1 - y1est1_PLE).^2));
rmse2_PLE = sqrt(mean((Active2 - y1est2_PLE).^2));
rmse3_PLE = sqrt(mean((Active3 - y1est3_PLE).^2));
rmse_all_PLE = sqrt(mean((Active_combined - [y1est1_PLE; y1est2_PLE; y1est3_PLE]).^2));

rmse1_LSM = sqrt(mean((Active1 - y1est1_LSM).^2));
rmse2_LSM = sqrt(mean((Active2 - y1est2_LSM).^2));
rmse3_LSM = sqrt(mean((Active3 - y1est3_LSM).^2));
rmse_all_LSM = sqrt(mean((Active_combined - [y1est1_LSM; y1est2_LSM; y1est3_LSM]).^2));

Wave = ["Wave 1"; "Wave 2"; "Wave 3"; "Overall"];
RMSE_Table = table(Wave, ...
    [rmse1_PLE; rmse2_PLE; rmse3_PLE; rmse_all_PLE], ...
    [rmse1_LSM; rmse2_LSM; rmse3_LSM; rmse_all_LSM], ...
    'VariableNames',{'Wave','RMSE_PLE','RMSE_LSM'});

disp('=== RMSE Comparison (Only Q) ===')
disp(RMSE_Table)

%% AIC
k = numel(paramests1);

% PLE
NLL1 = sum(max(y1est1_PLE,eps) - Active1.*log(max(y1est1_PLE,eps)) + gammaln(Active1+1));
AIC1_PLE = 2*k + 2*NLL1;
NLL2 = sum(max(y1est2_PLE,eps) - Active2.*log(max(y1est2_PLE,eps)) + gammaln(Active2+1));
AIC2_PLE = 2*k + 2*NLL2;
NLL3 = sum(max(y1est3_PLE,eps) - Active3.*log(max(y1est3_PLE,eps)) + gammaln(Active3+1));
AIC3_PLE = 2*k + 2*NLL3;
NLL_all = sum(max([y1est1_PLE; y1est2_PLE; y1est3_PLE],eps) - Active_combined.*log(max([y1est1_PLE; y1est2_PLE; y1est3_PLE],eps)) + gammaln(Active_combined+1));
AIC_all_PLE = 2*k + 2*NLL_all;

% LSM
NLL1 = sum(max(y1est1_LSM,eps) - Active1.*log(max(y1est1_LSM,eps)) + gammaln(Active1+1));
AIC1_LSM = 2*k + 2*NLL1;
NLL2 = sum(max(y1est2_LSM,eps) - Active2.*log(max(y1est2_LSM,eps)) + gammaln(Active2+1));
AIC2_LSM = 2*k + 2*NLL2;
NLL3 = sum(max(y1est3_LSM,eps) - Active3.*log(max(y1est3_LSM,eps)) + gammaln(Active3+1));
AIC3_LSM = 2*k + 2*NLL3;
NLL_all = sum(max([y1est1_LSM; y1est2_LSM; y1est3_LSM],eps) - Active_combined.*log(max([y1est1_LSM; y1est2_LSM; y1est3_LSM],eps)) + gammaln(Active_combined+1));
AIC_all_LSM = 2*k + 2*NLL_all;

AIC_Table = table(Wave, ...
    [AIC1_PLE; AIC2_PLE; AIC3_PLE; AIC_all_PLE], ...
    [AIC1_LSM; AIC2_LSM; AIC3_LSM; AIC_all_LSM], ...
    'VariableNames',{'Wave','AIC_PLE','AIC_LSM'});

disp('=== AIC Comparison (Only Q) ===')
disp(AIC_Table)

%% Parameters Table
%% Parameters Table
Parameter_Table = table( ...
    [1;2;3], ...
    [paramests1(1); paramests2(1); paramests3(1)], ...
    [paramests1(2); paramests2(2); paramests3(2)], ...
    [paramests1(3); paramests2(3); paramests3(3)], ...
    [paramests1(4); paramests2(4); paramests3(4)], ...
    [paramests1_LSM(1); paramests2_LSM(1); paramests3_LSM(1)], ...
    [paramests1_LSM(2); paramests2_LSM(2); paramests3_LSM(2)], ...
    [paramests1_LSM(3); paramests2_LSM(3); paramests3_LSM(3)], ...
    [paramests1_LSM(4); paramests2_LSM(4); paramests3_LSM(4)], ...
    'VariableNames',{'Wave','beta_PLE','beta_f_PLE','mu_f_PLE','I0_PLE', ...
                     'beta_LSM','beta_f_LSM','mu_f_LSM','I0_LSM'});

disp('=== Parameters Comparison (fitting only Q) ===')
disp(Parameter_Table)

writetable(RMSE_Table, fullfile(resultsDir,'Japan_combinedLSM_PLE_tables.xlsx'),'Sheet','RMSE');
writetable(AIC_Table, fullfile(resultsDir,'Japan_combinedLSM_PLE_tables.xlsx'),'Sheet','AIC');
writetable(Parameter_Table, fullfile(resultsDir,'Japan_combinedLSM_PLE_tables.xlsx'),'Sheet','Parameters');
