function cases = amm_prepare_cases(root)
%AMM_PREPARE_CASES Cache training-only initializers for locked AMM validation.
root=char(root); addpath(fullfile(root,'Function'));
out=fullfile(root,'Results','Reproduction','AMM_Validation','fits');
if ~exist(out,'dir'), mkdir(out); end
protocol=jsondecode(fileread(fullfile(github_inputs_root(),'Data','Protocols','AMM_Validation_protocol.json')));
countries={'Korea','Japan','Pakistan'};
files={'Coviddata-korea1.xlsx','covid_data-Japan1.xlsx','covid_data-pak1.xlsx'};
recoveries={'Rec_Acc','RecAcc','RecAcc'};
populations=[52e6,125.8e6,221e6];
starts={[.8354,.9435,1.2096,22],[.1,.1,.01,20],[.1,.3,.01,22]};
countryCases=cell(1,3);
parfor countryIndex=1:3
    country=countries{countryIndex};
    data=readtable(fullfile(github_inputs_root(),'Data','Case_Data',files{countryIndex}));
    rows=protocol.wave_rows_one_based_inclusive.(country);
    localCases=cell(1,9); ci=0; S0=NaN;
    for wave=1:3
        r=rows(wave,1):rows(wave,2);
        z=[data.Active_cases(r),data.(recoveries{countryIndex})(r)]';
        dates=data.date(r);
        N=populations(countryIndex); Q0=z(1,1); R0=z(2,1);
        if any(~isfinite(z),'all') || any(z<0,'all')
            error('amm:Data','Invalid observations in %s wave %d.',country,wave);
        end
        for fractionIndex=1:3
            frac=protocol.training_fractions(fractionIndex);
            nt=round(frac*size(z,2));
            id=sprintf('%s_W%d_F%02d',country,wave,round(100*frac));
            cache=fullfile(out,[id '.mat']);
            if exist(cache,'file')
                loaded=load(cache,'fit'); fit=loaded.fit;
            else
                fprintf('Fitting %s using %d training dates.\n',id,nt);
                fit=fit_one(N,Q0,R0,S0,z(:,1:nt),starts{countryIndex},protocol);
                save_fit(cache,fit);
            end
            ci=ci+1;
            localCases{ci}=struct('id',id,'country',country,'wave',wave, ...
                'fraction',frac,'train_days',nt,'total_days',size(z,2), ...
                'zTrain',z(:,1:nt),'zTest',z(:,nt+1:end),'dates',dates, ...
                'fit',fit,'horizon',min(28,size(z,2)-nt));
        end
        % Only earlier observations inform the next wave's susceptible pool.
        if wave<3
            id=sprintf('%s_W%d_PrecedingFull',country,wave);
            cache=fullfile(out,[id '.mat']);
            if exist(cache,'file')
                loaded=load(cache,'fit'); preceding=loaded.fit;
            else
                fprintf('Fitting preceding-wave state %s.\n',id);
                preceding=fit_one(N,Q0,R0,S0,z,starts{countryIndex},protocol);
                save_fit(cache,preceding);
            end
            S0=preceding.trajectory(end,2);
        end
    end
    countryCases{countryIndex}=localCases;
end
cases=[countryCases{1},countryCases{2},countryCases{3}];
save(fullfile(out,'all_cases.mat'),'cases','protocol','-v7');
records=cell(numel(cases),1);
for k=1:numel(cases)
    c=cases{k}; f=c.fit;
    records{k}=table(string(c.country),c.wave,c.fraction,c.train_days,c.total_days, ...
        f.p(1),f.p(2),f.p(3),f.p(4),f.info.weightedSSE, ...
        f.info.selectedConverged,f.info.selectedExitFlag,f.info.effectiveRank, ...
        f.info.regularizedDirections,f.info.cappedDirections, ...
        'VariableNames',{'Country','Wave','TrainingFraction','TrainDays','WindowDays', ...
        'Beta','BetaF','MuF','I0','WeightedSSE','Converged','ExitFlag', ...
        'InformationRank','RegularizedDirections','CappedDirections'});
    t=f.info.startTable;
    writetable(t,fullfile(out,[c.id '_Multistart.csv']));
end
writetable(vertcat(records{:}),fullfile(out,'Initializer_Diagnostics.csv'));
end

function fit=fit_one(N,Q0,R0,S0,z,start,protocol)
upper=protocol.parameter_upper(:)';
upper(4)=min(upper(4),max(1.01,N-Q0-R0));
opt=struct('ParameterLower',protocol.parameter_lower(:)', ...
    'ParameterUpper',upper,'StartParameters',start, ...
    'NumberStarts',protocol.fit_starts,'Seed',2026, ...
    'MaximumLogPriorSD',protocol.maximum_log_prior_sd, ...
    'MaximumIterations',protocol.fit_max_iterations, ...
    'MaximumFunctionEvaluations',protocol.fit_max_function_evaluations, ...
    'InformationRelativeFloor',1e-10);
x0=@(p) initial(N,Q0,R0,S0,p);
[p,trajectory,V,FIM,info]=fit_forecast_parameters(0:size(z,2)-1, ...
    z',x0,@modeleq,@(x,p) x(:,4:5),opt);
fit=struct('N',N,'Q0',Q0,'R0',R0,'S0',S0,'p',p, ...
    'trajectory',trajectory,'V',V,'FIM',FIM,'info',info);
end

function x=initial(N,Q0,R0,S0,p)
budget=N-Q0-R0-p(4);
if isnan(S0), S=budget; else, S=min(S0,budget); end
x=[N,S,p(4),Q0,R0];
end

function save_fit(path,fit)
save(path,'fit','-v7');
end
