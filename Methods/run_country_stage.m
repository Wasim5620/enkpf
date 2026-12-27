function run_country_stage(stage,country)
%RUN_COUNTRY_STAGE Original analysis bodies, portable paths and isolated writes.
% stage: static_q, static_qr, full_wave, pf, policy, peak.
% Full-wave fits are stochastic reruns and need not equal archived realizations.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'Function'));
country = char(country); stage = char(stage);
names = {'Korea','Japan','Pakistan'}; folders = {'Korea','Japan','Pak'};
if strcmpi(country,'Pak'), country = 'Pakistan'; end
index = find(strcmpi(country,names),1);
assert(~isempty(index),'github:Country','Use Korea, Japan, or Pakistan.');
switch stage
    case 'static_q', file = ['main' names{index} '_all_combinedLSM_PLE.m'];
    case 'static_qr', file = ['main' names{index} '_all_combinedLSM_PLE2.m'];
    case 'full_wave', file = ['main' names{index} '_all_hybrid_LSM.m'];
    case 'pf', file = ['main' names{index} '_all_enkf_PF_LSM.m'];
    case 'policy', file = ['policy_' folders{index} '.m'];
    case 'peak'
        files = {'forecast_wave1_old.m','forecast_wave1_new.m','forecast_wave1.m'};
        file = files{index};
    otherwise, error('github:Stage','Use static_q, static_qr, full_wave, pf, policy or peak.');
end
source = fullfile(root,'Methods','CountryScripts',folders{index},file);
fprintf('Executing %s. Outputs stay under Results/Reproduction/CountryScripts.\n',source);
% Legacy scripts clear the base workspace. Keep launcher state in this function.
evalin('base',['run(''' strrep(source,'''','''''') ''');']);
end
