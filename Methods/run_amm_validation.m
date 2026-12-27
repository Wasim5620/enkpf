function run_amm_validation(options)
%RUN_AMM_VALIDATION Earlier exploratory log-coordinate controlled benchmark.
% Separate from the current840-run comparison; not silently pooled with it.
% Default only reports the available full protocol; models require an opt-in.
arguments
    options.RunModels (1,1) logical = false
    options.Mode (1,:) char = 'all'
end
root = fileparts(fileparts(mfilename('fullpath'))); addpath(fullfile(root,'Function'));
source = fullfile(github_inputs_root(),'Data','Protocols','AMM_Validation_protocol.json');
assert(isfile(source),'github:Protocol','Missing complete AMM configuration.');
if ~options.RunModels
    fprintf('Earlier AMM protocol available at %s. No model executed.\n',source);
    return;
end
assert(any(strcmp(options.Mode,{'all','primary','sensitivity','legacy'})),'github:Mode','Unknown earlier AMM mode.');
out = fullfile(root,'Results','Reproduction','AMM_Validation');
protocol = struct('ID','Github2026_RelocatedAMM_v1','ParentConfigurationSHA256',mv_hash(source,true), ...
    'SourceInventory',github_source_inventory(), ...
    'Scope','Path-relocated earlier exploratory benchmark, separate from main840-run study.');
github_lock_protocol(out,protocol);
amm_prepare_cases(root); amm_verify_kernel(root); amm_run_benchmark(root,options.Mode);
end
