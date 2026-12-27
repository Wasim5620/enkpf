function target = github_residual_workspace(country, filename)
%GITHUB_RESIDUAL_WORKSPACE Prefer a local rerun, then the frozen source MAT.
target = fullfile(github_country_output(country,'Results_EnKPF_LSM'),filename);
if isfile(target), return; end
target = fullfile(github_inputs_root(),'Data',country,'Results','Results_EnKPF_LSM',filename);
assert(isfile(target),'github:Workspace','Run the full_wave stage first; missing %s.',target);
fprintf('Using frozen residual-calibrated workspace: %s\n',target);
end
