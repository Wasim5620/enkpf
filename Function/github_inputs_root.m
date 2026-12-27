function root = github_inputs_root()
%GITHUB_INPUTS_ROOT External scientific inputs; never used for rerun writes.
root = getenv('ENKPF_PUBLICATION_INPUT_ROOT');
if isempty(root)
    local = github_root(); candidate = fullfile(fileparts(local),'Github2026');
    if isfolder(fullfile(local,'Data')), root = local;
    elseif isfolder(fullfile(candidate,'Data')), root = candidate;
    else
        error('bundle:Setup','Run setup_matlab_figures(dataRoot) once in this MATLAB session.');
    end
end
assert(isfolder(fullfile(root,'Data')), 'bundle:InputRoot', ...
    'External input root has no Data folder: %s.',root);
end
