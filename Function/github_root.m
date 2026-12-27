function root = github_root()
%GITHUB_ROOT Resolve the local code/output root, not the external data root.
root = fileparts(fileparts(mfilename('fullpath')));
assert(isfolder(fullfile(root,'Function')) && isfolder(fullfile(root,'Methods')), ...
    'github:Root','Keep Function and Methods together in the code bundle.');
end
