function entries = github_source_inventory()
%GITHUB_SOURCE_INVENTORY Path-independent scientific source hashes for reruns.
root = github_root(); files = [dir(fullfile(root,'Function','*.m'));dir(fullfile(root,'Methods','*.m'))];
entries = struct('Path',{},'SHA256',{});
for k = 1:numel(files)
    path = fullfile(files(k).folder,files(k).name);
    relative = strrep(strrep(path,[root filesep],''),'\','/');
    entries(end+1) = struct('Path',relative,'SHA256',mv_hash(path,true)); %#ok<AGROW>
end
end
