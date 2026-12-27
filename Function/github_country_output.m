function target = github_country_output(country, subfolder)
%GITHUB_COUNTRY_OUTPUT Isolated outputs; frozen evidence is never replaced.
assert(any(strcmp(country,{'Korea','Japan','Pak'})),'github:Country','Unknown country.');
assert(isempty(regexp(subfolder,'(^|[/\\])\.\.([/\\]|$)','once')), ...
    'github:Path','A subfolder may not escape the reproduction directory.');
target = fullfile(github_root(),'Results','Reproduction','CountryScripts',country,subfolder);
if ~isfolder(target), mkdir(target); end
end
