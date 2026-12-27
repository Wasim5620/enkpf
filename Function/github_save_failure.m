function github_save_failure(path, failure)
%GITHUB_SAVE_FAILURE Failure-only I/O outside parfor workspace transparency.
% Numerical states, random draws and successful-run results are untouched.
save(path,'failure','-v7');
end
