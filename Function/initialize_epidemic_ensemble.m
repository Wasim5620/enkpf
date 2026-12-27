function [members, diagnostics] = initialize_epidemic_ensemble(x0fcn, params, covariance, n)
%INITIALIZE_EPIDEMIC_ENSEMBLE Couple each sampled I0 to its initial state.
% Parameters are [beta,beta_f,mu_f,I0]; physical states are [N,S,I,Q,R].
    params = abs(params(:));
    if numel(params) ~= 4 || n < 2 || any(~isfinite(params))
        error('initialize_epidemic_ensemble:Input', ...
            'The current model requires four finite parameters and at least two members.');
    end
    if ~isequal(size(covariance), [4, 4]) || any(~isfinite(covariance(:)))
        error('initialize_epidemic_ensemble:Covariance', ...
            'Parameter covariance must be a finite 4-by-4 matrix.');
    end
    theta = max(mvnrnd(params', (covariance + covariance') / 2, n)', 0);
    members = zeros(9, n);
    for member = 1:n
        physical = x0fcn(theta(:, member)');
        if numel(physical) ~= 5
            error('initialize_epidemic_ensemble:State', ...
                'Initial-state function must return [N,S,I,Q,R].');
        end
        members(:, member) = [physical(:); theta(:, member)];
    end
    [members, diagnostics] = project_epidemic_state(members);
    % If feasibility projection changes I(0), record its feasible value.
    members(9, :) = members(3, :);
end
