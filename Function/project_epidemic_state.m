function [X, diagnostics] = project_epidemic_state(X)
%PROJECT_EPIDEMIC_STATE Enforce the SS_fIQR model's physical state domain.
% Each column is [N; S; I; Q; R; optional nonnegative parameters].
% N is kept fixed (except for a one-person positivity floor). S,I,Q,R are
% projected onto {c >= 0, sum(c) <= N}, using the Euclidean projection onto
% a capped simplex. Thus the implicit S_f = N-S-I-Q-R is nonnegative.
% This is a numerical constraint, not evidence for a Gaussian posterior.

    if ~isnumeric(X) || ~isreal(X) || size(X, 1) < 5 || isempty(X)
        error('project_epidemic_state:Shape', ...
            'Supply state columns with at least five rows: N,S,I,Q,R.');
    end
    if any(~isfinite(X(:)))
        error('project_epidemic_state:Nonfinite', ...
            'Nonfinite state or parameter detected; inspect the covariance and ODE propagation.');
    end

    before = X;
    sf_before = X(1, :) - sum(X(2:5, :), 1);
    X = max(X, 0);
    X(1, :) = max(X(1, :), 1);
    needs_mass_projection = sum(X(2:5, :), 1) > X(1, :);
    for member = find(needs_mass_projection)
        population = X(1, member);
        compartments = X(2:5, member);
        sorted = sort(compartments, 'descend');
        offsets = (cumsum(sorted) - population) ./ (1:4)';
        active = find(sorted > offsets, 1, 'last');
        compartments = max(compartments - offsets(active), 0);

        % Remove any positive roundoff excess so recomputed S_f is >= 0.
        excess = sum(compartments) - population;
        if excess > 0
            [~, largest] = max(compartments);
            compartments(largest) = max(0, ...
                compartments(largest) - excess - eps(population));
        end
        X(2:5, member) = compartments;
    end

    diagnostics.changed_members = any(X ~= before, 1);
    diagnostics.corrected_count = nnz(diagnostics.changed_members);
    diagnostics.negative_Sf_before_count = nnz(sf_before < 0);
    diagnostics.minimum_Sf = min(X(1, :) - sum(X(2:5, :), 1));
    diagnostics.maximum_absolute_change = max(abs(X(:) - before(:)));
end
