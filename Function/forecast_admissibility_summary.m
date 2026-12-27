function summary = forecast_admissibility_summary(method, phase, members, projectionCount)
%FORECAST_ADMISSIBILITY_SUMMARY One auditable row for a saved ensemble history.
% The first dimension contains N,S,I,Q,R followed by augmented parameters.
% Other dimensions can contain members and times in either order.
if nargin < 4
    projectionCount = 0;
end
if size(members, 1) < 5 || isempty(members)
    error('forecast_admissibility_summary:Shape', 'A nonempty state-by-member/time history is required.');
end
flat = reshape(double(members), size(members, 1), []);
sf = flat(1, :) - sum(flat(2:5, :), 1);
finiteMember = all(isfinite(flat), 1);
negativeMember = any(flat < 0, 1);
% Keep exact and tolerance-based counts: roundoff is not a physical excursion.
tolerance = 32 * eps(max(abs(flat(1, :)), 1));
negativeSfExact = sf < 0;
negativeSf = sf < -tolerance;
summary = table(string(method), string(phase), size(flat, 2), ...
    sum(~finiteMember), sum(negativeMember), sum(negativeSfExact), ...
    sum(negativeSf), min(sf), double(projectionCount), ...
    'VariableNames', {'Method', 'Period', 'MemberTimePoints', ...
    'NonfiniteMembers', 'NegativeCoordinateMembers', 'NegativeSfExact', ...
    'NegativeSfBeyondRoundoff', 'MinimumSf', 'ProjectionCorrections'});
if any(~finiteMember) || any(negativeMember) || any(negativeSf)
    error('forecast_admissibility_summary:PhysicalViolation', ...
        '%s %s history violates the finite, nonnegative physical domain.', method, phase);
end
end
