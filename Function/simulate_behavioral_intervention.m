function [trajectory, details] = simulate_behavioral_intervention( ...
    times, initial_state, parameters, relative_change, activation_time, options)
%SIMULATE_BEHAVIORAL_INTERVENTION Switch beta_f at an explicit model time.
%   Output rows correspond exactly to TIMES. The physical state is carried
%   continuously across activation; only the augmented beta_f coordinate and
%   the beta_f used by the ODE change at activation. Before that time, the
%   original parameters apply. Use relative_change=0 and activation_time=Inf
%   for the baseline. TIMES is in days (the calendar origin is external).

if nargin < 6 || isempty(options)
    options = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'NonNegative', 1:9);
end
times = times(:);
parameters = parameters(:);
initial_state = initial_state(:);
if numel(times) < 2 || any(~isfinite(times)) || any(diff(times) <= 0)
    error('Policy:InvalidTimes', 'Times must contain at least two increasing finite days.');
end
if numel(parameters) ~= 4 || any(~isfinite(parameters)) || any(parameters < 0)
    error('Policy:InvalidParameters', 'Expected four finite nonnegative parameters [beta,beta_f,mu_f,I0].');
end
if ~isscalar(relative_change) || ~isfinite(relative_change) || relative_change < -1
    error('Policy:InvalidChange', 'The relative beta_f change must be finite and at least -1.');
end
if ~isscalar(activation_time) || isnan(activation_time) || activation_time < times(1)
    error('Policy:InvalidActivation', 'Activation must be a scalar at or after the first model time.');
end
if numel(initial_state) == 5
    initial_state = [initial_state; parameters];
elseif numel(initial_state) == 9
    initial_state(6:9) = parameters;
else
    error('Policy:InvalidState', 'Initial state must have five physical or nine augmented coordinates.');
end
[initial_state, initial_diagnostics] = project_epidemic_state(initial_state);
changed_parameters = parameters;
changed_parameters(2) = parameters(2) * (1 + relative_change);
trajectory = zeros(numel(times), 9);
switch_diagnostics = initial_diagnostics;
switch_diagnostics.corrected_count = 0;

if relative_change == 0 || activation_time > times(end)
    baseline_solution = ode45(@(t,x) modeleq(t,x,parameters), ...
        [times(1), times(end)], initial_state, options);
    require_complete_solution(baseline_solution, times(end));
    trajectory = deval(baseline_solution, times).';
elseif activation_time == times(1)
    initial_state(7) = changed_parameters(2);
    intervention_solution = ode45(@(t,x) modeleq(t,x,changed_parameters), ...
        [times(1), times(end)], initial_state, options);
    require_complete_solution(intervention_solution, times(end));
    trajectory = deval(intervention_solution, times).';
else
    baseline_solution = ode45(@(t,x) modeleq(t,x,parameters), ...
        [times(1), activation_time], initial_state, options);
    require_complete_solution(baseline_solution, activation_time);
    before_activation = times < activation_time;
    trajectory(before_activation,:) = deval(baseline_solution, times(before_activation)).';
    [switch_state, switch_diagnostics] = project_epidemic_state( ...
        deval(baseline_solution, activation_time));
    switch_state(7) = changed_parameters(2);
    if activation_time == times(end)
        trajectory(end,:) = switch_state.';
    else
        intervention_solution = ode45(@(t,x) modeleq(t,x,changed_parameters), ...
            [activation_time, times(end)], switch_state, options);
        require_complete_solution(intervention_solution, times(end));
        after_activation = ~before_activation;
        trajectory(after_activation,:) = deval(intervention_solution, times(after_activation)).';
    end
end
[projected, output_diagnostics] = project_epidemic_state(trajectory.');
trajectory = projected.';
details = struct( ...
    'activation_time', activation_time, ...
    'activation_elapsed_days', activation_time - times(1), ...
    'relative_beta_f_change', relative_change, ...
    'baseline_beta_f', parameters(2), ...
    'intervention_beta_f', changed_parameters(2), ...
    'initial_projection_count', initial_diagnostics.corrected_count, ...
    'activation_projection_count', switch_diagnostics.corrected_count, ...
    'output_projection_count', output_diagnostics.corrected_count, ...
    'minimum_Sf', output_diagnostics.minimum_Sf);
end

function require_complete_solution(solution, requested_end)
if solution.x(end) < requested_end - 1e-10 * max(1, abs(requested_end)) ...
        || any(~isfinite(solution.y), 'all')
    error('Policy:IncompleteIntegration', ...
        'ODE integration did not reach day %.6g with finite states; no policy peak was exported.', ...
        requested_end);
end
end
