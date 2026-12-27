function state = propagate_epidemic_state(model, tspan, state, params)
%PROPAGATE_EPIDEMIC_STATE RK4 propagation with physical-domain step control.
% Reject a step whose intermediate stages leave the physical domain, rather
% than evaluating disease/behavior fluxes using a negative S_f or compartment.
% Projection after an accepted step removes numerical roundoff only.
    state = project_epidemic_state(state(:));
    params = max(params(:), 0);
    current = tspan(1);
    stop = tspan(end);
    if stop < current || any(~isfinite(params))
        error('propagate_epidemic_state:Input', 'Invalid propagation interval or parameters.');
    end
    nominal_step = min(1, stop - current);
    steps = 0;
    while current < stop
        step = min(nominal_step, stop - current);
        accepted = false;
        while ~accepted
            k1 = model(current, state, params);
            stage2 = state + step * k1 / 2;
            if feasible(stage2)
                k2 = model(current + step / 2, stage2, params);
                stage3 = state + step * k2 / 2;
                if feasible(stage3)
                    k3 = model(current + step / 2, stage3, params);
                    stage4 = state + step * k3;
                    if feasible(stage4)
                        k4 = model(current + step, stage4, params);
                        candidate = state + step * (k1 + 2*k2 + 2*k3 + k4) / 6;
                        accepted = feasible(candidate);
                    end
                end
            end
            if ~accepted
                step = step / 2;
                if step < 1e-8
                    error('propagate_epidemic_state:StepFailure', ...
                        'RK4 could not maintain the physical state domain. Inspect parameter/process covariance.');
                end
            end
        end
        state = project_epidemic_state(candidate);
        current = current + step;
        steps = steps + 1;
        if steps > 100000
            error('propagate_epidemic_state:TooManySteps', ...
                'Excessive ODE substeps; inspect the sampled parameter ranges.');
        end
    end
end

function valid = feasible(state)
    tolerance = 1e-10 * max(1, abs(state(1)));
    valid = all(isfinite(state)) && state(1) > 0 ...
        && all(state(2:5) >= -tolerance) ...
        && state(1) - sum(state(2:5)) >= -tolerance;
end
