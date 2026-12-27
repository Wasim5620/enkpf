function diagnostics = epidemic_constraint_diagnostics(initial, n_times)
%EPIDEMIC_CONSTRAINT_DIAGNOSTICS Common reporting fields for all filters.
    diagnostics.constraint_method = 'Euclidean capped-simplex projection at fixed N';
    diagnostics.initial_corrected_members = initial.corrected_count;
    diagnostics.initial_minimum_Sf = initial.minimum_Sf;
    diagnostics.prediction_corrected_members = zeros(1, n_times);
    diagnostics.analysis_corrected_members = zeros(1, n_times);
    diagnostics.resampling_corrected_members = zeros(1, n_times);
    diagnostics.minimum_Sf = zeros(1, n_times);
    diagnostics.minimum_population = zeros(1, n_times);
    diagnostics.initial_observation_at_elapsed_day_zero = true;
end
