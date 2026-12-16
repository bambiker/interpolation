% FAST_CUTHI_EXAMPLE  Example for Fast CUTHI (MATLAB or GNU Octave).
% Same test stations in every language version, so the outputs can be compared.
i = (1:60).';
x = 200 * mod(0.7548776662 * i, 1) - 50;
y = 200 * mod(0.5698402910 * i, 1) - 50;
stations = [x, y, y.^2 - x.^2];

params = [0.5 2; 1 0];
queries = [0 0; 37.5 -12.25; 120 80];
for p = 1:size(params, 1)
    model = fast_cuthi_model(stations, params(p, 1), params(p, 2));
    fprintf('s=%g alpha=%g\n', params(p, 1), params(p, 2));
    for q = 1:size(queries, 1)
        fprintf('  cuthi(%g, %g) = %.10f\n', queries(q, 1), queries(q, 2), ...
                fast_cuthi_interp(model, queries(q, 1), queries(q, 2)));
    end
    fprintf('  cv R2 = %.10f\n', fast_cuthi_cv(model));
end

% Interpolate a whole grid at once:
% [gx, gy] = meshgrid(-50:1:150, -50:1:150);
% gz = fast_cuthi_interp(fast_cuthi_model(stations), gx, gy);
% imagesc(gz); axis xy; colorbar;
