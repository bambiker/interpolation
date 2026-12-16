% FAST_CUTHI_SAMPLE_EXAMPLE  CUTHI against IDW on sample_data/stations.csv
% (MATLAB or GNU Octave). Put stations.csv in the current folder first.
% Columns: name, x, y, temperature (x, y in metres, UTM zone 36N).
stations = dlmread('stations.csv', ',', 1, 1);   % skip the header and the name column
stations = stations(:, 1:3);

cuthi = fast_cuthi_model(stations, 0.5, 2);
idw = fast_cuthi_model(stations, 0, 2);          % s = 0 is plain IDW
fprintf('Temperature at x=700000, y=3500000:\n');
fprintf('  CUTHI %.2f  IDW %.2f\n', fast_cuthi_interp(cuthi, 700000, 3500000), ...
        fast_cuthi_interp(idw, 700000, 3500000));

fprintf('Leave-one-out cross-validation:\n');
names = {'CUTHI', 'IDW'};
models = {cuthi, idw};
z = stations(:, 3);
for k = 1:2
    [r2, pred] = fast_cuthi_cv(models{k});
    e = z - pred;
    fprintf('  %-5s R2 %.3f  RMSE %.3f  MAE %.3f\n', names{k}, r2, ...
            sqrt(mean(e.^2)), mean(abs(e)));
end
