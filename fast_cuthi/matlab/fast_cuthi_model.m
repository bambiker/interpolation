function model = fast_cuthi_model(stations, s, alpha)
% FAST_CUTHI_MODEL  Precompute station geometry for Fast CUTHI.
%   model = fast_cuthi_model(stations, s, alpha)
%   stations: N x 3 matrix of x, y, z.  Defaults: s = 0.5, alpha = 2.
%   Works in MATLAB (R2016b or later) and GNU Octave.
%
%   Fast CUTHI gives the same results as the original cuthi() (to
%   floating-point rounding) but much faster: the station-to-station
%   geometry is computed once and every query is one matrix operation.
%
%   Cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance
%   Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30.
%   https://doi.org/10.3390/sci7010030
%
%   See also FAST_CUTHI_INTERP, FAST_CUTHI_CV, FAST_CUTHI.
if nargin < 2, s = 0.5; end
if nargin < 3, alpha = 2; end
xs = stations(:, 1);
ys = stations(:, 2);
d2 = (xs - xs.').^2 + (ys - ys.').^2;   % station-to-station distance^2
same = d2 == 0;                          % the station itself and duplicates
h = zeros(size(d2));                     % 1 / (4 * distance)
h(~same) = 0.25 ./ sqrt(d2(~same));
model = struct('xs', xs, 'ys', ys, 'zs', stations(:, 3), 's', s, 'alpha', alpha, ...
               'd2', d2, 'h', h, ...
               'log_skip', sum(same, 2) * log(2));  % undoes the 0.5 factor of skipped pairs
end
