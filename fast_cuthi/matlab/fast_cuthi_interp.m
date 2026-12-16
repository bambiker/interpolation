function z = fast_cuthi_interp(model, xq, yq, exclude)
% FAST_CUTHI_INTERP  Interpolate with a Fast CUTHI model.
%   z = fast_cuthi_interp(model, xq, yq)   xq, yq: query points (any shape)
%   z = fast_cuthi_interp(model, x, y, k)  leave station k out (cross-validation)
%
%   To use new measurements at the same stations: model.zs = new_z(:);
%
%   See also FAST_CUTHI_MODEL, FAST_CUTHI_CV, FAST_CUTHI.
if nargin < 4, exclude = 0; end
z = zeros(size(xq));
for q = 1:numel(xq)
    z(q) = one_point(model, xq(q), yq(q), exclude);
end
end

function v = one_point(m, x, y, exclude)
r2 = (m.xs - x).^2 + (m.ys - y).^2;
if exclude > 0, r2(exclude) = 1; end    % placeholder; this station gets weight 0
exact = find(r2 == 0, 1);
if ~isempty(exact)
    v = m.zs(exact);
    return;
end
w = r2.^(-m.alpha / 2);
if m.s ~= 0
    % f(k, j) = (1 + cos(angle at station j between station k and the point)) / 2
    f = (m.d2 + r2.' - r2) .* m.h .* (1 ./ sqrt(r2.')) + 0.5;
    f = min(max(f, 0), 1);
    if exclude > 0, f(:, exclude) = 1; end
    w = w .* exp(m.s * (sum(log(f), 2) + m.log_skip));
end
if exclude > 0, w(exclude) = 0; end
v = sum(w .* m.zs) / sum(w);
end
