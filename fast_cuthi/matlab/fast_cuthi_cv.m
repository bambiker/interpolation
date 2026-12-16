function r2 = fast_cuthi_cv(model)
% FAST_CUTHI_CV  Leave-one-out coefficient of determination (R^2) of Fast CUTHI.
%   r2 = fast_cuthi_cv(model)
%
%   See also FAST_CUTHI_MODEL, FAST_CUTHI_INTERP.
n = numel(model.xs);
pred = zeros(n, 1);
for i = 1:n
    pred(i) = fast_cuthi_interp(model, model.xs(i), model.ys(i), i);
end
r2 = 1 - sum((model.zs - pred).^2) / sum((model.zs - mean(model.zs)).^2);
end
