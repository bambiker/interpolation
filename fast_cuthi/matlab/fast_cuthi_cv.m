function [r2, pred] = fast_cuthi_cv(model)
% FAST_CUTHI_CV  Leave-one-out cross-validation of Fast CUTHI.
%   r2 = fast_cuthi_cv(model)           coefficient of determination (R^2)
%   [r2, pred] = fast_cuthi_cv(model)   also the leave-one-out predictions:
%                                       pred(i) is the value at station i
%                                       estimated from all the other stations
%
%   See also FAST_CUTHI_MODEL, FAST_CUTHI_INTERP.
n = numel(model.xs);
pred = zeros(n, 1);
for i = 1:n
    pred(i) = fast_cuthi_interp(model, model.xs(i), model.ys(i), i);
end
r2 = 1 - sum((model.zs - pred).^2) / sum((model.zs - mean(model.zs)).^2);
end
