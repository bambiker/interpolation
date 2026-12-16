function z = fast_cuthi(xq, yq, stations, s, alpha)
% FAST_CUTHI  One-shot Fast CUTHI interpolation, same arguments as cuthi().
%   z = fast_cuthi(xq, yq, stations, s, alpha)
%   xq, yq: query points (any shape).  stations: N x 3 matrix of x, y, z.
%   Defaults: s = 0.5, alpha = 2.
%
%   To query repeatedly with the same stations, build the model once:
%     model = fast_cuthi_model(stations, s, alpha);
%     z = fast_cuthi_interp(model, xq, yq);
%
%   See also FAST_CUTHI_MODEL, FAST_CUTHI_INTERP, FAST_CUTHI_CV.
if nargin < 4, s = 0.5; end
if nargin < 5, alpha = 2; end
z = fast_cuthi_interp(fast_cuthi_model(stations, s, alpha), xq, yq);
end
