function gamI = invertGamma(gam)
% INVERTGAMMA Invert Warping Function
% -------------------------------------------------------------------------
% This function calculates the inverse of gamma
% 
% Usage: gamI = invertGamma(gam)
%
% Input:
% gam: vector of \eqn{N} samples
%
% Output:
% gamI: inverted vector

N = length(gam);
x = (0:N-1)/(N-1);
% repeated values of gam (flat pieces) are merged, taking the mean of their
% x values, so interp1 has distinct sample points
[gu, ~, ic] = unique(gam(:));
xu = accumarray(ic, x(:), [], @mean);
gamI = interp1(gu, xu, x, 'pchip');
gamI = (gamI - gamI(1))./(gamI(N) - gamI(1));
