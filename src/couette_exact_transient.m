function u = couette_exact_transient(y, t, ReD, nModes)
%COUETTE_EXACT_TRANSIENT Exact series for suddenly started Couette flow.
%
%   U = COUETTE_EXACT_TRANSIENT(Y,T,RED,NMODES) evaluates
%
%     u(y,t) = y + (2/pi) sum_{m=1}^infinity [(-1)^m/m]
%              sin(m*pi*y) exp(-m^2*pi^2*t/ReD).
%
%   Variables are nondimensional: y = y_dim/D, u = u_dim/Ue, and
%   t = t_dim/(D/Ue). At t = 0, the prescribed discontinuous initial
%   condition is returned directly to avoid endpoint Gibbs oscillations.

if nargin < 4
    nModes = 500;
end

validateattributes(y, {'numeric'}, {'vector', 'real', 'finite'});
validateattributes(t, {'numeric'}, {'scalar', 'real', 'finite', 'nonnegative'});
validateattributes(ReD, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
validateattributes(nModes, {'numeric'}, {'scalar', 'integer', 'positive'});

y = y(:);
if any(y < 0) || any(y > 1)
    error('ExactSolution:InvalidCoordinate', 'All y values must lie in [0,1].');
end

if t == 0
    u = zeros(size(y));
    u(y == 1) = 1;
    return;
end

m = (1:nModes).';
coeff = (2/pi)*((-1).^m./m).*exp(-(m*pi).^2*t/ReD);
u = y + sin(pi*y*m.')*coeff;

% Enforce the Dirichlet endpoints exactly despite roundoff in the series.
u(y == 0) = 0;
u(y == 1) = 1;

end
