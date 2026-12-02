function result = solve_couette_rk2(ReD, N, ERequested, tEnd)
%SOLVE_COUETTE_RK2 Explicit second-order RK solution of start-up Couette flow.
%
%   RESULT = SOLVE_COUETTE_RK2(RED,N,E,TEND) advances
%
%       du/dt = (1/ReD) d2u/dy2
%
%   using the two-stage Heun/SSPRK2 method. E = dt/(ReD*dy^2) must satisfy
%   E <= 0.5 for the centered diffusion operator used here.

validateattributes(ReD, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
validateattributes(N, {'numeric'}, {'scalar', 'integer', '>=', 2});
validateattributes(ERequested, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive'});
validateattributes(tEnd, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'nonnegative'});

if ERequested > 0.5 + 10*eps
    error('RK2Stability:Violated', ...
        ['Explicit RK2 is unstable for E > 0.5 with this diffusion ', ...
         'operator. Received E = %.6g. Reduce E or use BDF2.'], ERequested);
end

y = linspace(0, 1, N + 1).';
dy = 1/N;
dtRequested = ERequested*ReD*dy^2;

if tEnd == 0
    nSteps = 0;
    dt = 0;
    E = 0;
else
    nSteps = ceil(tEnd/dtRequested);
    dt = tEnd/nSteps;  % constant step, adjusted to land exactly on tEnd
    E = dt/(ReD*dy^2);
end

u = zeros(N + 1, 1);
u(end) = 1;

t = (0:nSteps).'*dt;
uHistory = zeros(N + 1, nSteps + 1);
residual = zeros(nSteps, 1);
uHistory(:, 1) = u;

tic;
for n = 1:nSteps
    % Stage 1: forward-Euler predictor.
    lapU = u(3:end) - 2*u(2:end-1) + u(1:end-2);
    uStage = u;
    uStage(2:end-1) = u(2:end-1) + E*lapU;
    uStage(1) = 0;
    uStage(end) = 1;

    % Stage 2: Heun/SSPRK2 corrector.
    lapStage = uStage(3:end) - 2*uStage(2:end-1) + uStage(1:end-2);
    uNew = u;
    uNew(2:end-1) = 0.5*u(2:end-1) ...
        + 0.5*(uStage(2:end-1) + E*lapStage);
    uNew(1) = 0;
    uNew(end) = 1;

    residual(n) = norm(uNew - u, inf);
    uHistory(:, n + 1) = uNew;
    u = uNew;
end
runtime = toc;

result.method = 'Explicit RK2 (Heun/SSPRK2)';
result.y = y;
result.t = t;
result.uHistory = uHistory;
result.uFinal = u;
result.residual = residual;
result.ReD = ReD;
result.N = N;
result.ERequested = ERequested;
result.E = E;
result.dt = dt;
result.nSteps = nSteps;
result.runtime = runtime;

end
