function result = solve_couette_bdf2(ReD, N, ERequested, tEnd)
%SOLVE_COUETTE_BDF2 Implicit second-order BDF solution of Couette flow.
%
%   RESULT = SOLVE_COUETTE_BDF2(RED,N,E,TEND) applies BDF2 to
%
%       du/dt = (1/ReD) d2u/dy2.
%
%   BDF2 needs two previous time levels, so the first step is generated
%   with implicit Backward Euler. Every tridiagonal system is solved with
%   the Thomas algorithm.

validateattributes(ReD, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
validateattributes(N, {'numeric'}, {'scalar', 'integer', '>=', 2});
validateattributes(ERequested, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive'});
validateattributes(tEnd, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'nonnegative'});

y = linspace(0, 1, N + 1).';
dy = 1/N;
dtRequested = ERequested*ReD*dy^2;

if tEnd == 0
    nSteps = 0;
    dt = 0;
    E = 0;
else
    nSteps = ceil(tEnd/dtRequested);
    dt = tEnd/nSteps;  % constant step is required by this BDF2 formula
    E = dt/(ReD*dy^2);
end

nInterior = N - 1;
uPrevious = zeros(N + 1, 1);
uPrevious(end) = 1;

t = (0:nSteps).'*dt;
uHistory = zeros(N + 1, nSteps + 1);
residual = zeros(nSteps, 1);
uHistory(:, 1) = uPrevious;

tic;
if nSteps > 0
    % Backward-Euler start-up:
    % -E*u_(j-1)^1 + (1+2E)*u_j^1 - E*u_(j+1)^1 = u_j^0.
    lowerBE = -E*ones(nInterior - 1, 1);
    mainBE = (1 + 2*E)*ones(nInterior, 1);
    upperBE = -E*ones(nInterior - 1, 1);
    rhsBE = uPrevious(2:end-1);
    rhsBE(end) = rhsBE(end) + E;  % moving upper wall at the new time

    uCurrent = uPrevious;
    uCurrent(2:end-1) = thomas_tridiagonal( ...
        lowerBE, mainBE, upperBE, rhsBE);
    uCurrent(1) = 0;
    uCurrent(end) = 1;

    residual(1) = norm(uCurrent - uPrevious, inf);
    uHistory(:, 2) = uCurrent;

    % Constant BDF2 matrix:
    % -2E*u_(j-1)^(n+1) + (3+4E)*u_j^(n+1)
    % -2E*u_(j+1)^(n+1) = 4u_j^n - u_j^(n-1).
    lower = -2*E*ones(nInterior - 1, 1);
    main = (3 + 4*E)*ones(nInterior, 1);
    upper = -2*E*ones(nInterior - 1, 1);

    for n = 2:nSteps
        rhs = 4*uCurrent(2:end-1) - uPrevious(2:end-1);
        rhs(end) = rhs(end) + 2*E;

        uNew = uCurrent;
        uNew(2:end-1) = thomas_tridiagonal(lower, main, upper, rhs);
        uNew(1) = 0;
        uNew(end) = 1;

        residual(n) = norm(uNew - uCurrent, inf);
        uHistory(:, n + 1) = uNew;
        uPrevious = uCurrent;
        uCurrent = uNew;
    end

    uFinal = uCurrent;
else
    uFinal = uPrevious;
end
runtime = toc;

result.method = 'Implicit BDF2';
result.y = y;
result.t = t;
result.uHistory = uHistory;
result.uFinal = uFinal;
result.residual = residual;
result.ReD = ReD;
result.N = N;
result.ERequested = ERequested;
result.E = E;
result.dt = dt;
result.nSteps = nSteps;
result.runtime = runtime;

end
