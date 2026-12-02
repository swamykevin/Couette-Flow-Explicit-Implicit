function tests = test_couette_solvers
%TEST_COUETTE_SOLVERS Regression tests for the RK2-BDF2 package.

tests = functiontests(localfunctions);

end


function setupOnce(testCase)
rootDir = fileparts(fileparts(mfilename('fullpath')));
srcDir = fullfile(rootDir, 'src');
addpath(srcDir);
testCase.TestData.srcDir = srcDir;
end


function teardownOnce(testCase)
rmpath(testCase.TestData.srcDir);
end


function testBoundaryConditions(testCase)
rk2 = solve_couette_rk2(5000, 20, 0.4, 100);
bdf2 = solve_couette_bdf2(5000, 20, 5, 100);

verifyEqual(testCase, rk2.uHistory(1, :), zeros(1, rk2.nSteps + 1));
verifyEqual(testCase, rk2.uHistory(end, :), ones(1, rk2.nSteps + 1));
verifyEqual(testCase, bdf2.uHistory(1, :), zeros(1, bdf2.nSteps + 1));
verifyEqual(testCase, bdf2.uHistory(end, :), ones(1, bdf2.nSteps + 1));
end


function testTransientAccuracy(testCase)
ReD = 5000;
N = 20;
tEnd = 3000;
rk2 = solve_couette_rk2(ReD, N, 0.4, tEnd);
bdf2 = solve_couette_bdf2(ReD, N, 5, tEnd);
uExact = couette_exact_transient(rk2.y, tEnd, ReD, 1000);

verifyLessThan(testCase, norm(rk2.uFinal - uExact, inf), 1e-4);
verifyLessThan(testCase, norm(bdf2.uFinal - uExact, inf), 1e-4);
verifyLessThan(testCase, bdf2.nSteps, rk2.nSteps);
end


function testBDF2BackwardEulerStartup(testCase)
ReD = 5000;
N = 20;
E = 5;
dt = E*ReD*(1/N)^2;
result = solve_couette_bdf2(ReD, N, E, dt);

nInterior = N - 1;
matrix = diag((1 + 2*E)*ones(nInterior, 1)) ...
    + diag(-E*ones(nInterior - 1, 1), 1) ...
    + diag(-E*ones(nInterior - 1, 1), -1);
rhs = zeros(nInterior, 1);
rhs(end) = E;
expected = matrix\rhs;

verifyEqual(testCase, result.uFinal(2:end-1), expected, 'AbsTol', 1e-13);
end


function testRK2StabilityGuard(testCase)
verifyError(testCase, ...
    @() solve_couette_rk2(5000, 20, 0.51, 100), ...
    'RK2Stability:Violated');
end


function testThomasAlgorithm(testCase)
lower = [-1; -1];
main = [2; 2; 2];
upper = [-1; -1];
rhs = [1; 0; 1];
x = thomas_tridiagonal(lower, main, upper, rhs);

verifyEqual(testCase, x, [1; 1; 1], 'AbsTol', 1e-13);
end
