function tests = testLogMap_SO3toR3
%% SIGNATURE
% tests = testLogMap_SO3toR3
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify the signed principal SO(3) logarithm.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB tests.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Add regression coverage.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% LogMap_SO3toR3.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function testNegativeNearHalfTurns(testCase)
for dGap = [2e-6, 1e-6, 5e-13]
    dAngle = -(pi - dGap);
    dDCM = [1, 0, 0; 0, cos(dAngle), -sin(dAngle); 0, sin(dAngle), cos(dAngle)];
    dLog = LogMap_SO3toR3(dDCM);
    verifyEqual(testCase, dLog, [dAngle; 0; 0], 'AbsTol', eps(pi));
    verifyLessThanOrEqual(testCase, norm(dLog), pi);
end
end

function testIdentityAndExactHalfTurn(testCase)
verifyEqual(testCase, LogMap_SO3toR3(eye(3)), zeros(3, 1));
verifyEqual(testCase, LogMap_SO3toR3(diag([1, -1, -1])), [pi; 0; 0]);
verifyEqual(testCase, LogMap_SO3toR3([0, -1, 0; -1, 0, 0; 0, 0, -1]), ...
    (pi/sqrt(2))*[1; -1; 0], 'AbsTol', eps(pi));
end


function testObliqueHalfTurnsStayInPrincipalRange(testCase)
dAxes = [1, 2, 3; 2, -3, 1; 3, 1, 2; 7, 2, -5; 1, 1, 1].';
for dAxis = dAxes ./ vecnorm(dAxes)
    dDCM = 2*(dAxis*dAxis.') - eye(3);
    [~, dDominant] = max(abs(dAxis));
    dExpected = pi*sign(dAxis(dDominant))*dAxis;
    dLog = LogMap_SO3toR3(dDCM);
    verifyLessThanOrEqual(testCase, norm(dLog), pi);
    verifyEqual(testCase, dLog, dExpected, 'AbsTol', 3*eps(pi));
end
end
