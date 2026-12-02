function tests = testComputePrincipalAxisAngle
%% SIGNATURE
% tests = testComputePrincipalAxisAngle
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify principal angles, the signed rotation axis, and the projected sine near a half-turn.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Test exact, noisy and signed oblique rotations and the smallest subnormal sine.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% ComputePrincipalAxisAngle.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
charTestFolder = fileparts(mfilename('fullpath'));
charMatlabFolder = fullfile(charTestFolder, '..', '..', '..', 'matlab');
testCase.TestData.charOriginalPath = path;
addpath(fullfile(charMatlabFolder, 'rotations'));
end

function teardownOnce(testCase)
path(testCase.TestData.charOriginalPath);
end

function testIdentity(testCase)
[dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(eye(3));

verifyEqual(testCase, dAxis, [1; 0; 0]);
verifyEqual(testCase, dAngleRad, 0.0);
verifyEqual(testCase, dSinMagnitude, 0.0);
end

function testSignedQuarterTurns(testCase)
for dSign = [-1, 1]
    dDCM = [0, -dSign, 0; dSign, 0, 0; 0, 0, 1];
    [dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(dDCM);

    verifyEqual(testCase, dAxis, [0; 0; dSign]);
    verifyEqual(testCase, dAngleRad, pi / 2);
    verifyEqual(testCase, dSinMagnitude, 1.0);
end
end

function testTinySignedRotations(testCase)
dExpectedAngle = 1.0e-12;
dGenerator = [0, 0, 0; 0, 0, -1; 0, 1, 0];
for dSign = [-1, 1]
    dDCM = expm(dSign * dExpectedAngle * dGenerator);
    [dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(dDCM);

    verifyEqual(testCase, dAxis, [dSign; 0; 0]);
    verifyEqual(testCase, dAngleRad, dExpectedAngle, 'AbsTol', 1.0e-26);
    verifyEqual(testCase, dSinMagnitude, dExpectedAngle, 'AbsTol', 1.0e-26);
end
end

function testTinyObliqueRotations(testCase)
dExpectedAxis = [2; -1; 2] / 3;
dExpectedAngle = 1.0e-12;
dGenerator = [0, -2, -1; 2, 0, -2; 1, 2, 0] / 3;
for dSign = [-1, 1]
    dDCM = expm(dSign * dExpectedAngle * dGenerator);
    [dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(dDCM);

    verifyEqual(testCase, dAxis, dSign * dExpectedAxis, 'AbsTol', 2 * eps);
    verifyEqual(testCase, norm(dAxis), 1.0, 'AbsTol', 2 * eps);
    verifyEqual(testCase, dAngleRad, dExpectedAngle, 'AbsTol', 1.0e-27);
    verifyEqual(testCase, dSinMagnitude, dExpectedAngle, 'AbsTol', 1.0e-27);
end
end

function testSmallestSubnormalRotation(testCase)
% The sine is sqrt(2) times the smallest subnormal, which rounds to that subnormal.
dTiny = eps(0);
for dSign = [-1, 1]
    dSignedTiny = dSign * dTiny;
    dDCM = [1, 0, dSignedTiny; 0, 1, -dSignedTiny; -dSignedTiny, dSignedTiny, 1];
    [dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(dDCM);

    verifyEqual(testCase, dAxis, dSign * [1; 1; 0] / sqrt(2), 'AbsTol', eps);
    verifyEqual(testCase, norm(dAxis), 1.0, 'AbsTol', eps);
    verifyEqual(testCase, dAngleRad, dTiny);
    verifyEqual(testCase, dSinMagnitude, dTiny);
end
end

function testExactMixedAxisHalfTurn(testCase)
% Force a tie between Y and Z with opposite signs in the half-turn axis.
dInputAxis = [1; -2; 2] / 3;
dDCM = 2 * (dInputAxis * dInputAxis') - eye(3);
[dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(dDCM);

verifyEqual(testCase, dAxis, [-1; 2; -2] / 3, 'AbsTol', 4.0e-16);
verifyEqual(testCase, dAngleRad, pi);
verifyEqual(testCase, dSinMagnitude, 0.0);
end

function testHalfTurnWithOffAxisSkew(testCase)
% Inject skew about X into a Y half-turn. The skew has zero projection on the recovered axis.
dDCM = [-1, 0, 0; 0, 1, 0; 0, 1.0e-7, -1];
[dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(dDCM);

verifyEqual(testCase, dAxis, [0; 1; 2.5e-8], 'AbsTol', 1.0e-15);
verifyEqual(testCase, dAngleRad, pi);
verifyEqual(testCase, dSinMagnitude, 0.0);
end

function testNearHalfTurnProjectsSkew(testCase)
dExpectedAngle = pi - 1.0e-5;
dCos = cos(dExpectedAngle);
dSin = sin(dExpectedAngle);
for dSign = [-1, 1]
    % Add a transverse skew 5% as large as the true sine-scaled skew.
    dDCM = [dCos, 0, dSign * dSin; 0, 1, 0; -dSign * dSin, 1.0e-6, dCos];
    [dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(dDCM);

    verifyEqual(testCase, dAxis, dSign * [0; 1; 0], 'AbsTol', 3.0e-7);
    verifyEqual(testCase, norm(dAxis), 1.0, 'AbsTol', 4.0e-16);
    verifyEqual(testCase, dAngleRad, dExpectedAngle, 'AbsTol', 4.0e-16);
    verifyEqual(testCase, dSinMagnitude, dSin, 'AbsTol', 1.0e-17);
end
end
