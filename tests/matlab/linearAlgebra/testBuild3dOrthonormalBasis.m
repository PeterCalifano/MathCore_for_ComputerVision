function tests = testBuild3dOrthonormalBasis
%% SIGNATURE
% tests = testBuild3dOrthonormalBasis
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify frame orientation, helper selection, tie breaking, and rejection of parallel explicit helpers.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Test the helper conventions, invalid directions and exceptional scales.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% Build3dOrthonormalBasis.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
charTestFolder = fileparts(mfilename('fullpath'));
charMatlabFolder = fullfile(charTestFolder, '..', '..', '..', 'matlab');
testCase.TestData.charOriginalPath = path;
addpath(fullfile(charMatlabFolder, 'linearAlgebra'));
end

function teardownOnce(testCase)
path(testCase.TestData.charOriginalPath);
end

function testPolarFrames(testCase)
dDirection = [0; 0; 1];
[dAxisX, dAxisY, dAxisZ] = Build3dOrthonormalBasis(dDirection);
verifyEqual(testCase, [dAxisX, dAxisY, dAxisZ], [0, -1, 0; 1, 0, 0; 0, 0, 1]);

[dAxisX, dAxisY, dAxisZ] = Build3dOrthonormalBasis(dDirection, uint8(0));
verifyEqual(testCase, [dAxisX, dAxisY, dAxisZ], [0, 1, 0; -1, 0, 0; 0, 0, 1]);

[dAxisX, dAxisY, dAxisZ] = Build3dOrthonormalBasis(dDirection, uint8(2));
verifyEqual(testCase, [dAxisX, dAxisY, dAxisZ], eye(3));
end

function testLegacySwitchAtPointNine(testCase)
% Use unit vectors in the XZ plane so each helper gives a literal transverse direction.
dBelowDirection = [0.6; 0; 0.8];
dBoundaryDirection = [sqrt(1 - 0.9^2); 0; 0.9];
dAboveDirection = [0.28; 0; 0.96];
[dBelowX, dBelowY, dBelowZ] = Build3dOrthonormalBasis(dBelowDirection);
[dBoundaryX, ~, dBoundaryZ] = Build3dOrthonormalBasis(dBoundaryDirection);
[dAboveX, dAboveY, dAboveZ] = Build3dOrthonormalBasis(dAboveDirection);

verifyEqual(testCase, dBelowX, [0; -1; 0]);
verifyEqual(testCase, dBelowY, [0.8; 0; -0.6], 'AbsTol', 3.0e-16);
verifyEqual(testCase, dBelowZ, dBelowDirection, 'AbsTol', 3.0e-16);
verifyEqual(testCase, dBoundaryZ(3), 0.9);
verifyEqual(testCase, dBoundaryX, [0; 1; 0]);
verifyEqual(testCase, dAboveX, [0; 1; 0]);
verifyEqual(testCase, dAboveY, [-0.96; 0; 0.28], 'AbsTol', 3.0e-16);
verifyEqual(testCase, dAboveZ, dAboveDirection, 'AbsTol', 3.0e-16);
end

function testLeastAlignedTieAndScale(testCase)
% Tie X and Y in an oblique direction. Choosing X gives the first transverse axis in the YZ plane.
dDirection = [1; -1; 2];
dExpectedX = [0; -2; -1] / sqrt(5);
dExpectedY = [5; 1; -2] / sqrt(30);
dExpectedZ = [1; -1; 2] / sqrt(6);
[dAxisX, dAxisY, dAxisZ, bValid] = Build3dOrthonormalBasis(8 * dDirection, uint8(0));
[dUnscaledX, dUnscaledY, dUnscaledZ] = Build3dOrthonormalBasis(dDirection, uint8(0));

dFrame = [dAxisX, dAxisY, dAxisZ];
verifyTrue(testCase, bValid);
verifyEqual(testCase, dFrame, [dExpectedX, dExpectedY, dExpectedZ], 'AbsTol', 5.0e-16);
verifyEqual(testCase, dFrame, [dUnscaledX, dUnscaledY, dUnscaledZ], 'AbsTol', 5.0e-16);
verifyEqual(testCase, dFrame' * dFrame, eye(3), 'AbsTol', 5.0e-16);
verifyEqual(testCase, cross(dAxisX, dAxisY), dAxisZ, 'AbsTol', 5.0e-16);
verifyEqual(testCase, det(dFrame), 1.0, 'AbsTol', 5.0e-16);
end

function testExplicitAxisOrderAndErrors(testCase)
[dAxisX, ~, ~] = Build3dOrthonormalBasis([0; 1; 0], uint8(1));
verifyEqual(testCase, dAxisX, [0; 0; 1]);

[dAxisX, ~, ~] = Build3dOrthonormalBasis([1; 0; 0], uint8(3));
verifyEqual(testCase, dAxisX, [0; 1; 0]);

verifyError(testCase, @() Build3dOrthonormalBasis([0; -2; 0], uint8(2)), ...
    'Build3dOrthonormalBasis:ParallelHelperAxis');
verifyError(testCase, @() Build3dOrthonormalBasis([1; 0; 0], uint8(1)), ...
    'Build3dOrthonormalBasis:ParallelHelperAxis');
verifyError(testCase, @() Build3dOrthonormalBasis([0; 0; 1], uint8(4)), ...
    'Build3dOrthonormalBasis:InvalidHelperAxis');
end

function testSubnormalDirection(testCase)
dTiny = eps(0);
[dAxisX, dAxisY, dAxisZ, bValid] = Build3dOrthonormalBasis([dTiny; dTiny; 0], uint8(0));
verifyTrue(testCase, bValid);
verifyEqual(testCase, dAxisX, [-1; 1; 0] / sqrt(2), 'AbsTol', eps);
verifyEqual(testCase, dAxisY, [0; 0; 1], 'AbsTol', eps);
verifyEqual(testCase, dAxisZ, [1; 1; 0] / sqrt(2), 'AbsTol', eps);
end

function testSubnormalTransverseAxis(testCase)
% Cover both rounded subnormal cross products and components lost when normalizing Z.
dTiny = eps(0);
for dMainComponent = [1, 4]
    [dAxisX, dAxisY, dAxisZ, bValid] = Build3dOrthonormalBasis( ...
        [dMainComponent; dTiny; dTiny], uint8(1));
    verifyTrue(testCase, bValid);
    verifyEqual(testCase, dAxisX, [0; -1; 1] / sqrt(2), 'AbsTol', eps);
    verifyEqual(testCase, dAxisY, [0; -1; -1] / sqrt(2), 'AbsTol', eps);
    verifyEqual(testCase, dAxisZ, [1; 0; 0], 'AbsTol', eps);
end
end

function testRejectsZeroAndNonfiniteDirections(testCase)
for dDirection = [0, Inf, NaN; 0, 1, 1; 0, 0, 0]
    [dAxisX, dAxisY, dAxisZ, bValid] = Build3dOrthonormalBasis(dDirection, uint8(0));
    verifyFalse(testCase, bValid);
    verifyEqual(testCase, [dAxisX, dAxisY, dAxisZ], zeros(3));
    [dAxisX, dAxisY, dAxisZ, bValid] = Build3dOrthonormalBasis(dDirection);
    verifyFalse(testCase, bValid);
    verifyEqual(testCase, [dAxisX, dAxisY, dAxisZ], zeros(3));
end
end

function testFiniteOverflowingDirection(testCase)
dDirection = [realmax; realmax; 0];
dExpectedZ = [1; 1; 0] / sqrt(2);
[dAxisX, dAxisY, dAxisZ, bValid] = Build3dOrthonormalBasis(dDirection, uint8(0));
verifyTrue(testCase, bValid);
verifyEqual(testCase, [dAxisX, dAxisY, dAxisZ], ...
    [-1 / sqrt(2), 0, dExpectedZ(1); 1 / sqrt(2), 0, dExpectedZ(2); 0, 1, 0], ...
    'AbsTol', 2 * eps);

[dAxisX, dAxisY, dAxisZ, bValid] = Build3dOrthonormalBasis(dDirection);
verifyTrue(testCase, bValid);
verifyEqual(testCase, [dAxisX, dAxisY, dAxisZ], ...
    [1 / sqrt(2), 0, dExpectedZ(1); -1 / sqrt(2), 0, dExpectedZ(2); 0, -1, 0], ...
    'AbsTol', 2 * eps);
end
