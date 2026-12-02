function tests = testClampUnitVectorAngle
%% SIGNATURE
% tests = testClampUnitVectorAngle
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify planar clamping, cap equality, small-angle resolution, and parallel and antipodal inputs.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Test angle limits, near-antipodal geometry and unresolved planes.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% ClampUnitVectorAngle.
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

function testClampInKnownPlane(testCase)
[dLimited, dAngleRad] = ClampUnitVectorAngle([0; 1; 0], [1; 0; 0], pi / 6);

verifyEqual(testCase, dLimited, [sqrt(3) / 2; 0.5; 0], 'AbsTol', 2.0e-16);
verifyEqual(testCase, dAngleRad, pi / 6);
end

function testDirectionAtAndBelowCap(testCase)
% A mistaken clamp at equality would add cos(pi/2) to the zero X component.
dDirection = [0; 1; 0];
dReference = [1; 0; 0];
for dCap = [pi / 2, 2.0]
    [dLimited, dAngleRad] = ClampUnitVectorAngle(dDirection, dReference, dCap);
    verifyEqual(testCase, dLimited, dDirection);
    verifyEqual(testCase, dAngleRad, pi / 2);
end
end

function testZeroCapAndParallelInput(testCase)
dReference = [1; 0; 0];
[dLimited, dAngleRad] = ClampUnitVectorAngle([0; 1; 0], dReference, 0.0);
verifyEqual(testCase, dLimited, dReference);
verifyEqual(testCase, dAngleRad, 0.0);

[dLimited, dAngleRad] = ClampUnitVectorAngle(dReference, dReference, 0.0);
verifyEqual(testCase, dLimited, dReference);
verifyEqual(testCase, dAngleRad, 0.0);
end

function testAntipodeBelowAtAndAbovePi(testCase)
dReference = [1; 0; 0];
dDirection = -dReference;
[dLimited, dAngleRad] = ClampUnitVectorAngle(dDirection, dReference, pi / 2);
verifyEqual(testCase, dLimited, dReference);
verifyEqual(testCase, dAngleRad, 0.0);

for dCap = [pi, 4.0]
    [dLimited, dAngleRad] = ClampUnitVectorAngle(dDirection, dReference, dCap);
    verifyEqual(testCase, dLimited, dDirection);
    verifyEqual(testCase, dAngleRad, pi);
end
end

function testTinyTiltRemainsResolved(testCase)
dExpectedAngle = 1.0e-10;
dDirection = [cos(dExpectedAngle); sin(dExpectedAngle); 0];
[dLimited, dAngleRad] = ClampUnitVectorAngle(dDirection, [1; 0; 0], 1.0);

verifyEqual(testCase, dLimited, dDirection);
verifyEqual(testCase, dAngleRad, dExpectedAngle, 'AbsTol', 1.0e-25);
end

function testObliqueAntipode(testCase)
dReference = [1; 1; 2] / norm([1; 1; 2]);
[dLimited, dAngleRad] = ClampUnitVectorAngle(-dReference, dReference, pi / 3);

verifyEqual(testCase, dLimited, dReference);
verifyEqual(testCase, norm(dLimited), 1.0, 'AbsTol', eps);
verifyEqual(testCase, dAngleRad, 0.0);
end

function testObliqueClampGeometry(testCase)
dReference = [1; 1; 2] / sqrt(6);
dDirection = [1; -1; 0] / sqrt(2);
dCap = pi / 3;
[dLimited, dAngleRad] = ClampUnitVectorAngle(dDirection, dReference, dCap);

verifyEqual(testCase, norm(dLimited), 1.0, 'AbsTol', 2 * eps);
verifyEqual(testCase, acos(dot(dLimited, dReference)), dCap, 'AbsTol', 2 * eps);
verifyEqual(testCase, dot(dLimited, dDirection), sqrt(3) / 2, 'AbsTol', 2 * eps);
verifyEqual(testCase, dAngleRad, dCap);
end

function testObliqueNearAntipodeClampGeometry(testCase)
dReference = [2; 3; 4] / sqrt(29);
dDirection = -dReference + [-1; -1; -4] .* eps(dReference);
dDirection = dDirection / norm(dDirection);
dCap = pi / 3;
[dLimited, dAngleRad] = ClampUnitVectorAngle(dDirection, dReference, dCap);

verifyEqual(testCase, norm(dLimited), 1.0, 'AbsTol', 2 * eps);
verifyEqual(testCase, acos(dot(dLimited, dReference) / norm(dLimited)), dCap, 'AbsTol', 2 * eps);
verifyEqual(testCase, dAngleRad, dCap);
end

function testPlaneNormAtEps(testCase)
dReference = [1; 0; 0];
[dLimited, dAngleRad] = ClampUnitVectorAngle([-1; eps; 0], dReference, pi / 3);
verifyEqual(testCase, dLimited, dReference);
verifyEqual(testCase, dAngleRad, 0.0);
end
