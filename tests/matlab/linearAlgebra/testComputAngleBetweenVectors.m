function tests = testComputAngleBetweenVectors
%% SIGNATURE
% tests = testComputAngleBetweenVectors
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify angular endpoints, positive scale invariance, and resolution near parallel and antiparallel vectors.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Test both formulations, exact coincidence and robust endpoint resolution.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% ComputAngleBetweenVectors.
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

function testCardinalAnglesInBothModes(testCase)
dReference = [3; 0; 0];
dDirections = [7, 0, -7; 0, 7, 0; 0, 0, 0];
dExpectedAngles = [0, pi / 2, pi];
for dColumn = 1:size(dDirections, 2)
    dDirection = dDirections(:, dColumn);
    verifyEqual(testCase, ComputAngleBetweenVectors(dReference, dDirection, true), dExpectedAngles(dColumn));
    verifyEqual(testCase, ComputAngleBetweenVectors(dReference, dDirection, false), dExpectedAngles(dColumn));
end
end

function testRobustNearEndpointAngles(testCase)
% Resolve both ends in absolute radians while independently scaling each vector.
for dExpectedAngle = [1.0e-10, pi - 1.0e-10]
    dDirection = 7 * [cos(dExpectedAngle); sin(dExpectedAngle); 0];
    dAngle = ComputAngleBetweenVectors([3; 0; 0], dDirection, true);

    verifyEqual(testCase, dAngle, dExpectedAngle, 'AbsTol', 5.0e-16);
    verifyGreaterThan(testCase, dAngle, 0.0);
    verifyLessThan(testCase, dAngle, pi);
end
end

function testParallelCosineRoundoff(testCase)
dVec = [1; 1; 1];
verifyEqual(testCase, ComputAngleBetweenVectors(dVec, dVec, false), 0);
verifyEqual(testCase, ComputAngleBetweenVectors(dVec, -dVec, false), pi);
end

function testIdenticalObliqueDefaultAngle(testCase)
dVector = [1; 1; 0];
verifyEqual(testCase, ComputAngleBetweenVectors(dVector, dVector), 0);
verifyEqual(testCase, ComputAngleBetweenVectors(dVector, dVector, false), 0);
end

function testExtremeFiniteScalesInBothModes(testCase)
for bRobust = [false, true]
    for dScale = [1e200, 1e-250, eps(0)]
        dVec = [dScale; 0; 0];
        verifyEqual(testCase, ComputAngleBetweenVectors(dVec, dVec, bRobust), 0);
    end
    dSubnormal = eps(0);
    verifyEqual(testCase, ComputAngleBetweenVectors([dSubnormal; dSubnormal; 0], ...
        [realmax; 0; 0], bRobust), pi/4);
    verifyEqual(testCase, ComputAngleBetweenVectors([realmax; realmax; 0], [0; 0; 1], bRobust), pi/2);
end
end

function testUndefinedAngleReturnsNaN(testCase)
for bRobust = [false, true]
    for dVec = [zeros(3, 1), [Inf; 0; 0], [NaN; 0; 0]]
        verifyTrue(testCase, isnan(ComputAngleBetweenVectors(dVec, [0; 1; 0], bRobust)));
    end
end
end
