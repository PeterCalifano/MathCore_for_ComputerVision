function tests = testSkewSymm
%% SIGNATURE
% tests = testSkewSymm
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify the entries and right-handed cross-product convention of the skew-symmetric matrix.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Test skew matrix signs and cross-product action.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% skewSymm.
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

function testEntriesAndSkewSymmetry(testCase)
dMatrix = skewSymm([1; 2; 3]);
verifyEqual(testCase, dMatrix, [0, -3, 2; 3, 0, -1; -2, 1, 0]);
verifyEqual(testCase, dMatrix', -dMatrix);
end

function testPositiveZCrossPositiveX(testCase)
dCrossProduct = skewSymm([0; 0; 1]) * [1; 0; 0];
verifyEqual(testCase, dCrossProduct, [0; 1; 0]);
end

function testZeroVector(testCase)
verifyEqual(testCase, skewSymm(zeros(3, 1)), zeros(3));
end
