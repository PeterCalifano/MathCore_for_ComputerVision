function tests = testSingleAxisDCM
%% SIGNATURE
% tests = testSingleAxisDCM
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify the passive sign of each axis DCM and the active sign after transposition.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Test passive and transposed active rotation conventions.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% SingleAxisDCM.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
charTestFolder = fileparts(mfilename('fullpath'));
charMatlabFolder = fullfile(charTestFolder, '..', '..', '..', 'matlab');
testCase.TestData.charOriginalPath = path;
addpath(fullfile(charMatlabFolder, 'rotations', 'dcmLib'));
end

function teardownOnce(testCase)
path(testCase.TestData.charOriginalPath);
end

function testPassiveQuarterTurns(testCase)
dInputDirections = [0, 0, 1; 1, 0, 0; 0, 1, 0];
dExpectedDirections = [0, -1, 0; 0, 0, -1; -1, 0, 0];
for ui8Axis = uint8(1):uint8(3)
    dDCM = SingleAxisDCM(ui8Axis, pi / 2);
    verifyEqual(testCase, dDCM * dInputDirections(:, ui8Axis), dExpectedDirections(:, ui8Axis), ...
        'AbsTol', 1.0e-15);
end
end

function testTransposedQuarterTurns(testCase)
dActiveZ = SingleAxisDCM(uint8(3), pi / 2).';
dActiveY = SingleAxisDCM(uint8(2), pi / 2).';

verifyEqual(testCase, dActiveZ * [1; 0; 0], [0; 1; 0], 'AbsTol', 1.0e-15);
verifyEqual(testCase, dActiveY * [0; 0; 1], [1; 0; 0], 'AbsTol', 1.0e-15);
end

function testZeroAngleOnEveryAxis(testCase)
for ui8Axis = uint8(1):uint8(3)
    verifyEqual(testCase, SingleAxisDCM(ui8Axis, 0), eye(3));
end
end

function testInvalidAxisWarnsAndReturnsZero(testCase)
charDiagnostic = evalc('dResult = SingleAxisDCM(uint8(4), 0);');
verifySubstring(testCase, charDiagnostic, 'Invalid rotation axis ID');
verifyEqual(testCase, dResult, zeros(3));
end
