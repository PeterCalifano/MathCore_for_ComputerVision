function objTests = testAdjustPValuesHolm
%% SIGNATURE
% objTests = testAdjustPValuesHolm
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check tied, unordered, capped, and monotone Holm adjustments against hand-derived values.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% objTests   Function-based MATLAB test suite (1-by-M matlab.unittest.Test). MATLAB rejects an
%            arguments block in a function-based test entry point.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Cover Holm adjustment.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Cover empty, singleton and malformed inputs.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% AdjustPValuesHolm.
% -------------------------------------------------------------------------------------------------------------

%% Function code
objTests = functiontests(localfunctions);
end

function setupOnce(objTest)
charRepoRoot = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
objTest.TestData.charOriginalPath = path;
addpath(fullfile(charRepoRoot, 'matlab', 'statistics'), '-begin');
end

function teardownOnce(objTest)
path(objTest.TestData.charOriginalPath);
end

function testRestoresUnorderedTiesAndMonotonicity_(objTest)
% Sorted raw p-values (0.01, 0.01, 0.02, 0.90) give (0.04, 0.03, 0.04, 0.90) before monotonicity.
verifyEqual(objTest, AdjustPValuesHolm([0.02, 0.90, 0.01, 0.01]), [0.04, 0.90, 0.04, 0.04], 'AbsTol', 1e-15);
end

function testCapsAndKeepsColumnShape_(objTest)
% Sorted raw p-values (0, 0.60, 0.90) give (0, 1.20, 0.90) before monotonicity and the cap.
verifyEqual(objTest, AdjustPValuesHolm([0.90; 0; 0.60]), [1; 0; 1]);
end

function testPreservesEmptyShapes_(objTest)
% Empty inputs return empty outputs of the same size.
verifyEqual(objTest, AdjustPValuesHolm(zeros(0, 0)), zeros(0, 0));
verifyEqual(objTest, AdjustPValuesHolm(zeros(1, 0)), zeros(1, 0));
verifyEqual(objTest, AdjustPValuesHolm(zeros(0, 1)), zeros(0, 1));
end

function testLeavesSingletonUnchanged_(objTest)
% With one test the Holm factor is one.
verifyEqual(objTest, AdjustPValuesHolm(0.3), 0.3);
verifyEqual(objTest, AdjustPValuesHolm(1), 1);
end

function testRejectsInvalidPValues_(objTest)
% NaN, out-of-range, infinite and matrix inputs raise InvalidPValues.
verifyError(objTest, @() AdjustPValuesHolm([0.1, NaN]), 'AdjustPValuesHolm:InvalidPValues');
verifyError(objTest, @() AdjustPValuesHolm([0.1, 1.1]), 'AdjustPValuesHolm:InvalidPValues');
verifyError(objTest, @() AdjustPValuesHolm([0.1, -0.1]), 'AdjustPValuesHolm:InvalidPValues');
verifyError(objTest, @() AdjustPValuesHolm([0.1, Inf]), 'AdjustPValuesHolm:InvalidPValues');
verifyError(objTest, @() AdjustPValuesHolm([0.1, 0.2; 0.3, 0.4]), 'AdjustPValuesHolm:InvalidPValues');
end
