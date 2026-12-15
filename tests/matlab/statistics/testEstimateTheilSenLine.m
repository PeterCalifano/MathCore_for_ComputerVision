function objTests = testEstimateTheilSenLine
%% SIGNATURE
% objTests = testEstimateTheilSenLine
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check the joint-intercept fit against SciPy, a line with a gross outlier, and tied predictors.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% objTests   Function-based MATLAB test suite (1-by-M matlab.unittest.Test). MATLAB rejects an
%            arguments block in a function-based test entry point.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Cover Theil–Sen slope and intercept.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Cover overflow, large tie runs and invalid shapes.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% EstimateTheilSenLine.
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

function testMatchesScipyJointInterceptWithTies_(objTest)
% Python isolated mode, SciPy 1.11.4: scipy.stats.theilslopes(y, x, method="joint").
dPredictor = [5, 1, 1, 3, 4, 0, 2];
dResponse = [12, 3, 4, 7, 9, 3, 8];
[dSlope, dIntercept] = EstimateTheilSenLine(dPredictor, dResponse);
verifyEqual(objTest, [dSlope, dIntercept], [1.9, 2.1], 'AbsTol', 1e-14);
end

function testRecoversKnownLineWithGrossOutlier_(objTest)
% One gross outlier does not move the line 3 + 2x.
dPredictor = (0:6)';
dResponse = [3; 5; 7; 1000; 11; 13; 15];
[dSlope, dIntercept] = EstimateTheilSenLine(dPredictor, dResponse);
verifyEqual(objTest, [dSlope, dIntercept], [2, 3]);
end

function testRecoversLineFromTwoPoints_(objTest)
% Two points, the smallest valid sample, give slope 6/3 and intercept 7 - 2*2.
[dSlope, dIntercept] = EstimateTheilSenLine([2, 5], [7; 13]);
verifyEqual(objTest, [dSlope, dIntercept], [2, 3]);
end

function testRecoversLinesWhenDifferencesOverflow_(objTest)
% The difference 2e308 overflows, but the identity line and the line 2 + 1e-308*x are exact.
[dSlope, dIntercept] = EstimateTheilSenLine([-1e308, 1e308], [-1e308, 1e308]);
verifyEqual(objTest, [dSlope, dIntercept], [1, 0]);
[dSlope, dIntercept] = EstimateTheilSenLine([-1e308, 1e308], [1, 3]);
verifyEqual(objTest, [dSlope, dIntercept], [1e-308, 2], 'RelTol', 1e-14);
end

function testAllocatesOnlyDistinctPredictorPairs_(objTest)
% 250,000 points with one distinct predictor have 249,999 informative pairs, not 3.1e10.
% Every informative pair has slope (5 - 3)/(1 - 0) = 2, and every intercept residual is 3.
dCount = 250000;
dPredictor = [zeros(dCount - 1, 1); 1];
dResponse = [3 * ones(dCount - 1, 1); 5];
[dSlope, dIntercept] = EstimateTheilSenLine(dPredictor, dResponse);
verifyEqual(objTest, [dSlope, dIntercept], [2, 3]);
end

function testRejectsConstantPredictor_(objTest)
% Constant, empty and singleton predictors have no distinct pair.
verifyError(objTest, @() EstimateTheilSenLine([1, 1, 1], [1, 2, 3]), ...
    'EstimateTheilSenLine:ConstantPredictor');
verifyError(objTest, @() EstimateTheilSenLine([], []), 'EstimateTheilSenLine:ConstantPredictor');
verifyError(objTest, @() EstimateTheilSenLine(zeros(1, 0), zeros(0, 1)), ...
    'EstimateTheilSenLine:ConstantPredictor');
verifyError(objTest, @() EstimateTheilSenLine(5, 7), 'EstimateTheilSenLine:ConstantPredictor');
end

function testRejectsInvalidData_(objTest)
% Mismatched lengths, NaN, Inf and non-vector matrices, including 0-by-3, raise InvalidData.
verifyError(objTest, @() EstimateTheilSenLine([1, 2, 3], [1, 2]), 'EstimateTheilSenLine:InvalidData');
verifyError(objTest, @() EstimateTheilSenLine([1, NaN, 3], [1, 2, 3]), 'EstimateTheilSenLine:InvalidData');
verifyError(objTest, @() EstimateTheilSenLine([1, 2, 3], [1, Inf, 3]), 'EstimateTheilSenLine:InvalidData');
verifyError(objTest, @() EstimateTheilSenLine(magic(3), 1:9), 'EstimateTheilSenLine:InvalidData');
verifyError(objTest, @() EstimateTheilSenLine(zeros(0, 3), []), 'EstimateTheilSenLine:InvalidData');
end
