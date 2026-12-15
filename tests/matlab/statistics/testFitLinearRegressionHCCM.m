function objTests = testFitLinearRegressionHCCM
%% SIGNATURE
% objTests = testFitLinearRegressionHCCM
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check classical and robust OLS inference against literal covariances, leave-one-out
% refits, unit-leverage designs, and coverage of a known coefficient under heteroskedasticity.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% objTests   Function-based MATLAB test suite (1-by-M matlab.unittest.Test). MATLAB rejects an
%            arguments block in a function-based test entry point.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Cover OLS covariance and inference.
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Check near-unit and unequal leverage covariances.
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Check unit leverage when row deletion leaves a square design.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Check held-out errors at leverage 1 - 1e-18.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Check t, p and intervals and the documented errors.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Pass the enum to the core and check large residuals.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% FitLinearRegressionHCCM, FitLinearRegressionHCCMCore.
% -------------------------------------------------------------------------------------------------------------

%% Function code
objTests = functiontests(localfunctions);
end

function setupOnce(objTest)
charRepoRoot = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
objTest.TestData.charOriginalPath = path;
addpath(fullfile(charRepoRoot, 'matlab', 'statistics'), '-begin');

% Generate fixed designs and reproducible response noise using known coefficients.
strOriginalRng = rng;
objRestoreRng = onCleanup(@() rng(strOriginalRng));
rng(362071, 'twister');
objTest.TestData.dDesign = [ones(23, 1), randn(23, 2)];
objTest.TestData.dResponse = objTest.TestData.dDesign * [2; -1; 0.4] + randn(23, 1);
dPredictor = linspace(-2, 2, 64)';
objTest.TestData.dCoverageDesign = [ones(64, 1), dPredictor];
objTest.TestData.dTrueCoefficients = [0.5; -1.3];
dCoverageMean = objTest.TestData.dCoverageDesign * objTest.TestData.dTrueCoefficients;
objTest.TestData.dCoverageResponses = dCoverageMean + (0.25 + abs(dPredictor)) .* randn(64, 500);
end

function teardownOnce(objTest)
path(objTest.TestData.charOriginalPath);
end

function testHC3MatchesLeaveOneOutRefits_(objTest)
% HC3 equals the sum of squared leave-one-out coefficient changes.
dDesign = objTest.TestData.dDesign;
dResponse = objTest.TestData.dResponse;
strFit = FitLinearRegressionHCCM(dDesign, dResponse, ...
    enumCovarianceType=EnumRegressionCovarianceType.HC3, ...
    dConfidenceLevel=0.95);

% Drop each observation and solve its reduced system directly with backslash.
dReference = dDesign \ dResponse;
dCoefficientChanges = zeros(3, 23);
for dLeftOut = 1:23
    bUse = (1:23) ~= dLeftOut;
    dCoefficientChanges(:,dLeftOut) = (dDesign(bUse,:) \ dResponse(bUse)) - dReference;
end
verifyEqual(objTest, strFit.dCoefficients, dReference, 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dCovariance, dCoefficientChanges * dCoefficientChanges', 'AbsTol', 1e-13);
end

function testCoreMatchesLiteralCovarianceFromPositionalInputs_(objTest)
% The Coder entry point returns the literal HC0 covariance of the four-point fixture below.
strFit = FitLinearRegressionHCCMCore([1, -1; 1, -1; 1, 1; 1, 1], ...
                                     [0; 2; 1; 5], ...
                                     EnumRegressionCovarianceType.HC0, ...
                                     0.90);
verifyEqual(objTest, strFit.dCovariance, [0.625, 0.375; 0.375, 0.625], 'AbsTol', 1e-14);
end

function testHC3MatchesDeletionRefitsNearUnitLeverage_(objTest)
% HC3 matches leave-one-out refits when one leverage is close to one.
dDesign = [ones(1000, 1), [zeros(997, 1); 1e-7; -1e-7; 1]];
dResponse = [zeros(997, 1); 1; -1; 0];
strFit = FitLinearRegressionHCCM(dDesign, dResponse, ...
    enumCovarianceType=EnumRegressionCovarianceType.HC3, ...
    dConfidenceLevel=0.95);

% The two small nonzero predictors still identify the slope after deleting the last row.
dReference = dDesign \ dResponse;
dCoefficientChanges = zeros(2, 1000);
for dLeftOut = 1:1000
    bUse = (1:1000) ~= dLeftOut;
    dCoefficientChanges(:,dLeftOut) = (dDesign(bUse,:) \ dResponse(bUse)) - dReference;
end
dExpected = dCoefficientChanges * dCoefficientChanges';

% Compare in reference standard-error units because the slope and intercept have very different magnitudes.
dReferenceStd = sqrt(diag(dExpected));
dCovarianceScale = dReferenceStd * dReferenceStd';
verifyEqual(objTest, strFit.dCovariance ./ dCovarianceScale, dExpected ./ dCovarianceScale, 'AbsTol', 1e-8);
end

function testHighLeverageUsesHeldOutPredictionError_(objTest)
% For X = [1; 1e-9] and y = [1; 0] the first full-fit residual rounds to zero, but deleting row 1
% predicts 0 for y = 1. The leave-one-out coefficients are 0 and 1, so HC3 is about 1, t = 1 and,
% with one degree of freedom, p = 0.5. At 50% the Cauchy critical value is 1, giving [0, 2].
dDesign = [1; 1e-9];
dResponse = [1; 0];
strHC3 = FitLinearRegressionHCCM(dDesign, dResponse, ...
    enumCovarianceType=EnumRegressionCovarianceType.HC3, ...
    dConfidenceLevel=0.5);
dReference = dDesign \ dResponse;
dCoefficientChanges = [dDesign(2) \ dResponse(2), dDesign(1) \ dResponse(1)] - dReference;
verifyEqual(objTest, strHC3.dCovariance, sum(dCoefficientChanges.^2), 'RelTol', 1e-12);
verifyEqual(objTest, [strHC3.dStandardErrors, strHC3.dTStatistics, strHC3.dPValues], [1, 1, 0.5], ...
    'RelTol', 1e-12);
verifyEqual(objTest, strHC3.dConfidenceIntervals, [0, 2], 'AbsTol', 1e-12);

% HC2 scales the squared held-out error 1 by 1 - h_1 = 1e-18/(1 + 1e-18).
strHC2 = FitLinearRegressionHCCM(dDesign, dResponse, ...
    enumCovarianceType=EnumRegressionCovarianceType.HC2, ...
    dConfidenceLevel=0.5);
verifyEqual(objTest, strHC2.dCovariance, 1e-18, 'RelTol', 1e-12);
end

function testCovariancesOnFourPointFixture_(objTest)
% The two group means are 1 and 3. The intercept and slope are 2 and 1, and X'X = 4*I.
% The group squared residual totals are 2 and 8. The residual variance estimate is 10/2.
dDesign = [1, -1; 1, -1; 1, 1; 1, 1];
dResponse = [0; 2; 1; 5];
enumCovariances = [EnumRegressionCovarianceType.HC0, ...
                   EnumRegressionCovarianceType.HC1, ...
                   EnumRegressionCovarianceType.HC2, ...
                   EnumRegressionCovarianceType.CLASSICAL];
cellExpected = {[0.625, 0.375; 0.375, 0.625], [1.25, 0.75; 0.75, 1.25], ...
    [1.25, 0.75; 0.75, 1.25], [1.25, 0; 0, 1.25]};
for dCase = 1:numel(enumCovariances)
    strFit = FitLinearRegressionHCCM(dDesign, dResponse, ...
        enumCovarianceType=enumCovariances(dCase), ...
        dConfidenceLevel=0.90);
    verifyEqual(objTest, strFit.dCoefficients, [2; 1], 'AbsTol', 1e-14);
    verifyEqual(objTest, strFit.dCovariance, cellExpected{dCase}, 'AbsTol', 1e-14);
    verifyEqual(objTest, strFit.dLeverages, [0.5; 0.5; 0.5; 0.5], 'AbsTol', 1e-14);
    verifyEqual(objTest, strFit.dResiduals, [-1; 1; -2; 2], 'AbsTol', 1e-14);
    verifyEqual(objTest, strFit.dDegreesOfFreedom, 2);
end
end

function testLargeResidualsKeepCovariancesFinite_(objTest)
% The residuals are -1e160 and 1e160 and their squares overflow, but every covariance is order one.
dDesign = 1e160 * [1; 1];
dResponse = 1e160 * [0; 2];

% With x_i = 1e160, sum(x_i^2) = 2e320 and both leverages are 0.5, so HC0 is
% sum(x_i^2*e_i^2)/sum(x_i^2)^2 = 0.5. HC1 doubles it (N/(N - K) = 2), HC2 divides HC0 by
% 1 - h = 0.5 and HC3 by 0.25. CLASSICAL is (sum(e_i^2)/1)/sum(x_i^2) = 1.
enumCovariances = [EnumRegressionCovarianceType.CLASSICAL, ...
                   EnumRegressionCovarianceType.HC0, ...
                   EnumRegressionCovarianceType.HC1, ...
                   EnumRegressionCovarianceType.HC2, ...
                   EnumRegressionCovarianceType.HC3];
dExpected = [1, 0.5, 1, 1, 2];
for dCase = 1:numel(enumCovariances)
    strFit = FitLinearRegressionHCCM(dDesign, dResponse, ...
        enumCovarianceType=enumCovariances(dCase), ...
        dConfidenceLevel=0.95);
    verifyEqual(objTest, strFit.dCoefficients, 1, 'RelTol', 1e-14);
    verifyEqual(objTest, strFit.dCovariance, dExpected(dCase), 'RelTol', 1e-14);
end
end

function testCovariancesWithUnequalLeverages_(objTest)
% The line 2 + x leaves orthogonal residuals [1;-2;1]. In the normal equations
% a unit change in a response changes the coefficients by [1/3; x/2].
% Leverages are [5/6;1/3;5/6]. The squared residual weights for HC0 through HC3
% are respectively [1;4;1], [3;12;3], [6;6;6] and [36;9;36].
% Symmetry cancels the cross terms, giving the diagonal pairs below.
dDesign = [ones(3, 1), [-1; 0; 1]];
dResponse = [2; 0; 4];
enumCovariances = [EnumRegressionCovarianceType.HC0, ...
                   EnumRegressionCovarianceType.HC1, ...
                   EnumRegressionCovarianceType.HC2, ...
                   EnumRegressionCovarianceType.HC3];
cellExpected = {diag([2/3, 1/2]), diag([2, 3/2]), diag([2, 3]), diag([9, 18])};
for dCase = 1:numel(enumCovariances)
    strFit = FitLinearRegressionHCCM(dDesign, dResponse, ...
        enumCovarianceType=enumCovariances(dCase), ...
        dConfidenceLevel=0.95);
    verifyEqual(objTest, strFit.dCovariance, cellExpected{dCase}, 'AbsTol', 1e-12);
end
end

function testClassicalCauchyCaseGivesUnitStatistics_(objTest)
% X = [1; 1] and y = [0; 2] give b = 1, residual variance 2/1 and variance 2/2, so SE = t = 1.
% One degree of freedom is the Cauchy case: p = 0.5 and the 50% critical value is tan(pi/4) = 1.
strFit = FitLinearRegressionHCCM([1; 1], [0; 2], ...
    enumCovarianceType=EnumRegressionCovarianceType.CLASSICAL, ...
    dConfidenceLevel=0.5);
verifyEqual(objTest, [strFit.dCoefficients, strFit.dStandardErrors, strFit.dTStatistics, strFit.dPValues], ...
    [1, 1, 1, 0.5], 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dConfidenceIntervals, [0, 2], 'AbsTol', 1e-14);
end

function testZeroResponseGivesUndefinedTestStatistics_(objTest)
% A zero response gives a zero coefficient with zero standard error, so t and p are undefined.
strFit = FitLinearRegressionHCCM([1; 1], [0; 0], ...
    enumCovarianceType=EnumRegressionCovarianceType.CLASSICAL, ...
    dConfidenceLevel=0.95);
verifyEqual(objTest, [strFit.dCoefficients, strFit.dStandardErrors], [0, 0]);
verifyTrue(objTest, isnan(strFit.dTStatistics));
verifyTrue(objTest, isnan(strFit.dPValues));
end

function testHC3IntervalsCoverKnownHeteroskedasticSlope_(objTest)
% Simulated HC3 intervals cover the true slope at the nominal rate.
dDesign = objTest.TestData.dCoverageDesign;
dResponses = objTest.TestData.dCoverageResponses;
dTrueSlope = objTest.TestData.dTrueCoefficients(2);
dConfidence = 0.95;
bCovered = false(1, size(dResponses, 2));
for dTrial = 1:numel(bCovered)
    strFit = FitLinearRegressionHCCM(dDesign, dResponses(:,dTrial), ...
        enumCovarianceType=EnumRegressionCovarianceType.HC3, ...
        dConfidenceLevel=dConfidence);
    bCovered(dTrial) = strFit.dConfidenceIntervals(2,1) <= dTrueSlope && ...
        dTrueSlope <= strFit.dConfidenceIntervals(2,2);
end
% Allow three binomial standard errors for the simulated coverage rate.
dBinomialStandardError = sqrt(dConfidence * (1 - dConfidence) / numel(bCovered));
verifyEqual(objTest, mean(bCovered), dConfidence, 'AbsTol', 3 * dBinomialStandardError);
end

function testRejectsRankDeficiencyAndUnitLeverage_(objTest)
% A rank-deficient design and a row whose deletion removes the slope raise the documented errors.
verifyError(objTest, @() FitLinearRegressionHCCM(ones(4, 2), [1; 2; 4; 5], ...
    enumCovarianceType=EnumRegressionCovarianceType.HC3, dConfidenceLevel=0.95), ...
    'FitLinearRegressionHCCM:RankDeficientDesign');
for enumCovariance = [EnumRegressionCovarianceType.HC2, EnumRegressionCovarianceType.HC3]
    verifyError(objTest, @() FitLinearRegressionHCCM([ones(4, 1), [0; 0; 0; 1]], [1; 2; 4; 5], ...
        enumCovarianceType=enumCovariance, dConfidenceLevel=0.95), 'FitLinearRegressionHCCM:UnitLeverage');
end
end

function testRejectsUnitLeverageWithSquareDeletedDesign_(objTest)
% Deleting the middle row leaves a square design with an all-zero second column.
dDesign = [1, 0; 1, 2; 1, 0];
dResponse = [1; 3; 7];
enumCovariances = [EnumRegressionCovarianceType.HC2, EnumRegressionCovarianceType.HC3];
for dCase = 1:numel(enumCovariances)
    verifyError(objTest, @() FitLinearRegressionHCCM(dDesign, dResponse, ...
        enumCovarianceType=enumCovariances(dCase), ...
        dConfidenceLevel=0.95), 'FitLinearRegressionHCCM:UnitLeverage');
end
end

function testRejectsInvalidDataAndOptions_(objTest)
% N = K designs, row responses, Inf, confidence 1, empty or vector confidence and covariance types
% given as text, numbers or arrays raise the documented identifiers.
cellFit = {'enumCovarianceType', EnumRegressionCovarianceType.HC3, 'dConfidenceLevel', 0.95};
verifyError(objTest, @() FitLinearRegressionHCCM(eye(2), [1; 2], cellFit{:}), 'FitLinearRegressionHCCM:InvalidData');
verifyError(objTest, @() FitLinearRegressionHCCM(ones(3, 1), [1, 2, 3], cellFit{:}), ...
    'FitLinearRegressionHCCM:InvalidData');
verifyError(objTest, @() FitLinearRegressionHCCM([1; 2; Inf], [1; 2; 3], cellFit{:}), ...
    'FitLinearRegressionHCCM:InvalidData');
verifyError(objTest, @() FitLinearRegressionHCCM([1; 2; 3], [1; 2; Inf], cellFit{:}), ...
    'FitLinearRegressionHCCM:InvalidData');
verifyError(objTest, @() FitLinearRegressionHCCM({1; 2; 3}, [1; 2; 3], cellFit{:}), ...
    'FitLinearRegressionHCCM:InvalidData');

cellInvalid = {'dConfidenceLevel', 1; 'dConfidenceLevel', 0; 'dConfidenceLevel', []; ...
    'dConfidenceLevel', [0.9, 0.95]; 'dConfidenceLevel', '0.95'; ...
    'enumCovarianceType', 'HC3'; 'enumCovarianceType', "HC3"; 'enumCovarianceType', 4; ...
    'enumCovarianceType', [EnumRegressionCovarianceType.HC0, EnumRegressionCovarianceType.HC1]; ...
    'enumCovarianceType', ''};
for dCase = 1:size(cellInvalid, 1)
    cellOptions = [cellFit, cellInvalid(dCase, :)];
    verifyError(objTest, @() FitLinearRegressionHCCM([1; 2; 3], [1; 2; 4], cellOptions{:}), ...
        'FitLinearRegressionHCCM:InvalidOptions', ...
        sprintf('Option %s, case %d.', cellInvalid{dCase, 1}, dCase));
end
end
