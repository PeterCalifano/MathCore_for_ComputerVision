function objTests = testEstimateSimilarityTransform
%% SIGNATURE
% objTests = testEstimateSimilarityTransform
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Test recovery, independent Procrustes fits, robust registration, and failure diagnostics.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% objTests   Function-based MATLAB test suite (1-by-M matlab.unittest.Test). MATLAB rejects an
%            arguments block in a function-based test entry point.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Cover weighted similarity and Huber registration.
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Check integer weights and zero-cutoff Huber fits.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Cover zero-weight pairs, raw options and the Coder core.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Cover exact optima, rank failures and the Huber cap.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Check a finite weighted RSS from overflowing squares.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% EstimateSimilarityTransform, EstimateSimilarityTransformCore,
% procrustes and chi2inv (Statistics and Machine Learning Toolbox).
% -------------------------------------------------------------------------------------------------------------

%% Function code
objTests = functiontests(localfunctions);
end

function setupOnce(objTest)
charRepoRoot = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
objTest.TestData.charOriginalPath = path;
addpath(fullfile(charRepoRoot, 'matlab', 'registration'), '-begin');

% Generate an asymmetric cloud and a known truth-to-estimate transform.
strOriginalRng = rng;
objRestoreRng = onCleanup(@() rng(strOriginalRng));
rng(241103, 'twister');
objTest.TestData.dSource = [4; 2; 7] + [4; 2; 3] .* randn(3, 100);
dAngle = pi / 6;
objTest.TestData.dRotation = [cos(dAngle), -sin(dAngle), 0; sin(dAngle), cos(dAngle), 0; 0, 0, 1];
objTest.TestData.dScale = 1.18;
objTest.TestData.dTranslation = [4; -5; 13];
objTest.TestData.dTarget = objTest.TestData.dScale * objTest.TestData.dRotation * ...
    objTest.TestData.dSource + objTest.TestData.dTranslation;
objTest.TestData.dNoisyTarget = objTest.TestData.dTarget + 1e-3 * randn(3, 100);
objTest.TestData.cellTuning = {'dHuberTuning', sqrt(chi2inv(0.95, 3)), ...
    'dRelativeTolerance', 1e-10, 'ui32MaxIterations', uint32(50)};
end

function teardownOnce(objTest)
path(objTest.TestData.charOriginalPath);
end

function testRecoversKnownTransform_(objTest)
% A noise-free target returns the generating transform and zero residuals.
strData = objTest.TestData;
strFit = EstimateSimilarityTransform(strData.dSource, strData.dTarget, strData.cellTuning{:}, ...
    dWeights=ones(1, 100), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
verifyEqual(objTest, strFit.dScale, strData.dScale, 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dRotation, strData.dRotation, 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dTranslation, strData.dTranslation, 'AbsTol', 1e-12);
verifyEqual(objTest, strFit.dResiduals, zeros(3, 100), 'AbsTol', 1e-12);
end

function testCoreRecoversKnownTransformFromPositionalInputs_(objTest)
% The Coder entry point takes typed positional settings and returns the generating transform.
strData = objTest.TestData;
strFit = EstimateSimilarityTransformCore(strData.dSource, ...
                                         strData.dTarget, ...
                                         ones(1, 100), ...
                                         true, ...
                                         true, ...
                                         sqrt(chi2inv(0.95, 3)), ...
                                         uint32(50), ...
                                         1e-10);
verifyTrue(objTest, strFit.bConverged);
verifyEqual(objTest, strFit.dScale, strData.dScale, 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dRotation, strData.dRotation, 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dTranslation, strData.dTranslation, 'AbsTol', 1e-12);

% The core checks the setting values itself.
verifyError(objTest, @() EstimateSimilarityTransformCore(strData.dSource, ...
                                                         strData.dTarget, ...
                                                         ones(1, 100), ...
                                                         true, ...
                                                         true, ...
                                                         -1, ...
                                                         uint32(50), ...
                                                         1e-10), ...
    'EstimateSimilarityTransform:InvalidOptions');
end

function testMatchesProcrustesWithNoise_(objTest)
% With noise, the fit matches the independent Procrustes solution.
strData = objTest.TestData;
[~, dAligned, strOracle] = procrustes(strData.dNoisyTarget', strData.dSource', ...
    'Scaling', true, ...
    'Reflection', false);
strFit = EstimateSimilarityTransform(strData.dSource, strData.dNoisyTarget, strData.cellTuning{:}, ...
    dWeights=ones(1, 100), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
verifyEqual(objTest, strFit.dScale, strOracle.b, 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dRotation, strOracle.T', 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dTranslation, strOracle.c(1,:)', 'AbsTol', 1e-12);
verifyEqual(objTest, strFit.dResiduals, strData.dNoisyTarget - dAligned', 'AbsTol', 1e-12);
end

function testCommonWeightFactorLeavesFitInvariant_(objTest)
% Scaling all weights by a common factor changes only the weighted residual sum.
strData = objTest.TestData;
dWeights = [0, 1:99];
strFirst = EstimateSimilarityTransform(strData.dSource, strData.dNoisyTarget, strData.cellTuning{:}, ...
    dWeights=dWeights, ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
strSecond = EstimateSimilarityTransform(strData.dSource, strData.dNoisyTarget, strData.cellTuning{:}, ...
    dWeights=8 * dWeights, ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
verifyEqual(objTest, strSecond.dScale, strFirst.dScale, 'AbsTol', 1e-13);
verifyEqual(objTest, strSecond.dRotation, strFirst.dRotation, 'AbsTol', 1e-13);
verifyEqual(objTest, strSecond.dTranslation, strFirst.dTranslation, 'AbsTol', 1e-12);
verifyEqual(objTest, strSecond.dSourceScatterEigenvalues, strFirst.dSourceScatterEigenvalues, 'AbsTol', 1e-12);
verifyEqual(objTest, strSecond.dWeightedRss, 8 * strFirst.dWeightedRss, 'RelTol', 1e-10);
end

function testIntegerWeightsMatchRepeatedPairsInProcrustes_(objTest)
% Integer weights give the Procrustes fit of the correspondingly repeated pairs.
strData = objTest.TestData;
dWeights = repmat([0, 1, 3, 2, 4], 1, 20);
dRepeated = repelem(1:numel(dWeights), dWeights);
[~, ~, strOracle] = procrustes(strData.dNoisyTarget(:,dRepeated)', strData.dSource(:,dRepeated)', ...
    'Scaling', true, ...
    'Reflection', false);
strFit = EstimateSimilarityTransform(strData.dSource, strData.dNoisyTarget, strData.cellTuning{:}, ...
    dWeights=dWeights, ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
verifyEqual(objTest, strFit.dScale, strOracle.b, 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dRotation, strOracle.T', 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dTranslation, strOracle.c(1,:)', 'AbsTol', 1e-12);
end

function testZeroWeightColumnsDoNotEnterRankTest_(objTest)
% Appending 1,000 zero-weight pairs to an admissible nearly collinear cloud must not make it degenerate.
dSource = diag([1, 1e-14, 0]);
dPadded = [dSource, zeros(3, 1000)];
strFit = EstimateSimilarityTransform(dPadded, dPadded, objTest.TestData.cellTuning{:}, ...
    dWeights=[ones(1, 3), zeros(1, 1000)], ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);

% Identical clouds have the exact optimum s = 1 with zero residuals.
verifyEqual(objTest, strFit.dScale, 1, 'AbsTol', 1e-12);
verifyEqual(objTest, strFit.dResiduals, zeros(3, 1003), 'AbsTol', 1e-13);
end

function testZeroWeightOutlierLeavesWeightedRssFinite_(objTest)
% An ignored pair with a 1e160 target keeps its residual but contributes nothing to the sum.
dSource = [eye(3), zeros(3, 1)];
dTarget = dSource;
dTarget(1, 4) = 1e160;
strFit = EstimateSimilarityTransform(dSource, dTarget, objTest.TestData.cellTuning{:}, ...
    dWeights=[1, 1, 1, 0], ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);

% The three active pairs are identical, so the fit is the identity.
verifyEqual(objTest, strFit.dWeightedRss, 0, 'AbsTol', 1e-28);
verifyEqual(objTest, strFit.dScale, 1, 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dRotation, eye(3), 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dResiduals(1, 4), 1e160, 'RelTol', 1e-14);
verifyEqual(objTest, strFit.dResiduals(2:3, 4), [0; 0], 'AbsTol', 1e-14);
end

function testSmallWeightsKeepLargeResidualRssFinite_(objTest)
% Residuals near 1e160 square to Inf, but weights of 1e-300 bring the weighted RSS to 4e20.
dSource = [eye(3), -eye(3)];
dTarget = 1e160 * diag([1, 2, 3]) * dSource;
strFit = EstimateSimilarityTransform(dSource, dTarget, objTest.TestData.cellTuning{:}, ...
    dWeights=1e-300 * ones(1, 6), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);

% The source scatter is I/3 and the cross-covariance 1e160*diag([1, 2, 3])/3, so R = I and
% s = 2e160. The residuals are -1e160, 0 and 1e160 along the axes, each on two pairs.
verifyEqual(objTest, strFit.dScale, 2e160, 'RelTol', 1e-14);
verifyEqual(objTest, strFit.dRotation, eye(3), 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dWeightedRss, 4e20, 'RelTol', 1e-14);
end

function testReflectedCloudHasExactProperOptimum_(objTest)
% For X = [D, -D] with D = diag(3,2,1) and Y = diag(1,1,-1)*X, the cross-covariance is diag(18,8,-2).
% The proper optimum flips the smallest axis: R = I and s = (18 + 8 - 2)/28 = 6/7.
dAxes = diag([3, 2, 1]);
dSource = [dAxes, -dAxes];
dTarget = diag([1, 1, -1]) * dSource;
strFit = EstimateSimilarityTransform(dSource, dTarget, objTest.TestData.cellTuning{:}, ...
    dWeights=ones(1, 6), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
verifyEqual(objTest, strFit.dRotation, eye(3), 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dScale, 6 / 7, 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dTranslation, zeros(3, 1), 'AbsTol', 1e-14);
end

function testKeepsProperRotationOnReflectedNearPlanarCloud_(objTest)
% A reflected near-planar cloud still returns a proper rotation with a small residual.
strData = objTest.TestData;
dSource = strData.dSource - [4; 2; 7];
dSource(3,:) = 1e-5 * dSource(3,:);
dReflected = diag([1, 1, -1]) * dSource;
strFit = EstimateSimilarityTransform(dSource, dReflected, strData.cellTuning{:}, ...
    dWeights=ones(1, 100), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
verifyEqual(objTest, det(strFit.dRotation), 1, 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dRotation' * strFit.dRotation, eye(3), 'AbsTol', 1e-13);
verifyGreaterThan(objTest, norm(strFit.dResiduals, 'fro'), 1e-5);
verifyLessThan(objTest, norm(strFit.dResiduals, 'fro'), 1e-3);
end

function testRankOneCrossCovarianceGivesObjectiveAndProperRotation_(objTest)
% The target collapses the cloud onto the x axis, so the cross-covariance is diag(2,0,0) and any
% rotation about x is optimal. The scale 2/4 and the objective 2 - 0.5*2 = 1 are still unique.
dSource = [zeros(3, 1), eye(3, 2), -eye(3, 2)];
dTarget = diag([1, 0, 0]) * dSource;
strFit = EstimateSimilarityTransform(dSource, dTarget, objTest.TestData.cellTuning{:}, ...
    dWeights=ones(1, 5), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
verifyEqual(objTest, strFit.dScale, 0.5, 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dWeightedRss, 1, 'AbsTol', 1e-14);
verifyEqual(objTest, det(strFit.dRotation), 1, 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dRotation' * strFit.dRotation, eye(3), 'AbsTol', 1e-14);
end

function testRecoversTransformFromThreePointTriangle_(objTest)
% Three noncollinear pairs, the smallest admissible sample, determine the transform exactly.
dSource = [0, 2, 0; 0, 0, 1; 0, 0, 0];
dRotation = [0, 0, 1; 1, 0, 0; 0, 1, 0];
dTranslation = [1; -2; 3];
dTarget = 0.5 * dRotation * dSource + dTranslation;
strFit = EstimateSimilarityTransform(dSource, dTarget, objTest.TestData.cellTuning{:}, ...
    dWeights=ones(1, 3), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
verifyEqual(objTest, strFit.dScale, 0.5, 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dRotation, dRotation, 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dTranslation, dTranslation, 'AbsTol', 1e-14);
end

function testRigidMatchesIndependentKabschFit_(objTest)
% With scaling and reflection disabled, procrustes solves the Kabsch rigid objective.
strData = objTest.TestData;
[~, ~, strOracle] = procrustes(strData.dNoisyTarget', strData.dSource', ...
    'Scaling', false, ...
    'Reflection', false);
strFit = EstimateSimilarityTransform(strData.dSource, strData.dNoisyTarget, strData.cellTuning{:}, ...
    dWeights=ones(1, 100), ...
    bEstimateScale=false, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
verifyEqual(objTest, strFit.dScale, 1);
verifyEqual(objTest, strFit.dRotation, strOracle.T', 'AbsTol', 1e-13);
verifyEqual(objTest, strFit.dTranslation, strOracle.c(1,:)', 'AbsTol', 1e-12);
end

function testHuberRecoversTransformWithGrossOutliers_(objTest)
% The Huber fit recovers the transform when 10% of the targets carry a gross offset.
strData = objTest.TestData;
dTarget = strData.dNoisyTarget;
dTarget(:,1:10) = dTarget(:,1:10) + [30; -10; 40];
strSquared = EstimateSimilarityTransform(strData.dSource, dTarget, strData.cellTuning{:}, ...
    dWeights=ones(1, 100), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.SQUARED);
strHuber = EstimateSimilarityTransform(strData.dSource, dTarget, strData.cellTuning{:}, ...
    dWeights=ones(1, 100), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.HUBER);
verifyTrue(objTest, strHuber.bConverged);
verifyEqual(objTest, strHuber.dScale, strData.dScale, 'AbsTol', 1e-3);
verifyEqual(objTest, strHuber.dRotation, strData.dRotation, 'AbsTol', 1e-3);
verifyEqual(objTest, strHuber.dTranslation, strData.dTranslation, 'AbsTol', 1e-2);
verifyGreaterThan(objTest, norm(strSquared.dTranslation - strData.dTranslation), 1);
end

function testHuberStopsAtIterationCap_(objTest)
% One refit cannot reach a 1e-10 tolerance from the outlier-biased start, so the cap ends the loop.
strData = objTest.TestData;
dTarget = strData.dNoisyTarget;
dTarget(:,1:10) = dTarget(:,1:10) + [30; -10; 40];
strFit = EstimateSimilarityTransform(strData.dSource, dTarget, ...
    dWeights=ones(1, 100), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.HUBER, ...
    dHuberTuning=sqrt(chi2inv(0.95, 3)), ...
    dRelativeTolerance=1e-10, ...
    ui32MaxIterations=uint32(1));
verifyEqual(objTest, strFit.ui32Iterations, uint32(1));
verifyFalse(objTest, strFit.bConverged);
end

function testHuberKeepsSquaredFitWhenMedianAloneIsZero_(objTest)
% A zero median residual stops the Huber loop at the squared fit without convergence.
dSource = [zeros(3, 8), [1; 0; 0], [-1; 0; 0], [0; 1; 0], [0; -1; 0]];
dTarget = diag([1, 2, 1]) * dSource;
strFit = EstimateSimilarityTransform(dSource, dTarget, objTest.TestData.cellTuning{:}, ...
    dWeights=ones(1, 12), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.HUBER);

% Opposite pairs give zero centroids, and aligning both positive axes minimizes the error over rotations.
% The origin pairs contribute no error. The four axis points contribute 2*(s-1)^2 + 2*(s-2)^2,
% minimized at s = 1.5. Eight residuals are zero and the four informative residual norms are 0.5.
verifyFalse(objTest, strFit.bConverged);
verifyEqual(objTest, strFit.dScale, 1.5, 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dRotation, eye(3), 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dTranslation, zeros(3, 1), 'AbsTol', 1e-14);
end

function testHuberConvergesOnExactTransform_(objTest)
% An exact transform converges under the Huber loss to the generating parameters.
dAxisPoints = diag([1, 2, 4]);
dSource = [zeros(3, 4), repelem([dAxisPoints, -dAxisPoints], 1, 2)];
dRotation = [0, -1, 0; 1, 0, 0; 0, 0, 1];
dTranslation = [3; -2; 4];
dTarget = 2 * dRotation * dSource + dTranslation;
strFit = EstimateSimilarityTransform(dSource, dTarget, objTest.TestData.cellTuning{:}, ...
    dWeights=ones(1, 16), ...
    bEstimateScale=true, ...
    enumLoss=EnumSimilarityFitLoss.HUBER);
verifyTrue(objTest, strFit.bConverged);
verifyEqual(objTest, strFit.dScale, 2, 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dRotation, dRotation, 'AbsTol', 1e-14);
verifyEqual(objTest, strFit.dTranslation, dTranslation, 'AbsTol', 1e-14);
end

function testRejectsInvalidInputs_(objTest)
% Invalid points, weights, scale and loss raise the documented identifiers.
strData = objTest.TestData;
cellFit = [strData.cellTuning, {'bEstimateScale', true, 'enumLoss', EnumSimilarityFitLoss.SQUARED}];
verifyError(objTest, @() EstimateSimilarityTransform(eye(2), eye(2), cellFit{:}, dWeights=[1, 1]), ...
    'EstimateSimilarityTransform:InvalidPoints');
verifyError(objTest, @() EstimateSimilarityTransform(eye(3), nan(3), cellFit{:}, dWeights=[1, 1, 1]), ...
    'EstimateSimilarityTransform:InvalidPoints');
verifyError(objTest, @() EstimateSimilarityTransform(eye(3), eye(3), cellFit{:}, dWeights=[1, -1, 1]), ...
    'EstimateSimilarityTransform:InvalidWeights');
verifyError(objTest, @() EstimateSimilarityTransform(eye(3), eye(3), cellFit{:}, dWeights=[1, 1, 0]), ...
    'EstimateSimilarityTransform:InvalidWeights');
verifyError(objTest, @() EstimateSimilarityTransform(eye(3), eye(3), cellFit{:}, dWeights=[1; 1; 1]), ...
    'EstimateSimilarityTransform:InvalidWeights');
verifyError(objTest, @() EstimateSimilarityTransform(repmat(1:3, 3, 1), eye(3), cellFit{:}, ...
    dWeights=[1, 1, 1]), 'EstimateSimilarityTransform:DegenerateSource');
verifyError(objTest, @() EstimateSimilarityTransform(eye(3), ones(3), cellFit{:}, dWeights=[1, 1, 1]), ...
    'EstimateSimilarityTransform:InvalidScale');
verifyError(objTest, @() EstimateSimilarityTransform(eye(3), eye(3), strData.cellTuning{:}, ...
    dWeights=[1, 1, 1], bEstimateScale=true, enumLoss='squared'), 'EstimateSimilarityTransform:InvalidOptions');
end

function testRejectsSourcesThatSpanFewerThanTwoDimensions_(objTest)
% Duplicate-only sources and sources that become collinear after zero weighting are degenerate.
cellFit = [objTest.TestData.cellTuning, {'bEstimateScale', true, 'enumLoss', EnumSimilarityFitLoss.SQUARED}];
verifyError(objTest, @() EstimateSimilarityTransform(repmat([1; 2; 3], 1, 4), eye(3, 4), cellFit{:}, ...
    dWeights=ones(1, 4)), 'EstimateSimilarityTransform:DegenerateSource');
dSource = [0, 1, 2, 0; 0, 0, 0, 1; 0, 0, 0, 0];
verifyError(objTest, @() EstimateSimilarityTransform(dSource, dSource, cellFit{:}, ...
    dWeights=[1, 1, 1, 0]), 'EstimateSimilarityTransform:DegenerateSource');
end

function testRejectsOptionsBeforeConversion_(objTest)
% Option values that logical, double or uint32 conversion would hide or reject, and losses given as text,
% numbers or arrays, raise InvalidOptions.
dSource = objTest.TestData.dSource;
dTarget = objTest.TestData.dTarget;
cellValid = {'dWeights', ones(1, 100), 'bEstimateScale', true, 'enumLoss', EnumSimilarityFitLoss.HUBER, ...
    'dHuberTuning', 1.5, 'dRelativeTolerance', 1e-10, 'ui32MaxIterations', uint32(5)};
cellInvalid = {'bEstimateScale', 2; 'bEstimateScale', [true, true]; 'bEstimateScale', 'yes'; ...
    'enumLoss', 'huber'; 'enumLoss', "huber"; 'enumLoss', 1; ...
    'enumLoss', [EnumSimilarityFitLoss.HUBER, EnumSimilarityFitLoss.SQUARED]; ...
    'dHuberTuning', [1, 2]; 'dHuberTuning', []; 'dHuberTuning', -1; 'dHuberTuning', true; ...
    'dRelativeTolerance', []; 'dRelativeTolerance', 0; ...
    'ui32MaxIterations', 2.5; 'ui32MaxIterations', 0; 'ui32MaxIterations', 2^33; 'ui32MaxIterations', NaN};
for dCase = 1:size(cellInvalid, 1)
    cellOptions = [cellValid, cellInvalid(dCase, :)];
    verifyError(objTest, @() EstimateSimilarityTransform(dSource, dTarget, cellOptions{:}), ...
        'EstimateSimilarityTransform:InvalidOptions', ...
        sprintf('Option %s, case %d.', cellInvalid{dCase, 1}, dCase));
end
end
