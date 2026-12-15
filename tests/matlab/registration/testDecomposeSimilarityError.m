function objTests = testDecomposeSimilarityError
%% SIGNATURE
% objTests = testDecomposeSimilarityError
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check the weighted error budget using exact point pairs and independent least-squares registration.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% objTests   Function-based MATLAB test suite (1-by-M matlab.unittest.Test). MATLAB rejects an
%            arguments block in a function-based test entry point.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 07-12-2026  Pietro Califano, Codex (GPT-6)  Verify the similarity error decomposition.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Cover ignored outliers, weight overflow and identity.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Cover propagated fit errors and the Coder core.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Check a finite budget from overflowing squares.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% DecomposeSimilarityError, DecomposeSimilarityErrorCore, procrustes (Statistics and Machine Learning Toolbox).
% -------------------------------------------------------------------------------------------------------------

%% Function code
objTests = functiontests(localfunctions);
end

function setupOnce(objTest)
charRoot = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
objTest.TestData.charOriginalPath = path;
addpath(fullfile(charRoot, 'matlab', 'registration'), '-begin');
dPositive = diag([1 2 3]);
objTest.TestData.dTruth = [dPositive, -dPositive];
objTest.TestData.dRotation = [0 -1 0; 1 0 0; 0 0 1];
end

function teardownOnce(objTest)
path(objTest.TestData.charOriginalPath);
end

function testOffsetThenRotationThenScale_(objTest)
% A known offset, quarter turn and 10% scale give a hand-derived budget.
dTruth = objTest.TestData.dTruth;
dOffset = [2; -1; 3];
dEstimate = 1.1 * objTest.TestData.dRotation * dTruth + dOffset;
strParts = DecomposeSimilarityError(dTruth, dEstimate, dWeights=ones(1,6));

% Each x/y pair has perpendicular vectors. Their contributions to the centered error are
% 2*2.21 and 8*2.21, plus 2*0.3^2 on z. The rigid fit leaves a 10% radial error on every point.
verifyEqual(objTest, [strParts.dTotal, strParts.dOffset, strParts.dRotation, ...
    strParts.dScale, strParts.dResidual, strParts.dRigidRss], ...
    [106.28, 84, 22, 0.28, 0, 0.28], 'AbsTol', 1e-12);
verifyEqual(objTest, strParts.dMeanError, dOffset, 'AbsTol', 1e-12);
dCenteredNorms = [sqrt(2.21), sqrt(8.84), 0.3];
verifyEqual(objTest, strParts.dErrorsUpToTranslation, [dCenteredNorms, dCenteredNorms], 'AbsTol', 1e-12);
verifyEqual(objTest, strParts.strSimilarity.dRotation, objTest.TestData.dRotation, 'AbsTol', 1e-12);
end

function testCoreGivesHandDerivedBudgetFromPositionalInputs_(objTest)
% The Coder entry point returns the same hand-derived budget as the public function.
dTruth = objTest.TestData.dTruth;
dEstimate = 1.1 * objTest.TestData.dRotation * dTruth + [2; -1; 3];
strParts = DecomposeSimilarityErrorCore(dTruth, dEstimate, ones(1, 6));
verifyEqual(objTest, [strParts.dTotal, strParts.dOffset, strParts.dRotation, ...
    strParts.dScale, strParts.dResidual, strParts.dRigidRss], ...
    [106.28, 84, 22, 0.28, 0, 0.28], 'AbsTol', 1e-12);
end

function testOppositeJitterRemainsAsResidual_(objTest)
% Opposite jitter on repeated points cannot be absorbed by the fit and stays in the residual.
dTruth = repmat(objTest.TestData.dTruth, 1, 2);
dDelta = 0.125;
dEstimate = 1.1 * objTest.TestData.dRotation * dTruth + ...
    [0; 0; dDelta] .* [ones(1,6), -ones(1,6)];
strParts = DecomposeSimilarityError(dTruth, dEstimate, dWeights=ones(1,12));

% At every source point the two estimates straddle the exact fitted target equally.
verifyEqual(objTest, strParts.dResidual, 0.1875, 'AbsTol', 1e-12);
verifyEqual(objTest, strParts.strSimilarity.dScale, 1.1, 'AbsTol', 1e-12);
end

function testIntegerWeightsEqualRepeatedPairs_(objTest)
% Integer weights give the budget of the correspondingly repeated pairs.
dTruth = objTest.TestData.dTruth + [5; 2; 7];
dEstimate = 0.9 * objTest.TestData.dRotation * dTruth + [2; 1; 3];
dEstimate(:,4) = dEstimate(:,4) + [0.07; 0; -0.02];
dWeights = [1 0 2 4 2 1];
dRepeated = repelem(1:6, dWeights);
strWeighted = DecomposeSimilarityError(dTruth, dEstimate, dWeights=dWeights);
strRepeated = DecomposeSimilarityError(dTruth(:,dRepeated), dEstimate(:,dRepeated), dWeights=ones(size(dRepeated)));

verifyEqual(objTest, strWeighted.dTotalWeight, 10);
verifyEqual(objTest, [strWeighted.dTotal, strWeighted.dOffset, strWeighted.dRotation, ...
    strWeighted.dScale, strWeighted.dResidual], ...
    [strRepeated.dTotal, strRepeated.dOffset, strRepeated.dRotation, strRepeated.dScale, strRepeated.dResidual], ...
    'AbsTol', 1e-11);
verifyEqual(objTest, strWeighted.dMeanError, strRepeated.dMeanError, 'AbsTol', 1e-12);
verifyEqual(objTest, strWeighted.dErrorsUpToTranslation(dRepeated), ...
    strRepeated.dErrorsUpToTranslation, 'AbsTol', 1e-12);
end

function testNoisyFitsAndClosure_(objTest)
% Noisy fits match independent Procrustes solutions, including the rigid residual, and the budget closes.
strOriginalRng = rng;
objRestoreRng = onCleanup(@() rng(strOriginalRng));
rng(20261207, 'twister');
dTruth = [3; 7; -2] + randn(3,40);
dEstimate = 0.85 * objTest.TestData.dRotation * dTruth + [2; -8; 1] + 0.3 * randn(3,40);
strParts = DecomposeSimilarityError(dTruth, dEstimate, dWeights=ones(1,40));

[~, dAligned, strOracle] = procrustes(dEstimate.', dTruth.', 'Scaling', true, 'Reflection', false);
[~, dRigidAligned] = procrustes(dEstimate.', dTruth.', 'Scaling', false, 'Reflection', false);
verifyEqual(objTest, strParts.strSimilarity.dScale, strOracle.b, 'AbsTol', 1e-12);
verifyEqual(objTest, strParts.strSimilarity.dTranslation, strOracle.c(1,:).', 'AbsTol', 1e-12);
verifyEqual(objTest, strParts.strSimilarity.dRotation, strOracle.T.', 'AbsTol', 1e-12);
verifyEqual(objTest, strParts.dResidual, norm(dEstimate.' - dAligned, 'fro')^2, 'AbsTol', 1e-12);
verifyEqual(objTest, strParts.dRigidRss, norm(dEstimate.' - dRigidAligned, 'fro')^2, 'AbsTol', 1e-12);
verifyEqual(objTest, strParts.dMeanError, mean(dEstimate, 2) - mean(dTruth, 2), 'AbsTol', 1e-12);
verifyEqual(objTest, strParts.dOffset + strParts.dRotation + strParts.dScale + strParts.dResidual, ...
    strParts.dTotal, 'RelTol', 1e-12);

strWeighted = DecomposeSimilarityError(dTruth, dEstimate, dWeights=rand(1,40));
verifyEqual(objTest, strWeighted.dOffset + strWeighted.dRotation + strWeighted.dScale + strWeighted.dResidual, ...
    strWeighted.dTotal, 'RelTol', 1e-12);
end

function testIgnoredOutlierLeavesBudgetFinite_(objTest)
% Three identical active pairs give a zero budget even when an ignored pair has a 1e160 target.
dTruth = [eye(3), zeros(3, 1)];
dEstimate = dTruth;
dEstimate(1, 4) = 1e160;
strParts = DecomposeSimilarityError(dTruth, dEstimate, dWeights=[1, 1, 1, 0]);
verifyEqual(objTest, [strParts.dTotal, strParts.dOffset, strParts.dRotation, ...
    strParts.dScale, strParts.dResidual, strParts.dRigidRss], zeros(1, 6), 'AbsTol', 1e-28);
verifyEqual(objTest, strParts.dErrorsUpToTranslation, [0, 0, 0, 1e160], 'RelTol', 1e-14);
end

function testRemovingIgnoredOutlierPreservesBudget_(objTest)
% Appending a zero-weight outlier leaves every budget term unchanged and adds one per-point norm.
dTruth = objTest.TestData.dTruth;
dEstimate = 1.1 * objTest.TestData.dRotation * dTruth + [2; -1; 3];
dEstimate(:, 2) = dEstimate(:, 2) + [0.05; -0.02; 0.01];
strReference = DecomposeSimilarityError(dTruth, dEstimate, dWeights=ones(1, 6));
strPadded = DecomposeSimilarityError([dTruth, [10; 10; 10]], [dEstimate, [1e160; -1e160; 0]], ...
    dWeights=[ones(1, 6), 0]);

verifyEqual(objTest, [strPadded.dTotal, strPadded.dOffset, strPadded.dRotation, ...
    strPadded.dScale, strPadded.dResidual, strPadded.dRigidRss], ...
    [strReference.dTotal, strReference.dOffset, strReference.dRotation, ...
    strReference.dScale, strReference.dResidual, strReference.dRigidRss], 'AbsTol', 1e-12);
verifyEqual(objTest, strPadded.dMeanError, strReference.dMeanError, 'AbsTol', 1e-12);
verifySize(objTest, strPadded.dErrorsUpToTranslation, [1, 7]);
verifyEqual(objTest, strPadded.dErrorsUpToTranslation(1:6), strReference.dErrorsUpToTranslation, 'AbsTol', 1e-12);
verifyEqual(objTest, strPadded.dErrorsUpToTranslation(7), sqrt(2) * 1e160, 'RelTol', 1e-14);
end

function testIdenticalCloudsGiveNonnegativeZeroRotationTerm_(objTest)
% Identical clouds have a zero budget. Roundoff must not make the rotation term negative.
strParts = DecomposeSimilarityError(eye(3), eye(3), dWeights=ones(1, 3));
verifyGreaterThanOrEqual(objTest, strParts.dRotation, 0);
verifyEqual(objTest, [strParts.dTotal, strParts.dOffset, strParts.dRotation, ...
    strParts.dScale, strParts.dResidual, strParts.dRigidRss], zeros(1, 6), 'AbsTol', 1e-15);
end

function testLargeCommonWeightKeepsMeanError_(objTest)
% A common weight of 1e300 still removes the exact unit offset from every error.
dTruth = eye(3);
strParts = DecomposeSimilarityError(dTruth, dTruth + 1, dWeights=1e300 * ones(1, 3));
verifyEqual(objTest, strParts.dMeanError, ones(3, 1), 'AbsTol', 1e-15);
verifyEqual(objTest, strParts.dErrorsUpToTranslation, zeros(1, 3), 'AbsTol', 1e-15);
verifyEqual(objTest, strParts.dOffset, 9e300, 'RelTol', 1e-14);
end

function testSmallWeightsKeepLargeErrorBudgetFinite_(objTest)
% Errors near 1e160 square to Inf, but weights of 1e-300 give a representable budget.
dTruth = [eye(3), -eye(3)];
dEstimate = 1e160 * diag([1, 2, 3]) * dTruth;
strParts = DecomposeSimilarityError(dTruth, dEstimate, dWeights=1e-300 * ones(1, 6));

% Both clouds are centered, the fit has R = I and s = 2e160, and the truth spread is 1.
% The errors are 1e160*[1, 2, 3] along the axes and the residuals 1e160*[-1, 0, 1], each on two pairs.
% The total is 2e-300*14e320, the scale term (2e160)^2*6e-300 and the residual 2e-300*2e320.
verifyEqual(objTest, strParts.dTotal, 2.8e21, 'RelTol', 1e-14);
verifyEqual(objTest, strParts.dOffset, 0, 'AbsTol', 1e-14);
verifyEqual(objTest, strParts.dRotation, 0, 'AbsTol', 1e-12 * 2.8e21);
verifyEqual(objTest, strParts.dScale, 2.4e21, 'RelTol', 1e-14);
verifyEqual(objTest, strParts.dResidual, 4e20, 'RelTol', 1e-14);
end

function testRejectsTotalWeightAboveRealmax_(objTest)
% Weights whose sum overflows cannot give representable weighted sums of squares.
dTruth = eye(3);
verifyError(objTest, @() DecomposeSimilarityError(dTruth, dTruth + 1, dWeights=repmat(realmax, 1, 3)), ...
    'DecomposeSimilarityError:InvalidWeights');
end

function testPropagatesFitErrors_(objTest)
% Collinear truth, two active weights and a nonfinite estimate raise the fit identifiers.
dCollinear = [0, 1, 2; 0, 0, 0; 0, 0, 0];
verifyError(objTest, @() DecomposeSimilarityError(dCollinear, dCollinear, dWeights=ones(1, 3)), ...
    'EstimateSimilarityTransform:DegenerateSource');
dTruth = objTest.TestData.dTruth;
verifyError(objTest, @() DecomposeSimilarityError(dTruth, dTruth, dWeights=[1, 1, 0, 0, 0, 0]), ...
    'EstimateSimilarityTransform:InvalidWeights');
dEstimate = dTruth;
dEstimate(2, 3) = Inf;
verifyError(objTest, @() DecomposeSimilarityError(dTruth, dEstimate, dWeights=ones(1, 6)), ...
    'EstimateSimilarityTransform:InvalidPoints');
end
