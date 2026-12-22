function strParts = DecomposeSimilarityErrorCore(dTruthPoints, dEstimatedPoints, dWeights) %#codegen
%% SIGNATURE
% strParts = DecomposeSimilarityErrorCore(dTruthPoints, dEstimatedPoints, dWeights)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Positional MATLAB Coder entry point of DecomposeSimilarityError. It fits the squared-loss similarity once.
% For a positive scale the rigid objective has the same optimal rotation (Umeyama, 1991, IEEE Trans.
% Pattern Anal. Mach. Intell.), so the rigid residual reuses that rotation on the centered clouds.
% All sums run over positively weighted pairs only, with weights normalized by their maximum.
% The rotation term is a difference of two residual sums and cannot be negative in exact arithmetic,
% because R = I is a feasible rigid fit. A negative difference within N*eps of the cloud energy is set
% to zero. The cloud energy is the weighted sum of squared centered errors plus that of the centered truth.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dTruthPoints, dEstimatedPoints   Real finite 3-by-N double point columns with N >= 3.
% dWeights                        Finite nonnegative 1-by-N double weights, at least three positive.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strParts   Error budget struct with the fields documented in DecomposeSimilarityError.
% Errors     DecomposeSimilarityError:InvalidWeights if the total weight is not finite. Point and weight
%            errors of EstimateSimilarityTransformCore propagate.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Move the decomposition into a positional Coder entry point.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Reuse the similarity rotation for the rigid residual.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Sum over active pairs and normalize by the largest weight.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Clamp a roundoff-sized negative rotation term to zero.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Pass the squared loss as EnumSimilarityFitLoss.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Weight errors before squaring them.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% EstimateSimilarityTransformCore, EnumSimilarityFitLoss.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dTruthPoints (:,:) double
    dEstimatedPoints (:,:) double
    dWeights (:,:) double
end
arguments (Output)
    strParts (1,1) struct
end

% Fit the free-scale similarity with the squared loss. The Huber settings are unused by this loss.
strSimilarity = EstimateSimilarityTransformCore(dTruthPoints, ...
                                                dEstimatedPoints, ...
                                                dWeights, ...
                                                true, ...
                                                EnumSimilarityFitLoss.SQUARED, ...
                                                1, ...
                                                uint32(1), ...
                                                1);

% Normalize the active weights by their maximum and require a representable total weight.
bActive = dWeights > 0;
dActiveWeights = dWeights(bActive);
dMaxWeight = max(dActiveWeights);
dNormalizedWeights = dActiveWeights / dMaxWeight;
dNormalizedSum = sum(dNormalizedWeights);
dTotalWeight = dMaxWeight * dNormalizedSum;
if ~isfinite(dTotalWeight)
    error('DecomposeSimilarityError:InvalidWeights', ...
        'The total weight must be finite so the weighted sums of squares are representable.');
end

% Select the active pairs. Skip the copy when every pair is active.
dErrors = dEstimatedPoints - dTruthPoints;
if all(bActive)
    dActiveErrors = dErrors;
    dActiveTruth = dTruthPoints;
else
    dActiveErrors = dErrors(:, bActive);
    dActiveTruth = dTruthPoints(:, bActive);
end

% Center the error itself so the removed offset is independent of the fitted translation.
dMeanError = dActiveErrors * (dNormalizedWeights / dNormalizedSum).';
dCenteredActiveErrors = dActiveErrors - dMeanError;

% Scale the errors by the square-root weights before squaring, so large errors with small weights do not
% overflow.
dSqrtWeights = sqrt(dActiveWeights);
dCenteredRss = sum((dCenteredActiveErrors .* dSqrtWeights).^2, 'all');
dTotal = sum((dActiveErrors .* dSqrtWeights).^2, 'all');
dErrorsUpToTranslation = vecnorm(dErrors - dMeanError, 2, 1);

% The rigid residual (y - mean(y)) - R*(x - mean(x)) equals the centered error plus (I - R)*(x - mean(x)).
dCenteredTruth = dActiveTruth - strSimilarity.dSourceCentroid;
dRigidResiduals = dCenteredActiveErrors + (eye(3) - strSimilarity.dRotation) * dCenteredTruth;
dRigidRss = sum((dRigidResiduals .* dSqrtWeights).^2, 'all');

% Clamp only negative rotation terms within the summation roundoff bound.
dTruthEnergy = dTotalWeight * strSimilarity.dSourceSpread;
dRotationTerm = dCenteredRss - dRigidRss;
dRoundoffBound = numel(dActiveWeights) * eps * (dCenteredRss + dTruthEnergy);
if dRotationTerm < 0 && dRotationTerm >= -dRoundoffBound
    dRotationTerm = 0;
end

% Compute the offset and scale terms from the closed forms. Apply the square-root weights before squaring.
dOffsetTerm = sum((sqrt(dTotalWeight) * dMeanError).^2);
dScaleTerm = ((strSimilarity.dScale - 1) * sqrt(dTruthEnergy))^2;

% Collect the budget.
strParts = struct( ...
    'dTotal', dTotal, ...
    'dOffset', dOffsetTerm, ...
    'dRotation', dRotationTerm, ...
    'dScale', dScaleTerm, ...
    'dResidual', strSimilarity.dWeightedRss, ...
    'dMeanError', dMeanError, ...
    'dErrorsUpToTranslation', dErrorsUpToTranslation, ...
    'dTotalWeight', dTotalWeight, ...
    'strSimilarity', strSimilarity, ...
    'dRigidRss', dRigidRss);

% Name the generated C struct type.
coder.cstructname(strParts, 'SSimilarityErrorBudget');
end
