function strParts = DecomposeSimilarityError(dTruthPoints, dEstimatedPoints, options)
%% SIGNATURE
% strParts = DecomposeSimilarityError(dTruthPoints, dEstimatedPoints, dWeights=...)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Decompose the weighted squared error of corresponding 3-D points. The squared-loss rigid and similarity
% fits share a proper rotation (Umeyama, 1991, IEEE Trans. Pattern Anal. Mach. Intell.). Removing their
% shared mean error, then the rotation and scale, leaves the similarity residual.
% Zero-weight pairs do not enter any sum but keep their entry in dErrorsUpToTranslation.
% This function checks the raw input classes and shapes, then calls the Coder entry point
% DecomposeSimilarityErrorCore.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dTruthPoints, dEstimatedPoints   Corresponding 3-by-N numeric point columns in the same units.
% options.dWeights                Nonnegative 1-by-N weights with a finite sum. Default is one per pair.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strParts   dTotal, dOffset, dRotation, dScale and dResidual are weighted sums of squares.
%            dMeanError is the estimated-minus-truth mean error (3-by-1).
%            dErrorsUpToTranslation contains the centered error norms (1-by-N).
%            dTotalWeight is the sum of weights, strSimilarity is the free-scale fit, and
%            dRigidRss is the fixed-scale residual sum of squares.
% Errors     DecomposeSimilarityError:InvalidWeights if the weights sum to more than realmax. Point and
%            weight errors use the EstimateSimilarityTransform identifiers, and fit errors propagate.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 07-12-2026  Pietro Califano, Codex (GPT-6)  Decompose weighted similarity registration errors.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Delegate the decomposition to DecomposeSimilarityErrorCore.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% DecomposeSimilarityErrorCore.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dTruthPoints
    dEstimatedPoints
    options.dWeights = ones(1, size(dTruthPoints, 2))
end
arguments (Output)
    strParts (1,1) struct
end

% Reject inputs that the typed core would convert or reshape. The core checks the values.
if ~isnumeric(dTruthPoints) || ~isnumeric(dEstimatedPoints) || ~ismatrix(dTruthPoints) || ...
        ~ismatrix(dEstimatedPoints)
    error('EstimateSimilarityTransform:InvalidPoints', ...
        'Source and target must have the same size, 3-by-N with N >= 3, and be real and finite.');
end
if ~isnumeric(options.dWeights) || ~ismatrix(options.dWeights)
    error('EstimateSimilarityTransform:InvalidWeights', ...
        'Supply one finite nonnegative weight per pair, with at least three positive weights.');
end

% Convert to the typed core inputs and decompose.
strParts = DecomposeSimilarityErrorCore(full(double(dTruthPoints)), ...
                                        full(double(dEstimatedPoints)), ...
                                        full(double(options.dWeights)));
end
