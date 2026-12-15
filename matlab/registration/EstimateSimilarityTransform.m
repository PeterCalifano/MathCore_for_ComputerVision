function strSimilarity = EstimateSimilarityTransform(dSourcePoints, dTargetPoints, options)
%% SIGNATURE
% strSimilarity = EstimateSimilarityTransform(dSourcePoints, dTargetPoints, options)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Fit target = s*R*source + t with positive s and a proper rotation R using Umeyama (1991,
% IEEE Trans. Pattern Anal. Mach. Intell.). Horn (1987, J. Opt. Soc. Am. A) discusses the
% symmetric scale criterion. Here the squared loss puts the residual in the target frame.
% The robust fit applies the radial Huber loss (Huber, 1964, Ann. Math. Statist.) by IRLS
% (Holland and Welsch, 1977, Commun. Stat. Theory Methods). Each refit multiplies the input
% weights by min(1,c/r), with c = k*median(r)/1.5382 over positive input weights. A zero
% residual retains its input weight. If c is zero, return the current fit without a refit
% and set bConverged only if all positively weighted residual norms are zero.
% Otherwise convergence bounds the relative scale change, the rotation change in Frobenius
% norm divided by sqrt(3), and the translation change relative to the larger of the preceding
% translation norm and scaled RMS source spread.
% Zero-weight pairs do not enter the fit, the rank test or dWeightedRss, but receive residuals.
% If the weighted cross-covariance of the centered clouds has rank one, for example when the
% target collapses onto a line, any rotation about the matched axis is optimal. The returned
% rotation is then one proper minimizer, and only the objective value and the scale are unique.
% This function checks the raw input classes and shapes and the option values that conversion
% would hide, then calls the Coder entry point EstimateSimilarityTransformCore.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dSourcePoints, dTargetPoints   Real finite 3-by-N numeric corresponding columns with N >= 3.
% options.dWeights              Nonnegative 1-by-N weights. Default is one per pair.
% options.bEstimateScale        Logical scalar, or numeric 0 or 1. Estimate scale when true (default).
%                               False fixes s = 1.
% options.enumLoss              Scalar EnumSimilarityFitLoss: SQUARED (default) or HUBER.
% options.dHuberTuning          Positive finite real scalar cutoff multiplier k.
%                               Default is sqrt(chi2inv(0.95,3)).
% options.ui32MaxIterations     Integer-valued real scalar in [1, intmax('uint32')] capping Huber refits.
%                               Default is 50.
% options.dRelativeTolerance    Positive finite real scalar relative Huber tolerance. Default is 1e-10.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strSimilarity   dScale, dRotation (target from source), dTranslation, dResiduals (target minus
%                 prediction), dWeights (used in the returned fit), dSourceCentroid,
%                 dSourceSpread (weighted mean squared radius about the centroid),
%                 dSourceScatterEigenvalues (descending, normalized by total weight),
%                 dWeightedRss (using dWeights), ui32Iterations (number of reweighted refits),
%                 and bConverged. A squared fit has zero reweighted refits and converges directly.
% Errors          With prefix EstimateSimilarityTransform: InvalidPoints, InvalidWeights,
%                 InvalidOptions, DegenerateSource (weighted centered rank below two), or
%                 InvalidScale (no positive finite fitted scale).
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Add weighted similarity and Huber registration.
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Retain the current fit when the Huber cutoff is zero.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Delegate the fit to EstimateSimilarityTransformCore.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Validate raw option values before conversion.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Document the rank-one cross-covariance case.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Select the loss with EnumSimilarityFitLoss.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% EstimateSimilarityTransformCore, EnumSimilarityFitLoss.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dSourcePoints
    dTargetPoints
    options.dWeights = ones(1, size(dSourcePoints, 2))
    options.bEstimateScale = true
    options.enumLoss = EnumSimilarityFitLoss.SQUARED
    options.dHuberTuning = 2.7954834829151074
    options.ui32MaxIterations = uint32(50)
    options.dRelativeTolerance = 1e-10
end
arguments (Output)
    strSimilarity (1,1) struct
end

% Reject inputs that the typed core would convert or reshape. The core checks the values.
if ~isnumeric(dSourcePoints) || ~isnumeric(dTargetPoints) || ~ismatrix(dSourcePoints) || ~ismatrix(dTargetPoints)
    error('EstimateSimilarityTransform:InvalidPoints', ...
        'Source and target must have the same size, 3-by-N with N >= 3, and be real and finite.');
end
if ~isnumeric(options.dWeights) || ~ismatrix(options.dWeights)
    error('EstimateSimilarityTransform:InvalidWeights', ...
        'Supply one finite nonnegative weight per pair, with at least three positive weights.');
end

% Check option shapes and the values that logical and uint32 conversion would hide. The loss must be the
% enumeration class, which rejects text.
bScaleFlagValid = isscalar(options.bEstimateScale) && ...
    (islogical(options.bEstimateScale) || ...
    (isnumeric(options.bEstimateScale) && isreal(options.bEstimateScale) && ...
    (options.bEstimateScale == 0 || options.bEstimateScale == 1)));
bLossValid = isa(options.enumLoss, 'EnumSimilarityFitLoss') && isscalar(options.enumLoss);
bTuningValid = isnumeric(options.dHuberTuning) && isreal(options.dHuberTuning) && isscalar(options.dHuberTuning);
bToleranceValid = isnumeric(options.dRelativeTolerance) && isreal(options.dRelativeTolerance) && ...
    isscalar(options.dRelativeTolerance);
bIterationsValid = isnumeric(options.ui32MaxIterations) && isreal(options.ui32MaxIterations) && ...
    isscalar(options.ui32MaxIterations) && isfinite(options.ui32MaxIterations) && ...
    fix(options.ui32MaxIterations) == options.ui32MaxIterations && options.ui32MaxIterations >= 1 && ...
    options.ui32MaxIterations <= double(intmax('uint32'));
if ~(bScaleFlagValid && bLossValid && bTuningValid && bToleranceValid && bIterationsValid)
    error('EstimateSimilarityTransform:InvalidOptions', ...
        'Use an EnumSimilarityFitLoss, positive finite tuning and tolerance, and a positive uint32-range cap.');
end

% Convert to the typed core inputs and fit.
strSimilarity = EstimateSimilarityTransformCore(full(double(dSourcePoints)), ...
                                                full(double(dTargetPoints)), ...
                                                full(double(options.dWeights)), ...
                                                logical(options.bEstimateScale), ...
                                                options.enumLoss, ...
                                                double(options.dHuberTuning), ...
                                                uint32(options.ui32MaxIterations), ...
                                                double(options.dRelativeTolerance));
end
