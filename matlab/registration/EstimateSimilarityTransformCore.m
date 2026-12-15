function strSimilarity = EstimateSimilarityTransformCore(dSourcePoints, ...
                                                         dTargetPoints, ...
                                                         dWeights, ...
                                                         bEstimateScale, ...
                                                         enumLoss, ...
                                                         dHuberTuning, ...
                                                         ui32MaxIterations, ...
                                                         dRelativeTolerance) %#codegen
%% SIGNATURE
% strSimilarity = EstimateSimilarityTransformCore(dSourcePoints, dTargetPoints, dWeights, bEstimateScale, ...
%     enumLoss, dHuberTuning, ui32MaxIterations, dRelativeTolerance)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Positional MATLAB Coder entry point of EstimateSimilarityTransform. It fits target = s*R*source + t with
% positive s and a proper rotation R (Umeyama, 1991, IEEE Trans. Pattern Anal. Mach. Intell.) and applies
% the radial Huber loss by IRLS when enumLoss is HUBER. EstimateSimilarityTransform documents the loss, the
% reweighting and the convergence test. This function validates the values of its typed inputs. The
% caller converts the inputs to these classes.
% Only positively weighted pairs enter the fit, the rank test and the weighted sums. Zero-weight pairs
% still receive residuals.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dSourcePoints, dTargetPoints   Real finite 3-by-N double point columns with N >= 3.
% dWeights                      Finite nonnegative 1-by-N double weights, at least three positive.
% bEstimateScale                Estimate the scale when true. False fixes s = 1.
% enumLoss                      EnumSimilarityFitLoss member: SQUARED or HUBER.
% dHuberTuning                  Positive finite Huber cutoff multiplier k.
% ui32MaxIterations             Cap on Huber refits, at least one.
% dRelativeTolerance            Positive finite relative Huber convergence tolerance.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strSimilarity   Fit struct with the fields documented in EstimateSimilarityTransform.
% Errors          With prefix EstimateSimilarityTransform: InvalidPoints, InvalidWeights, InvalidOptions,
%                 DegenerateSource or InvalidScale.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Move the fit into a positional Coder entry point.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Exclude zero-weight pairs from the rank test and sums.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Select the loss with EnumSimilarityFitLoss.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Weight residuals before squaring them.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% EnumSimilarityFitLoss.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dSourcePoints (:,:) double
    dTargetPoints (:,:) double
    dWeights (:,:) double
    bEstimateScale (1,1) logical
    enumLoss (1,1) EnumSimilarityFitLoss
    dHuberTuning (1,1) double
    ui32MaxIterations (1,1) uint32
    dRelativeTolerance (1,1) double
end
arguments (Output)
    strSimilarity (1,1) struct
end

% Validate correspondences and require enough positively weighted points to determine a rotation.
dNumPoints = size(dSourcePoints, 2);
if size(dSourcePoints, 1) ~= 3 || ~isequal(size(dSourcePoints), size(dTargetPoints)) || dNumPoints < 3 || ...
        ~isreal(dSourcePoints) || ~isreal(dTargetPoints) || ...
        any(~isfinite(dSourcePoints), 'all') || any(~isfinite(dTargetPoints), 'all')
    error('EstimateSimilarityTransform:InvalidPoints', ...
        'Source and target must have the same size, 3-by-N with N >= 3, and be real and finite.');
end
if ~isequal(size(dWeights), [1, dNumPoints]) || ~isreal(dWeights) || ...
        any(~isfinite(dWeights) | dWeights < 0) || nnz(dWeights) < 3
    error('EstimateSimilarityTransform:InvalidWeights', ...
        'Supply one finite nonnegative weight per pair, with at least three positive weights.');
end
if ~isfinite(dHuberTuning) || dHuberTuning <= 0 || ...
        ~isfinite(dRelativeTolerance) || dRelativeTolerance <= 0 || ...
        ui32MaxIterations < 1
    error('EstimateSimilarityTransform:InvalidOptions', ...
        'Use positive finite tuning and tolerance and a positive iteration cap.');
end

% Solve the squared-loss problem on the input weights.
dFitWeights = dWeights;
strFit = FitWeighted_(dSourcePoints, dTargetPoints, dFitWeights, bEstimateScale);
ui32Iterations = uint32(0);
bConverged = enumLoss == EnumSimilarityFitLoss.SQUARED;

% Reweight from the preceding residuals and return parameters from the final weighted solve.
bUsed = dWeights > 0;
while ~bConverged && ui32Iterations < ui32MaxIterations
    dResidualNorms = vecnorm(strFit.dResiduals(:, bUsed), 2, 1);
    dCutoff = dHuberTuning * (median(dResidualNorms) / 1.5382);

    % A zero cutoff would discard every pair with a nonzero residual.
    if dCutoff == 0
        bConverged = all(dResidualNorms == 0);
        break;
    end

    % Multiply the input weights by min(1, c/r) and refit.
    bDownweight = dResidualNorms > dCutoff;
    dRobustWeights = ones(size(dResidualNorms));
    dRobustWeights(bDownweight) = dCutoff ./ dResidualNorms(bDownweight);
    dFitWeights(bUsed) = dWeights(bUsed) .* dRobustWeights;
    strRefit = FitWeighted_(dSourcePoints, dTargetPoints, dFitWeights, bEstimateScale);

    % Bound the relative changes of scale, rotation and translation between successive fits.
    dTranslationReference = max(norm(strFit.dTranslation), strFit.dScale * sqrt(strFit.dSourceSpread));
    dScaleChange = abs(strRefit.dScale - strFit.dScale) / strFit.dScale;
    dRotationChange = norm(strRefit.dRotation - strFit.dRotation, 'fro') / sqrt(3);
    dTranslationChange = norm(strRefit.dTranslation - strFit.dTranslation) / dTranslationReference;
    bConverged = max([dScaleChange, dRotationChange, dTranslationChange]) < dRelativeTolerance;
    strFit = strRefit;
    ui32Iterations = ui32Iterations + 1;
end

% Collect the final fit with its iteration count and convergence flag.
strSimilarity = struct( ...
    'dScale', strFit.dScale, ...
    'dRotation', strFit.dRotation, ...
    'dTranslation', strFit.dTranslation, ...
    'dResiduals', strFit.dResiduals, ...
    'dWeights', strFit.dWeights, ...
    'dSourceCentroid', strFit.dSourceCentroid, ...
    'dSourceSpread', strFit.dSourceSpread, ...
    'dSourceScatterEigenvalues', strFit.dSourceScatterEigenvalues, ...
    'dWeightedRss', strFit.dWeightedRss, ...
    'ui32Iterations', ui32Iterations, ...
    'bConverged', bConverged);

% Name the generated C struct type.
coder.cstructname(strSimilarity, 'SSimilarityTransformFit');
end

function strFit = FitWeighted_(dSourcePoints, dTargetPoints, dWeights, bEstimateScale)
%% SIGNATURE
% strFit = FitWeighted_(dSourcePoints, dTargetPoints, dWeights, bEstimateScale)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Solve one weighted squared-loss similarity or rigid fit in closed form (Umeyama, 1991). Centroids, the
% rank test, the cross-covariance and the weighted residual sum use only positively weighted pairs, so the
% rank tolerance counts only those pairs and ignored outliers cannot overflow the sums.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dSourcePoints, dTargetPoints   Real finite 3-by-N point columns.
% dWeights                      Nonnegative 1-by-N weights with at least three positive entries.
% bEstimateScale                Estimate the scale when true. False fixes s = 1.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strFit   dScale, dRotation, dTranslation, dResiduals (3-by-N, including zero-weight pairs), dWeights,
%          dSourceCentroid, dSourceSpread, dSourceScatterEigenvalues and dWeightedRss.
% Errors   EstimateSimilarityTransform:DegenerateSource or EstimateSimilarityTransform:InvalidScale.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Add the weighted closed-form fit.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Restrict the rank test and sums to positive weights.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Weight residuals before squaring them.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dSourcePoints (3,:) double
    dTargetPoints (3,:) double
    dWeights (1,:) double
    bEstimateScale (1,1) logical
end
arguments (Output)
    strFit (1,1) struct
end

% Normalize the positive weights by their maximum before summation to avoid overflow.
bActive = dWeights > 0;
bAllActive = all(bActive);
dActiveWeights = dWeights(bActive);
dNumActive = numel(dActiveWeights);
dNormalizedWeights = dActiveWeights / max(dActiveWeights);
dNormalizedWeights = dNormalizedWeights / sum(dNormalizedWeights);

% Select the active pairs. Skip the copy when every pair is active.
if bAllActive
    dActiveSource = dSourcePoints;
    dActiveTarget = dTargetPoints;
else
    dActiveSource = dSourcePoints(:, bActive);
    dActiveTarget = dTargetPoints(:, bActive);
end

% Center relative to the first active pair to reduce cancellation in the centroids.
dSourceReference = dActiveSource(:, 1);
dTargetReference = dActiveTarget(:, 1);
dRelativeSource = dActiveSource - dSourceReference;
dRelativeTarget = dActiveTarget - dTargetReference;
dSourceOffset = dRelativeSource * dNormalizedWeights';
dTargetOffset = dRelativeTarget * dNormalizedWeights';
dSourceCentroid = dSourceReference + dSourceOffset;
dTargetCentroid = dTargetReference + dTargetOffset;
dCenteredSource = dRelativeSource - dSourceOffset;
dCenteredTarget = dRelativeTarget - dTargetOffset;

% Check the rank on the active pairs before squaring the source singular values.
dSqrtWeights = sqrt(dNormalizedWeights);
dWeightedSource = dCenteredSource .* dSqrtWeights;
dWeightedTarget = dCenteredTarget .* dSqrtWeights;
dSourceSingularValues = svd(dWeightedSource);
if dSourceSingularValues(2) <= max(3, dNumActive) * eps(dSourceSingularValues(1))
    error('EstimateSimilarityTransform:DegenerateSource', ...
        'The weighted centered source points must span at least two dimensions.');
end
dSourceScatterEigenvalues = dSourceSingularValues.^2;
dSourceSpread = sum(dSourceScatterEigenvalues);

% Correct the least-constrained axis if the unconstrained optimum is a reflection.
[dLeft, dSingular, dRight] = svd(dWeightedTarget * dWeightedSource');
dSigns = [1; 1; sign(det(dLeft * dRight'))];
dRotation = dLeft * diag(dSigns) * dRight';
dScale = 1;
if bEstimateScale
    dScale = dot(diag(dSingular), dSigns) / dSourceSpread;
    if ~isfinite(dScale) || dScale <= 0
        error('EstimateSimilarityTransform:InvalidScale', ...
            'The point pairs do not admit a positive finite fitted scale.');
    end
end

% Evaluate residuals in centered coordinates to avoid subtracting the translation twice.
dTranslation = dTargetCentroid - dScale * dRotation * dSourceCentroid;
dActiveResiduals = dCenteredTarget - dScale * dRotation * dCenteredSource;

% Scale the residuals by the square-root weights before squaring, so large residuals with small
% weights do not overflow.
dWeightedRss = sum((dActiveResiduals .* sqrt(dActiveWeights)).^2, 'all');

% Zero-weight pairs still receive residuals, in the same centered coordinates.
if bAllActive
    dResiduals = dActiveResiduals;
else
    dResiduals = ((dTargetPoints - dTargetReference) - dTargetOffset) - ...
        dScale * dRotation * ((dSourcePoints - dSourceReference) - dSourceOffset);
end

% Collect the closed-form fit.
strFit = struct( ...
    'dScale', dScale, ...
    'dRotation', dRotation, ...
    'dTranslation', dTranslation, ...
    'dResiduals', dResiduals, ...
    'dWeights', dWeights, ...
    'dSourceCentroid', dSourceCentroid, ...
    'dSourceSpread', dSourceSpread, ...
    'dSourceScatterEigenvalues', dSourceScatterEigenvalues, ...
    'dWeightedRss', dWeightedRss);

% Name the generated C struct type.
coder.cstructname(strFit, 'SSimilarityWeightedFit');
end
