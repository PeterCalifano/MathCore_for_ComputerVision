function strFit = FitLinearRegressionHCCMCore(dDesign, dResponse, enumCovarianceType, dConfidenceLevel) %#codegen
%% SIGNATURE
% strFit = FitLinearRegressionHCCMCore(dDesign, dResponse, enumCovarianceType, dConfidenceLevel)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Positional MATLAB Coder entry point of FitLinearRegressionHCCM. It fits ordinary least squares and forms
% the classical or heteroskedasticity-consistent covariance documented in FitLinearRegressionHCCM.
% This function validates the values of its typed inputs. The caller converts the inputs to these classes.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDesign              Real finite N-by-K double design with full column rank, N > K >= 1.
% dResponse            Real finite N-by-1 double response column.
% enumCovarianceType   EnumRegressionCovarianceType member.
% dConfidenceLevel     Confidence level strictly between zero and one.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strFit   Fit struct with the fields documented in FitLinearRegressionHCCM.
% Errors   With prefix FitLinearRegressionHCCM: InvalidData, InvalidOptions, RankDeficientDesign or
%          UnitLeverage.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Move the fit into a positional Coder entry point.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Use held-out prediction errors for high-leverage rows.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Test rank with one singular value decomposition.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Switch on EnumRegressionCovarianceType.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Scale influences before squaring residuals.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% EnumRegressionCovarianceType, tcdf, tinv (Statistics and Machine Learning Toolbox).
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dDesign (:,:) double
    dResponse (:,:) double
    enumCovarianceType (1,1) EnumRegressionCovarianceType
    dConfidenceLevel (1,1) double
end
arguments (Output)
    strFit (1,1) struct
end

% Validate the data and the options.
[dNumObservations, dNumCoefficients] = size(dDesign);
if ~isreal(dDesign) || ~isreal(dResponse) || dNumObservations <= dNumCoefficients || dNumCoefficients == 0 || ...
        any(~isfinite(dDesign), 'all') || ~isequal(size(dResponse), [dNumObservations, 1]) || ...
        any(~isfinite(dResponse))
    error('FitLinearRegressionHCCM:InvalidData', ...
        'Supply finite real N-by-K and N-by-1 inputs with N > K >= 1.');
end
if ~isreal(dConfidenceLevel) || ~isfinite(dConfidenceLevel) || dConfidenceLevel <= 0 || dConfidenceLevel >= 1
    error('FitLinearRegressionHCCM:InvalidOptions', 'Supply a confidence level in (0,1).');
end

% Store only the basis for the column space of the design.
[dBasis, dUpper] = qr(dDesign, 'econ');

% Solve on the QR factors and obtain leverages from the orthonormal design basis.
if ~HasFullColumnRank_(dUpper, dNumObservations)
    error('FitLinearRegressionHCCM:RankDeficientDesign', 'The design must have full column rank.');
end
dCoefficients = dUpper \ (dBasis' * dResponse);
dResiduals = dResponse - dDesign * dCoefficients;
dLeverages = sum(dBasis.^2, 2);
dDegreesOfFreedom = dNumObservations - dNumCoefficients;

% Form the per-observation residual standard deviations for the requested covariance. Take absolute
% values and square roots instead of squares, so large residuals do not overflow.
switch enumCovarianceType
    case EnumRegressionCovarianceType.CLASSICAL
        dResidualScale = repmat(norm(dResiduals) / sqrt(dDegreesOfFreedom), dNumObservations, 1);

    case EnumRegressionCovarianceType.HC0
        dResidualScale = abs(dResiduals);

    case EnumRegressionCovarianceType.HC1
        dResidualScale = sqrt(dNumObservations / dDegreesOfFreedom) * abs(dResiduals);

    case EnumRegressionCovarianceType.HC2
        % Multiply the absolute held-out prediction error |e_i/(1 - h_i)| by sqrt(1 - h_i).
        [dHeldOutErrors, dLeverageComplement] = ComputeHeldOutErrors_(dDesign, ...
                                                                      dResponse, ...
                                                                      dResiduals, ...
                                                                      dLeverages);
        dResidualScale = abs(dHeldOutErrors) .* sqrt(dLeverageComplement);

    case EnumRegressionCovarianceType.HC3
        % Use the absolute held-out prediction error |e_i/(1 - h_i)|.
        dHeldOutErrors = ComputeHeldOutErrors_(dDesign, ...
                                               dResponse, ...
                                               dResiduals, ...
                                               dLeverages);
        dResidualScale = abs(dHeldOutErrors);

    otherwise
        error('FitLinearRegressionHCCM:InvalidOptions', 'Unsupported covariance type.');
end

% Form the covariance as a Gram matrix of observation influences scaled by their residual standard
% deviations.
dWeightedInfluence = (dUpper \ dBasis') .* dResidualScale';
dCovariance = dWeightedInfluence * dWeightedInfluence';

% Use the lower t tail directly to retain precision for large test statistics.
dStandardErrors = sqrt(diag(dCovariance));
dTStatistics = dCoefficients ./ dStandardErrors;
dCriticalValue = -tinv((1 - dConfidenceLevel) / 2, dDegreesOfFreedom);
dPValues = 2 * tcdf(-abs(dTStatistics), dDegreesOfFreedom);
dConfidenceIntervals = dCoefficients + dStandardErrors * [-dCriticalValue, dCriticalValue];

% Collect the fit.
strFit = struct( ...
    'dCoefficients', dCoefficients, ...
    'dCovariance', dCovariance, ...
    'dStandardErrors', dStandardErrors, ...
    'dTStatistics', dTStatistics, ...
    'dPValues', dPValues, ...
    'dConfidenceIntervals', dConfidenceIntervals, ...
    'dLeverages', dLeverages, ...
    'dResiduals', dResiduals, ...
    'dDegreesOfFreedom', dDegreesOfFreedom);

% Name the generated C struct type.
coder.cstructname(strFit, 'SLinearRegressionHCCMFit');
end

function [dHeldOutErrors, dLeverageComplement] = ComputeHeldOutErrors_(dDesign, dResponse, dResiduals, dLeverages)
%% SIGNATURE
% [dHeldOutErrors, dLeverageComplement] = ComputeHeldOutErrors_(dDesign, dResponse, dResiduals, dLeverages)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Compute the held-out prediction errors y_i - x_i'*b_(i) = e_i/(1 - h_i) and the leverage complements
% 1 - h_i. For h_i <= 0.5 use the full-fit residual and leverage. Above 0.5, e_i and 1 - h_i both
% suffer cancellation, so refit without row i: the held-out error comes from the deleted fit and the
% complement is 1/(1 + norm(R_deleted' \ x_i)^2) (Sherman-Morrison; Belsley, Kuh and Welsch, 1980,
% Regression Diagnostics, Wiley, Appendix 2A, eq. 2A.2). Since sum(h_i) = K, at most 2*K rows need a refit.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDesign      Full-column-rank N-by-K design.
% dResponse    N-by-1 response.
% dResiduals   N-by-1 full-fit residuals.
% dLeverages   N-by-1 full-fit leverages.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dHeldOutErrors        N-by-1 held-out prediction errors.
% dLeverageComplement   N-by-1 leverage complements 1 - h_i.
% Errors                FitLinearRegressionHCCM:UnitLeverage if a deleted design is rank deficient.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Compute held-out errors from the deleted fit.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dDesign (:,:) double
    dResponse (:,1) double
    dResiduals (:,1) double
    dLeverages (:,1) double
end
arguments (Output)
    dHeldOutErrors (:,1) double
    dLeverageComplement (:,1) double
end

% Use the full-fit quantities where 1 - h_i >= 0.5 keeps them accurate.
dNumObservations = size(dDesign, 1);
dLeverageComplement = 1 - dLeverages;
dHeldOutErrors = dResiduals ./ dLeverageComplement;

for dRowIndex = 1:dNumObservations
    if dLeverages(dRowIndex) <= 0.5
        continue
    end

    % Refit without the row and require the deleted design to keep full column rank.
    bRetainedRows = (1:dNumObservations)' ~= dRowIndex;
    [dDeletedBasis, dDeletedUpper] = qr(dDesign(bRetainedRows, :), 'econ');
    if ~HasFullColumnRank_(dDeletedUpper, dNumObservations - 1)
        error('FitLinearRegressionHCCM:UnitLeverage', ...
            'HC2 and HC3 require a full-column-rank design after deleting row %d.', dRowIndex);
    end
    dDeletedCoefficients = dDeletedUpper \ (dDeletedBasis' * dResponse(bRetainedRows));
    dHeldOutErrors(dRowIndex) = dResponse(dRowIndex) - dDesign(dRowIndex, :) * dDeletedCoefficients;

    % Invert before squaring to avoid overflow in the squared norm.
    dTransformedRow = dDeletedUpper' \ dDesign(dRowIndex, :)';
    dLeverageComplement(dRowIndex) = (1 / hypot(1, norm(dTransformedRow)))^2;
end
end

function bFullColumnRank = HasFullColumnRank_(dUpper, dNumRows)
%% SIGNATURE
% bFullColumnRank = HasFullColumnRank_(dUpper, dNumRows)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Apply the same rank criterion to the full and row-deleted designs: the smallest singular value of the
% upper factor must exceed dNumRows*eps of the largest. One singular value decomposition gives both.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dUpper     Square upper factor from economy QR of the design.
% dNumRows   Number of rows in the design.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% bFullColumnRank   True if all singular values exceed the rank tolerance.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Share the rank criterion with row deletion.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Compute the singular values once.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dUpper (:,:) double
    dNumRows (1,1) double
end
arguments (Output)
    bFullColumnRank (1,1) logical
end

dSingularValues = svd(dUpper);
bFullColumnRank = dSingularValues(end) > dNumRows * eps(dSingularValues(1));
end
