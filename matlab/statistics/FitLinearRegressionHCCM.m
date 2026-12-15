function strFit = FitLinearRegressionHCCM(dDesign, dResponse, options)
%% SIGNATURE
% strFit = FitLinearRegressionHCCM(dDesign, dResponse, options)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Fit an ordinary least-squares model with classical or heteroskedasticity-consistent
% covariance. See White (1980, Econometrica), MacKinnon and White (1985, J. Econometrics)
% and Long and Ervin (2000, The American Statistician). Use Student's t with N - K degrees
% of freedom for two-sided tests of zero coefficients and for confidence intervals.
% HC3 scales each squared held-out prediction error e_i/(1 - h_i) by one and HC2 by 1 - h_i.
% For h_i <= 0.5, use the full-fit residual and leverage. Above 0.5, refit without row i:
% take the held-out error from the deleted fit and compute 1 - h_i as
% 1 / (1 + norm(R_deleted' \ x_i)^2), where x_i is the design row as a column and
% R_deleted is the economy QR factor after deleting that row. This follows from
% Sherman-Morrison (Belsley, Kuh and Welsch, 1980, Regression Diagnostics, Wiley,
% Appendix 2A, eq. 2A.2). For both designs, require the smallest singular value of R to exceed
% M*eps of the largest, where M is the number of rows of the corresponding design.
% This function checks the raw input classes and shapes and the option shapes, then calls the
% Coder entry point FitLinearRegressionHCCMCore.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDesign                    Real finite N-by-K full-rank design, N > K >= 1. Include the intercept if needed.
% dResponse                  Real finite N-by-1 response column.
% options.enumCovarianceType  Scalar EnumRegressionCovarianceType: CLASSICAL, HC0, HC1, HC2 or HC3 (default).
% options.dConfidenceLevel   Real scalar confidence level strictly between zero and one. Default is 0.95.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strFit   dCoefficients, dCovariance, dStandardErrors, dTStatistics, dPValues, dConfidenceIntervals
%          (K-by-2, lower then upper), dLeverages, dResiduals (response minus fit), dDegreesOfFreedom.
%          A zero coefficient with zero standard error has undefined t and p (NaN).
% Errors   With prefix FitLinearRegressionHCCM: InvalidData, InvalidOptions, RankDeficientDesign,
%          or UnitLeverage (deleting an HC2 or HC3 row with h_i > 0.5 leaves a rank-deficient design).
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Add OLS with classical and HC0 through HC3 inference.
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Compute HC2 and HC3 leverage complements from a full QR basis.
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Bound QR storage and recompute high-leverage complements by deletion.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Delegate the fit to FitLinearRegressionHCCMCore.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Validate raw option shapes before conversion.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Take high-leverage held-out errors from the deleted fit.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Select the covariance with EnumRegressionCovarianceType.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% FitLinearRegressionHCCMCore, EnumRegressionCovarianceType, tcdf, tinv (Statistics and Machine Learning Toolbox).
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dDesign
    dResponse
    options.enumCovarianceType = EnumRegressionCovarianceType.HC3
    options.dConfidenceLevel = 0.95
end
arguments (Output)
    strFit (1,1) struct
end

% Reject inputs that the typed core would convert or reshape. The core checks the values.
if ~isnumeric(dDesign) || ~isnumeric(dResponse) || ~ismatrix(dDesign) || ~ismatrix(dResponse)
    error('FitLinearRegressionHCCM:InvalidData', ...
        'Supply finite real N-by-K and N-by-1 inputs with N > K >= 1.');
end

% Require the enumeration class, which rejects text, and check the level shape. The core checks the level range.
if ~(isa(options.enumCovarianceType, 'EnumRegressionCovarianceType') && isscalar(options.enumCovarianceType)) || ...
        ~isnumeric(options.dConfidenceLevel) || ~isreal(options.dConfidenceLevel) || ...
        ~isscalar(options.dConfidenceLevel)
    error('FitLinearRegressionHCCM:InvalidOptions', ...
        'Supply a supported covariance and confidence level in (0,1).');
end

% Convert to the typed core inputs and fit.
strFit = FitLinearRegressionHCCMCore(full(double(dDesign)), ...
                                     full(double(dResponse)), ...
                                     options.enumCovarianceType, ...
                                     double(options.dConfidenceLevel));
end
