classdef EnumRegressionCovarianceType < uint8
    %% DESCRIPTION
    % Covariance estimator of the ordinary least-squares coefficients in FitLinearRegressionHCCM.
    %
    % CLASSICAL:
    %   One common residual variance, s^2 (X'X)^-1.
    %
    % HC0, HC1, HC2, HC3:
    %   Heteroskedasticity-consistent sandwich estimators with per-observation weights e_i^2,
    %   e_i^2 N/(N - K), e_i^2/(1 - h_i) and e_i^2/(1 - h_i)^2 (White, 1980; MacKinnon and White, 1985).
    %   matlab/statistics/README.md gives the equations and references.
    % -------------------------------------------------------------------------------------------------------------
    %% CHANGELOG
    % 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Add the covariance selector of FitLinearRegressionHCCM.
    % -------------------------------------------------------------------------------------------------------------
    %% DEPENDENCIES
    % None.
    % -------------------------------------------------------------------------------------------------------------

    enumeration
        CLASSICAL (0)
        HC0 (1)
        HC1 (2)
        HC2 (3)
        HC3 (4)
    end
end
