classdef EnumSimilarityFitLoss < uint8
    %% DESCRIPTION
    % Loss of the point residuals in EstimateSimilarityTransform.
    %
    % SQUARED:
    %   Weighted least squares, solved in closed form (Umeyama, 1991).
    %
    % HUBER:
    %   Radial Huber loss on the residual norms, solved by iteratively reweighted least squares
    %   (Huber, 1964; Holland and Welsch, 1977). matlab/registration/README.md gives the weights and the
    %   convergence test.
    % -------------------------------------------------------------------------------------------------------------
    %% CHANGELOG
    % 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Add the loss selector of EstimateSimilarityTransform.
    % -------------------------------------------------------------------------------------------------------------
    %% DEPENDENCIES
    % None.
    % -------------------------------------------------------------------------------------------------------------

    enumeration
        SQUARED (0)
        HUBER (1)
    end
end
