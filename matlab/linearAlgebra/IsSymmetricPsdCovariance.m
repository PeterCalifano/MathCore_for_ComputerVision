function bIsValid = IsSymmetricPsdCovariance(dCovariance, dSymmetryTol, dMinEigenvalueTol) %#codegen
%% SIGNATURE
% bIsValid = IsSymmetricPsdCovariance(dCovariance, dSymmetryTol, dMinEigenvalueTol)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check that a covariance matrix P is symmetric and positive semidefinite with positive variances.
% The function returns false for a non-square, empty, complex or non-finite matrix and for any variance
% that is not positive. Otherwise it forms the correlation matrix C = D^-1/2 * P * D^-1/2, with D the
% diagonal of P. It requires max(abs(C - C')) <= dSymmetryTol and requires the smallest eigenvalue of
% (C + C')/2 to be at least -dMinEigenvalueTol.
% The tests run on the correlation scale, so the result does not depend on the units of the states.
% A tolerance scaled by the norm of P would hide errors in the states with small variances.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dCovariance         Candidate covariance matrix.
% dSymmetryTol        Nonnegative finite bound on the largest asymmetry of the correlation matrix.
% dMinEigenvalueTol   Nonnegative finite bound on how far the smallest correlation eigenvalue may fall
%                     below zero.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% bIsValid   True for a finite real square covariance that passes both correlation-scale tests.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Check covariance symmetry and PSD on the correlation scale.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dCovariance (:,:) double
    dSymmetryTol (1,1) double {mustBeNonnegative, mustBeFinite}
    dMinEigenvalueTol (1,1) double {mustBeNonnegative, mustBeFinite}
end
arguments (Output)
    bIsValid (1,1) logical
end

% Reject empty, non-square, complex and non-finite matrices.
bIsValid = false;
if isempty(dCovariance) || size(dCovariance, 1) ~= size(dCovariance, 2) || ~isreal(dCovariance) || ...
        ~all(isfinite(dCovariance), 'all')
    return
end

% Reject any variance that is not positive, because the correlation scale needs its square root.
dVariances = diag(dCovariance);
if any(dVariances <= 0)
    return
end

% Scale rows and columns by the inverse standard deviations to form the correlation matrix.
dInvStdDev = 1 ./ sqrt(dVariances);
dCorrelation = (dInvStdDev .* dCovariance) .* dInvStdDev';

% Reject asymmetry larger than the symmetry tolerance.
if max(abs(dCorrelation - dCorrelation'), [], 'all') > dSymmetryTol
    return
end

% Require the smallest eigenvalue of the symmetrized correlation to stay within the tolerance of zero.
dEigenvalues = real(eig((dCorrelation + dCorrelation') / 2));
bIsValid = min(dEigenvalues) >= -dMinEigenvalueTol;
end
