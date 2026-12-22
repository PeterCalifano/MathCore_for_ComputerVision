function tests = testIsSymmetricPsdCovariance
%% SIGNATURE
% tests = testIsSymmetricPsdCovariance
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check the correlation-scale symmetry and PSD tests on hand-derived 2-by-2 covariances, including
% mixed-unit matrices that a raw-scale test with a norm-scaled tolerance would accept.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Test the correlation-scale covariance check.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% IsSymmetricPsdCovariance.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
charTestFolder = fileparts(mfilename('fullpath'));
charMatlabFolder = fullfile(charTestFolder, '..', '..', '..', 'matlab');
testCase.TestData.charOriginalPath = path;
addpath(fullfile(charMatlabFolder, 'linearAlgebra'), '-begin');
end

function teardownOnce(testCase)
path(testCase.TestData.charOriginalPath);
end

function testRejectsSmallNegativeVarianceNextToLargeOne(testCase)
% The variance -1e-8 is negative. A raw-scale test with tolerance 64*eps*1e8 = 1.4e-6 accepts it.
verifyFalse(testCase, IsSymmetricPsdCovariance(diag([1e8, -1e-8]), 1e-12, 1e-12));
end

function testAcceptsValidMixedUnitCovariance(testCase)
% Variances 1e8 and 1e-8 with correlation 0.5 give the covariance 0.5*sqrt(1e8*1e-8) = 0.5.
% The correlation matrix [1, 0.5; 0.5, 1] has eigenvalues 0.5 and 1.5.
verifyTrue(testCase, IsSymmetricPsdCovariance([1e8, 0.5; 0.5, 1e-8], 1e-12, 1e-12));
end

function testAcceptsSingularCovariance(testCase)
% The second state is twice the first, so the correlation is [1, 1; 1, 1] with eigenvalues 0 and 2.
verifyTrue(testCase, IsSymmetricPsdCovariance([1, 2; 2, 4], 1e-12, 1e-12));
end

function testRejectsCorrelationAboveOne(testCase)
% A correlation of 1.0001 gives the correlation eigenvalue 1 - 1.0001 = -1e-4. With variances 1e8 and
% 1e-8 the smallest raw eigenvalue is only about -2e-12, which a norm-scaled tolerance accepts.
verifyFalse(testCase, IsSymmetricPsdCovariance([1e8, 1.0001; 1.0001, 1e-8], 1e-12, 1e-6));
end

function testSymmetryToleranceBoundsAsymmetry(testCase)
% Unit variances make the correlation equal to the matrix, with asymmetry 1e-6.
% A 1e-9 tolerance rejects it and a 1e-5 tolerance accepts it.
dCovariance = [1, 0.5; 0.5 + 1e-6, 1];
verifyFalse(testCase, IsSymmetricPsdCovariance(dCovariance, 1e-9, 1e-12));
verifyTrue(testCase, IsSymmetricPsdCovariance(dCovariance, 1e-5, 1e-12));
end

function testRejectsInvalidMatrices(testCase)
% Non-finite, complex, zero-variance, non-square and empty inputs are not valid covariances.
cellRejected = {[1, NaN; NaN, 1], [Inf, 0; 0, 1], [1, 1i; -1i, 1], diag([1, 0]), ones(2, 3), zeros(0, 0)};
for idCase = 1:numel(cellRejected)
    verifyFalse(testCase, IsSymmetricPsdCovariance(cellRejected{idCase}, 1e-12, 1e-12), ...
        sprintf('Rejected case %d.', idCase));
end
end

function testRejectsNegativeTolerances(testCase)
% Both tolerances are bounds on a distance and must be nonnegative.
verifyError(testCase, @() IsSymmetricPsdCovariance(eye(2), -1, 1e-12), 'MATLAB:validators:mustBeNonnegative');
verifyError(testCase, @() IsSymmetricPsdCovariance(eye(2), 1e-12, -1), 'MATLAB:validators:mustBeNonnegative');
end
