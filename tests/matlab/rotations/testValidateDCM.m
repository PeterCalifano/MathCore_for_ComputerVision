function tests = testValidateDCM
%% SIGNATURE
% tests = testValidateDCM
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Validate both branches of ValidateDCM: the assert branch errors on an invalid DCM, the output branch
% returns false without error. Cover real rotations, reflections, scaling, non-finite and complex entries,
% and the column-norm tolerance boundary.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 08-11-2026  Pietro Califano, Claude Opus 5.5    Test the assert and output branches of ValidateDCM.
% 08-11-2026  Pietro Califano, Claude Opus 5.5    Test the rejection of non-orthogonal unit columns.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Cover integer identity and invalid integer columns.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Cover inputs that are not 3x3 in both branches.
% 15-12-2026  Pietro Califano, Codex (GPT-6.3 Astra)  Check strict matrix bounds and handedness.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% ValidateDCM.
% -------------------------------------------------------------------------------------------------------------
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
charTestFolder = fileparts(mfilename('fullpath'));
charMatlabFolder = fullfile(charTestFolder, '..', '..', '..', 'matlab');
charRotationsFolder = fullfile(charMatlabFolder, 'rotations');
testCase.TestData.charOriginalPath = path;
addpath(charMatlabFolder, charRotationsFolder, fullfile(charRotationsFolder, 'quatLib'));
end

function teardownOnce(testCase)
path(testCase.TestData.charOriginalPath);
end

function testValidRotationsInBothBranches(testCase)
dTol = eps('single');

% Build a random rotation from a seeded local stream and the matrix exponential
objStream = RandStream('mt19937ar', 'Seed', 20261108);
dRotVec = randn(objStream, 3, 1);
dSkew = [0.0,         -dRotVec(3), dRotVec(2);
         dRotVec(3),  0.0,         -dRotVec(1);
         -dRotVec(2), dRotVec(1),  0.0];
dRandomDCM = expm(dSkew);

cellValidDCMs = {eye(3), dRandomDCM};

for idDCM = 1:numel(cellValidDCMs)
    verifyTrue(testCase, ValidateDCM(cellValidDCMs{idDCM}, dTol, true));
    verifyTrue(testCase, ValidateDCM(cellValidDCMs{idDCM}, dTol, false));
end
end

function testOutputBranchReturnsFalseWithoutError(testCase)
dTol = eps('single');
cellInvalidDCMs = BuildInvalidDCMs_();

for idDCM = 1:numel(cellInvalidDCMs)
    % Fail on any error or warning, then check the returned flag
    bValidity = verifyWarningFree(testCase, @() ValidateDCM(cellInvalidDCMs{idDCM}, dTol, false));
    verifyClass(testCase, bValidity, 'logical');
    verifyFalse(testCase, bValidity);
end
end

function testAssertBranchErrorsOnInvalidMatrices(testCase)
dTol = eps('single');
cellInvalidDCMs = BuildInvalidDCMs_();

for idDCM = 1:numel(cellInvalidDCMs)
    verifyError(testCase, @() ValidateDCM(cellInvalidDCMs{idDCM}, dTol, true), ?MException);
end
end

function testDefaultBranchIsAssertBranch(testCase)
dTol = eps('single');
cellInvalidDCMs = BuildInvalidDCMs_();

for idDCM = 1:numel(cellInvalidDCMs)
    verifyError(testCase, @() ValidateDCM(cellInvalidDCMs{idDCM}, dTol), ?MException);
end
end

function testRealValuedAssertComesFirst(testCase)
dTol = eps('single');

% Complex and non-finite: the real-valued assert must fire before the finite one
dComplexNonFiniteDCM = diag([1i, -1i, NaN]);

charMessage = '';
try
    ValidateDCM(dComplexNonFiniteDCM, dTol, true);
catch objException
    charMessage = objException.message;
end

verifySubstring(testCase, charMessage, 'real-valued');
end

function testColumnNormToleranceBoundary(testCase)
dTol = 1.0e-6;

% Scale the first column so that abs(dot(C1, C1) - 1) is 0.9*dTol or 1.1*dTol. The cross-product error is
% about half of that, so only the column-norm check decides the result.
dBelowDCM = diag([sqrt(1.0 + 0.9*dTol), 1.0, 1.0]);
dAboveDCM = diag([sqrt(1.0 + 1.1*dTol), 1.0, 1.0]);

verifyLessThan(testCase, norm(cross(dAboveDCM(:,1), dAboveDCM(:,2)) - dAboveDCM(:,3)), dTol);

verifyTrue(testCase, ValidateDCM(dBelowDCM, dTol, false));
verifyTrue(testCase, ValidateDCM(dBelowDCM, dTol, true));

verifyFalse(testCase, ValidateDCM(dAboveDCM, dTol, false));
verifyError(testCase, @() ValidateDCM(dAboveDCM, dTol, true), ?MException);
end

function testNonOrthogonalUnitColumnsAreInvalid(testCase)
dTol = 1.0e-6;

% Tilt column 2 towards column 1 by 1e-4 rad and rebuild column 3 as their normalized cross product. All
% columns have unit norm and the cross-product residual is about 5e-9, so only the orthogonality check fails.
dAngleError = 1.0e-4;
dColumn1 = [1.0; 0.0; 0.0];
dColumn2 = [sin(dAngleError); cos(dAngleError); 0.0];
dColumn3 = cross(dColumn1, dColumn2);
dColumn3 = dColumn3 / norm(dColumn3);
dShearedDCM = [dColumn1, dColumn2, dColumn3];

verifyLessThan(testCase, norm(cross(dColumn1, dColumn2) - dColumn3), dTol);
verifyGreaterThan(testCase, abs(dot(dColumn1, dColumn2)), dTol);

verifyFalse(testCase, ValidateDCM(dShearedDCM, dTol, false));
verifyError(testCase, @() ValidateDCM(dShearedDCM, dTol, true), ?MException);
end

function cellInvalidDCMs = BuildInvalidDCMs_()
% Build the invalid matrices shared by the branch tests
dNaNDCM = eye(3);
dNaNDCM(2,3) = NaN;

dInfDCM = eye(3);
dInfDCM(1,2) = Inf;

cellInvalidDCMs = {diag([1.0, 1.0, -1.0]), ...
                   2.0 * eye(3), ...
                   dNaNDCM, ...
                   dInfDCM, ...
                   diag([1i, -1i, 1.0])};
end

function testIntegerMatricesInBothBranches(testCase)
verifyTrue(testCase, ValidateDCM(int8(eye(3)), eps, false));
verifyTrue(testCase, ValidateDCM(int8(eye(3)), eps, true));
verifyFalse(testCase, ValidateDCM(uint8(zeros(3)), eps, false));
verifyError(testCase, @() ValidateDCM(uint8(zeros(3)), eps, true), ?MException);
end

function testOutputBranchReturnsFalseForWrongSize(testCase)
% A predicate call rejects every input that is not 3x3, including a scalar and an empty matrix.
cellWrongSizes = {eye(2), eye(4), ones(1, 9), 1.0, zeros(3, 0), [], cat(3, eye(3), eye(3)), single(eye(2))};

for idInput = 1:numel(cellWrongSizes)
    bValidity = verifyWarningFree(testCase, @() ValidateDCM(cellWrongSizes{idInput}, eps('single'), false));
    verifyClass(testCase, bValidity, 'logical');
    verifyFalse(testCase, bValidity);
end
end

function testAssertBranchErrorsOnWrongSize(testCase)
% The assert branch names the size failure before any value check.
cellWrongSizes = {eye(2), 1.0, diag([1i, -1i])};

for idInput = 1:numel(cellWrongSizes)
    charMessage = '';
    try
        ValidateDCM(cellWrongSizes{idInput}, eps('single'), true);
    catch objException
        charMessage = objException.message;
    end
    verifySubstring(testCase, charMessage, '3x3');
end
end

function testStrictMatrixBounds(testCase)
% A small shear passes each column check but exceeds the aggregate bound.
dShear = [1, 8e-7, 0; 0, 1, 0; 0, 0, 1];
verifyTrue(testCase, ValidateDCM(dShear, 1e-6, false, false));
verifyFalse(testCase, ValidateDCM(dShear, 1e-6, false, true));
verifyError(testCase, @() ValidateDCM(dShear, 1e-6, true, true), ?MException);

% Check a quarter turn, a reflection and equality at the determinant limit.
verifyTrue(testCase, ValidateDCM([0, -1, 0; 1, 0, 0; 0, 0, 1], 1e-6, false, true));
verifyFalse(testCase, ValidateDCM(diag([1, 1, -1]), 1e-6, false, true));
verifyFalse(testCase, ValidateDCM(diag([1, 1, -1]), 2, false, true));
end
