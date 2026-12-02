function tests = testNormalizeVector
%% SIGNATURE
% tests = testNormalizeVector
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify normalization, the legacy warning and threshold behavior, and silent fallback selection.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Convert the legacy tests; cover the fallback, norm overflow and subnormal lengths.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% NormalizeVector.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
charTestFolder = fileparts(mfilename('fullpath'));
charMatlabFolder = fullfile(charTestFolder, '..', '..', '..', 'matlab');
testCase.TestData.charOriginalPath = path;
addpath(fullfile(charMatlabFolder, 'linearAlgebra'));
end

function teardownOnce(testCase)
path(testCase.TestData.charOriginalPath);
end

function testNominalNormalization(testCase)
dUnit = NormalizeVector([3; 4; 0], 1.0e-12);
verifyEqual(testCase, dUnit, [0.6; 0.8; 0], 'AbsTol', 1.0e-14);
verifyEqual(testCase, norm(dUnit), 1.0, 'AbsTol', 1.0e-14);
end

function testDefaultTolerance(testCase)
dUnit = NormalizeVector([3; 4; 0]);
verifyEqual(testCase, dUnit, [0.6; 0.8; 0], 'AbsTol', 1.0e-14);
end

function testNearZeroVectorFallback(testCase)
dUnit = verifyWarning(testCase, @() NormalizeVector(zeros(3, 1), 1.0e-12), 'NormalizeVector:ZeroNorm');
verifyEqual(testCase, dUnit, zeros(3, 1));
end

function testLegacyNormalizesAtThreshold(testCase)
dMinNorm = 0.5;
dUnit = verifyWarningFree(testCase, @() NormalizeVector([dMinNorm; 0; 0], dMinNorm));
verifyEqual(testCase, dUnit, [1; 0; 0]);
end

function testFallbackOnUnusableInputs(testCase)
dMinNorm = 0.5;
dDefaultVector = [0; 3; 4];

% Cover both non-finite inputs and the inclusive norm boundary.
dInputs = [0, NaN, Inf, 0.25, dMinNorm; 0, 0, 0, 0, 0; 0, 0, 0, 0, 0];
for dColumn = 1:size(dInputs, 2)
    dUnit = verifyWarningFree(testCase, @() NormalizeVector(dInputs(:, dColumn), dMinNorm, dDefaultVector));
    verifyEqual(testCase, dUnit, [0; 0.6; 0.8], 'AbsTol', 1.0e-15);
end

dUnit = verifyWarningFree(testCase, @() NormalizeVector([0.75; 0; 0], dMinNorm, dDefaultVector));
verifyEqual(testCase, dUnit, [1; 0; 0]);
end

function testFallbackValidationOnlyOnUse(testCase)
dUnusableInput = zeros(3, 1);
dMinNorm = 0.5;
dInvalidDefaults = [0, 1, Inf; 0, NaN, 0; 0, 0, 0];
for dColumn = 1:size(dInvalidDefaults, 2)
    dDefaultVector = dInvalidDefaults(:, dColumn);
    verifyError(testCase, @() NormalizeVector(dUnusableInput, dMinNorm, dDefaultVector), ...
        'NormalizeVector:InvalidDefaultVector');
    verifyEqual(testCase, NormalizeVector([1; 0; 0], dMinNorm, dDefaultVector), [1; 0; 0]);
end

% Accept a usable default even when it is below the input's minimum norm.
dUnit = NormalizeVector(dUnusableInput, dMinNorm, [0; 0.125; 0]);
verifyEqual(testCase, dUnit, [0; 1; 0]);
end

function testOverflowingNorm(testCase)
dLarge = [realmax; realmax; 0];
dExpected = [1; 1; 0] / sqrt(2);
verifyEqual(testCase, NormalizeVector(dLarge), dExpected, 'AbsTol', eps);
verifyEqual(testCase, NormalizeVector(dLarge, realmax), dExpected, 'AbsTol', eps);
verifyEqual(testCase, NormalizeVector(dLarge, realmax, [0; 0; 1]), dExpected, 'AbsTol', eps);
verifyEqual(testCase, NormalizeVector(zeros(3, 1), eps, dLarge), dExpected, 'AbsTol', eps);

% A finite complex component can have an overflowing magnitude on its own.
dComplex = [complex(realmax, realmax); 0; 0];
verifyEqual(testCase, NormalizeVector(dComplex, eps), [1 + 1i; 0; 0] / sqrt(2), 'AbsTol', eps);
end

function testSubnormalDefault(testCase)
dTiny = eps(0);
dUnit = NormalizeVector(zeros(3, 1), eps, [dTiny; dTiny; 0]);
verifyEqual(testCase, dUnit, [1; 1; 0] / sqrt(2), 'AbsTol', eps);
verifyEqual(testCase, norm(dUnit), 1.0, 'AbsTol', eps);
end

function testSubnormalThresholds(testCase)
% The length of [e; e; 0] exceeds e even though its unscaled norm rounds to e.
dTiny = eps(0);
dVector = [dTiny; dTiny; 0];
dDefault = [0; 0; 1];
dExpected = [1; 1; 0] / sqrt(2);
verifyEqual(testCase, NormalizeVector(dVector, dTiny), dExpected, 'AbsTol', eps);
verifyEqual(testCase, NormalizeVector(dVector, dTiny, dDefault), dExpected, 'AbsTol', eps);
verifyEqual(testCase, NormalizeVector(dVector, 2 * dTiny, dDefault), dDefault);
dUnit = verifyWarning(testCase, @() NormalizeVector(dVector, 2 * dTiny), 'NormalizeVector:ZeroNorm');
verifyEqual(testCase, dUnit, zeros(3, 1));

% A subnormal 3-4-5 triple keeps the legacy and fallback choices at exact equality.
dVector = dTiny * [3; 4; 0];
verifyEqual(testCase, NormalizeVector(dVector, 5 * dTiny), [0.6; 0.8; 0], 'AbsTol', eps);
verifyEqual(testCase, NormalizeVector(dVector, 5 * dTiny, dDefault), dDefault);
end
