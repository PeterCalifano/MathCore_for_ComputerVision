function tests = testIsFiniteRealScalar
%% SIGNATURE
% tests = testIsFiniteRealScalar
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify that finite real numeric scalars of every numeric class pass and that non-finite, complex, empty,
% non-scalar and non-numeric values fail.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Test the scalar check moved from the backend readers.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% IsFiniteRealScalar.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
charTestFolder = fileparts(mfilename('fullpath'));
charMatlabFolder = fullfile(charTestFolder, '..', '..', '..', 'matlab');
testCase.TestData.charOriginalPath = path;
addpath(fullfile(charMatlabFolder, 'misc'));
end

function teardownOnce(testCase)
path(testCase.TestData.charOriginalPath);
end

function testFiniteRealScalarsOfEveryNumericClassPass(testCase)
% Double, single and integer scalars pass, including zero, negative values and the finite extremes.
cellAccepted = {0, -2.5, realmax, -realmax, eps(0), single(0.5), single(-realmax('single')), ...
    int8(-128), uint8(255), int16(-3), uint16(3), int32(3), uint32(0), int64(-7), uint64(7)};
for idValue = 1:numel(cellAccepted)
    verifyTrue(testCase, IsFiniteRealScalar(cellAccepted{idValue}), ...
        sprintf('Accepted value %d of class %s.', idValue, class(cellAccepted{idValue})));
end
end

function testNonFiniteAndComplexScalarsFail(testCase)
% NaN and both infinities fail in double and single; a complex value fails even with zero imaginary part.
cellRejected = {NaN, Inf, -Inf, single(NaN), single(Inf), single(-Inf), 1i, single(2 + 3i), complex(1, 0)};
for idValue = 1:numel(cellRejected)
    verifyFalse(testCase, IsFiniteRealScalar(cellRejected{idValue}), ...
        sprintf('Rejected value %d of class %s.', idValue, class(cellRejected{idValue})));
end
end

function testEmptyAndNonScalarArraysFail(testCase)
% Empty numeric arrays and arrays with more than one element fail, also when every element is finite.
cellRejected = {[], zeros(0, 1), single([]), int32([]), [1, 2], [1; 2], ones(2, 2), uint8([1, 2])};
for idValue = 1:numel(cellRejected)
    verifyFalse(testCase, IsFiniteRealScalar(cellRejected{idValue}), ...
        sprintf('Rejected array %d of size %s.', idValue, mat2str(size(cellRejected{idValue}))));
end
end

function testNonNumericValuesFail(testCase)
% Text, logical values, structs and cells fail even when they hold or look like one finite number.
cellRejected = {'1', 'a', "1", true, false, struct('dValue', 1), {1}};
for idValue = 1:numel(cellRejected)
    verifyFalse(testCase, IsFiniteRealScalar(cellRejected{idValue}), ...
        sprintf('Rejected value %d of class %s.', idValue, class(cellRejected{idValue})));
end
end
