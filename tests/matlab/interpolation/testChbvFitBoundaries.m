function tests = testChbvFitBoundaries
%% SIGNATURE
% tests = testChbvFitBoundaries
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify active coefficient packing, sign runs, fitting domains and zero-reference residuals.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB tests.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Cover runtime and padded capacity, sign ties and invalid intervals.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% fitChbvPolynomials, fitAttQuatChbvPolynmials, checkFitChbvPoly, fixQuatSignDiscontinuity.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function testPaddedAttitudeFitUsesPackedPrefix(testCase)
dTimes = linspace(-1, 1, 9)';
dExpectedQuat = [1; 2; 3; 4] / sqrt(30);
dQuat = repmat(dExpectedQuat, 1, numel(dTimes));
[dCoeffs, dScaledTimes, dRuns, ~, ui32Active] = fitAttQuatChbvPolynmials( ...
    uint32(2), dTimes, dQuat, -1, 1, true, uint32(4), uint32(4));
verifyEqual(testCase, dScaledTimes, dTimes);
verifySize(testCase, dRuns, [0, 2]);
verifyEqual(testCase, ui32Active, uint32(12));
verifyEqual(testCase, dCoeffs([1, 4, 7, 10]), dExpectedQuat, 'AbsTol', 1e-14);
verifyEqual(testCase, dCoeffs([2, 3, 5, 6, 8, 9, 11, 12]), zeros(8, 1), 'AbsTol', 1e-14);
verifyEqual(testCase, dCoeffs(13:end), zeros(8, 1));
end

function testAttitudeFitWithRuntimeStorageArguments(testCase)
assumeFalse(testCase, isempty(which('codegen')), 'MATLAB Coder is required.');
charBuildDir = tempname;
mkdir(charBuildDir);
testCase.addTeardown(@() CleanupRuntimeFitMex_(charBuildDir));
addpath(charBuildDir);

dTimes = (-4:4)' / 4;
dQuat = repmat([0.5; -0.5; 0.5; -0.5], 1, 9);
objConfig = coder.config('mex');
cellInputs = {coder.Constant(uint32(2)), dTimes, dQuat, -1, 1, ...
    coder.Constant(false), uint32(2), uint32(4)};
codegen('-config', objConfig, 'fitAttQuatChbvPolynmials', '-args', cellInputs, '-nargout', '5', ...
    '-o', fullfile(charBuildDir, 'AttQuatRuntimeStorage_mex'), ...
    '-d', fullfile(charBuildDir, 'build'));

[dCoeffs, dScaledTimes, dRuns, ~, ui32Active] = AttQuatRuntimeStorage_mex( ...
    uint32(2), dTimes, dQuat, -1, 1, false, uint32(4), uint32(4));
verifyEqual(testCase, dScaledTimes, dTimes);
verifySize(testCase, dRuns, [0, 2]);
verifyEqual(testCase, ui32Active, uint32(12));
verifyEqual(testCase, dCoeffs, [0.5; 0; 0; -0.5; 0; 0; 0.5; 0; 0; -0.5; zeros(10, 1)], ...
    'AbsTol', 1e-14);
end

function testSignChoicePreservesShortArc(testCase)
dFirst = [-.1; sqrt(.99); 0; 0];
dNext = [.8; .6; 0; 0];
dSamples = [dFirst, dNext, dNext];
[dCorrected, bSwitched, ui32Runs] = fixQuatSignDiscontinuity(dSamples.');
verifyEqual(testCase, dCorrected, dSamples);
verifyFalse(testCase, any(bSwitched));
verifyEqual(testCase, ui32Runs, uint32(0));

dTimes = [-1; 0; 1];
dCoeffs = fitAttQuatChbvPolynmials(uint32(2), dTimes, dSamples, -1, 1, false);
dAtMiddle = evalAttQuatChbvPolyWithCoeffs(uint32(2), uint32(4), 0, dCoeffs, -1, 1);
verifyEqual(testCase, dAtMiddle, dNext, 'AbsTol', 1e-14);
end

function testExactlyOrthogonalSignTie(testCase)
dFirst = [1, 1, 1, 1] / 2;
dOrthogonal = [-1, 1, -1, 1] / 2;
verifyEqual(testCase, dot(dFirst, dOrthogonal), 0);
verifyEqual(testCase, fixQuatSignDiscontinuity([dFirst; dOrthogonal]), ...
    [dFirst; dOrthogonal].');
verifyEqual(testCase, fixQuatSignDiscontinuity([dFirst; -dFirst; dOrthogonal]), ...
    [dFirst; dFirst; dOrthogonal].');
end

function testNarrowDomainFitUsesBothBoundsAndInterior(testCase)
dTimes = 1 + (0:3)' * eps(1);
dExpected = [-1; -1/3; 1/3; 1];
[dCoeffs, dScaledTimes] = fitChbvPolynomials(uint32(2), dTimes, ...
    dExpected.', dTimes(1), dTimes(end), false);
verifyEqual(testCase, dScaledTimes, dExpected, 'AbsTol', eps);
verifyEqual(testCase, dCoeffs, [0; 1; 0], 'AbsTol', 4 * eps);
end

function testRetainsMoreThan255SignRuns(testCase)
dTimes = linspace(-1, 1, 513)';
dQuat = [(-1).^(0:512); zeros(3, 513)];
[~, bSwitched, ui32Runs, bRunStarts] = fixQuatSignDiscontinuity(dQuat.');
verifyEqual(testCase, ui32Runs, uint32(256));
verifyEqual(testCase, find(bSwitched), (2:2:512)');
verifyEqual(testCase, bRunStarts, bSwitched);

[~, ~, dIntervals] = fitAttQuatChbvPolynmials(uint32(2), dTimes, dQuat, -1, 1, false);
verifySize(testCase, dIntervals, [256, 2]);
verifyEqual(testCase, dIntervals(end, :), [512, 513]);
end

function testZeroFitPassesDefaultChecking(testCase)
dTimes = linspace(-1, 1, 9)';
[dCoeffs, ~, strStats] = fitChbvPolynomials(uint32(2), dTimes, zeros(1, 9), -1, 1);
verifyEqual(testCase, dCoeffs, zeros(3, 1));
verifyEqual(testCase, strStats.dMaxRelErr, 0);
verifyEqual(testCase, strStats.dRelErrVec, zeros(1, 5000));
end

function testNonzeroResidualAtZeroReferenceFails(testCase)
dTimes = linspace(-1, 1, 9)';
strStats = checkFitChbvPoly(uint32(2), dTimes, [1; 0; 0], zeros(1, 9), -1, 1, false, false);
verifyEqual(testCase, strStats.dMaxRelErr, Inf);
verifyError(testCase, @() checkFitChbvPoly(uint32(2), dTimes, [1; 0; 0], ...
    zeros(1, 9), -1, 1, false, true), '');
end

function testFittersRejectCoincidentAndNonfiniteBounds(testCase)
dTimes = linspace(-1, 1, 9)';
dQuat = repmat([1; 0; 0; 0], 1, numel(dTimes));
for dDomain = [1, -Inf, 1; 1, 1, Inf]
    verifyError(testCase, @() fitChbvPolynomials(uint32(2), dTimes, zeros(1, 9), ...
        dDomain(1), dDomain(2), false), 'fitChbvPolynomials:InvalidDomain');
    verifyError(testCase, @() fitAttQuatChbvPolynmials(uint32(2), dTimes, dQuat, ...
        dDomain(1), dDomain(2), false), 'fitAttQuatChbvPolynmials:InvalidDomain');
end
end

function CleanupRuntimeFitMex_(charBuildDir)
%% SIGNATURE
% CleanupRuntimeFitMex_(charBuildDir)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Unload the runtime-storage MEX and remove its temporary build directory.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% charBuildDir    Temporary build directory added to the MATLAB path by the test.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Clean up the runtime-storage regression build.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    charBuildDir (1,:) char
end

%% Function code
clear AttQuatRuntimeStorage_mex
rmpath(charBuildDir);
rmdir(charBuildDir, 's');
end
