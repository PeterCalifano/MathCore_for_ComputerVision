function tests = testSampleFibonacciSpherePoint
%% SIGNATURE
% tests = testSampleFibonacciSpherePoint
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify midpoint latitude, azimuth sign, ordering, unit length, and zero-based index bounds.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB test suite.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Test single points, grid invariants, the validity output and invalid indices.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% SampleFibonacciSpherePoint.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
charTestFolder = fileparts(mfilename('fullpath'));
charMatlabFolder = fullfile(charTestFolder, '..', '..', '..', 'matlab');
testCase.TestData.charOriginalPath = path;
addpath(fullfile(charMatlabFolder, 'sampling'));
end

function teardownOnce(testCase)
path(testCase.TestData.charOriginalPath);
end

function testSinglePointIsPositiveX(testCase)
[dUnit, bValid] = SampleFibonacciSpherePoint(uint32(0), uint32(1));
verifyTrue(testCase, bValid);
verifyEqual(testCase, dUnit, [1; 0; 0]);
end

function testTwoPointGrid(testCase)
dNorth = SampleFibonacciSpherePoint(uint32(0), uint32(2));
dSouth = SampleFibonacciSpherePoint(uint32(1), uint32(2));
verifyEqual(testCase, dNorth, [sqrt(3) / 2; 0; 0.5], 'AbsTol', 2.0e-16);
verifyEqual(testCase, dSouth(3), -0.5);
verifyEqual(testCase, atan2d(dSouth(2), dSouth(1)), 137.50776405003785, 'AbsTol', 6.0e-14);
verifyEqual(testCase, norm(dSouth), 1.0, 'AbsTol', 3.0e-16);
end

function testLatitudeOrderAndSymmetry(testCase)
ui32Count = uint32(17);
dLatitudes = zeros(double(ui32Count), 1);
for ui32Index = uint32(0):(ui32Count - uint32(1))
    dUnit = SampleFibonacciSpherePoint(ui32Index, ui32Count);
    verifyEqual(testCase, norm(dUnit), 1.0, 'AbsTol', 4.0e-16);
    dLatitudes(ui32Index + uint32(1)) = dUnit(3);
end

% Check the ordered band midpoints without constructing a reference sampler.
verifyTrue(testCase, all(diff(dLatitudes) < 0));
verifyEqual(testCase, dLatitudes, -flipud(dLatitudes), 'AbsTol', 2.0e-16);
verifyEqual(testCase, dLatitudes(9), 0.0);
verifyLessThan(testCase, dLatitudes(1), 1.0);
end

function testInvalidIndexOrCount(testCase)
charErrorId = 'SampleFibonacciSpherePoint:InvalidIndex';
verifyError(testCase, @() SampleFibonacciSpherePoint(uint32(0), uint32(0)), charErrorId);
verifyError(testCase, @() SampleFibonacciSpherePoint(uint32(1), uint32(1)), charErrorId);
verifyError(testCase, @() SampleFibonacciSpherePoint(uint32(17), uint32(17)), charErrorId);
end
