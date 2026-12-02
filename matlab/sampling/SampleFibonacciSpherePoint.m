function [dUnit, bValid] = SampleFibonacciSpherePoint(ui32Index, ui32Count) %#codegen
%% SIGNATURE
% [dUnit, bValid] = SampleFibonacciSpherePoint(ui32Index, ui32Count)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Sample one unit direction from a Fibonacci sphere grid. Points are ordered north to south at the
% midpoints of equal-height bands and advance in azimuth about +Z by the positive golden angle.
% Raise an error in MATLAB and MEX for an invalid index or count, or return a zero vector and false
% in standalone code.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% ui32Index  (1,1) Zero-based uint32 sample index, strictly less than ui32Count.
% ui32Count  (1,1) Positive uint32 sample count.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dUnit      (3,1) Cartesian unit direction.
% bValid     (1,1) True for a valid sample.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Sample one midpoint Fibonacci sphere direction; define the standalone output for invalid inputs.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    ui32Index (1,1) uint32
    ui32Count (1,1) uint32
end
arguments (Output)
    dUnit  (3,1) double
    bValid (1,1) logical
end

% Reject an out-of-range index, including every index for a zero count.
if ui32Index >= ui32Count
    if coder.target('MATLAB') || coder.target('MEX')
        error('SampleFibonacciSpherePoint:InvalidIndex', ...
            'Require a positive sample count and an index below it.');
    end
    dUnit = zeros(3, 1);
    bValid = false;
    return
end

% Place the sample at its band midpoint and rotate it by its zero-based azimuth increment.
dNumSamples = double(ui32Count);
dGoldenAngle = pi * (3.0 - sqrt(5.0));
dIndex = double(ui32Index);
dZ = 1.0 - (2.0 * dIndex + 1.0) / dNumSamples;
dRadius = sqrt(max(0.0, 1.0 - dZ * dZ));
dAzimuth = dGoldenAngle * dIndex;
dUnit = [dRadius * cos(dAzimuth); dRadius * sin(dAzimuth); dZ];
bValid = true;
end
