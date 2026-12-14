function [dDataMatrix, bIsSignSwitched, ui32NumSwitches, ...
          bSignSwitchDetectionMask] = fixQuatSignDiscontinuity(dQuatSamples) %#codegen
%% SIGNATURE
% [dDataMatrix, bIsSignSwitched, ui32NumSwitches, bSignSwitchDetectionMask] = ...
%     fixQuatSignDiscontinuity(dQuatSamples)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Unwrap quaternion signs to keep adjacent samples in the same hemisphere when possible.
% Keep the supplied sign if the dot product against the previous corrected sample is zero.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dQuatSamples             (N,4) Real unit quaternion rows in a consistent convention.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dDataMatrix              (4,N) Corrected quaternion columns.
% bIsSignSwitched          (N,1) True at each negated sample.
% ui32NumSwitches          (1,1) Number of contiguous runs of negated samples.
% bSignSwitchDetectionMask (N,1) True at the first sample of each run.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-05-2024    Pietro Califano     Adapted from testChebyshevInterpolation script.
% 07-12-2024    Pietro Califano     Major bug fix in discontinuity detection (last occurrence was
%                                       being fixed incorrectly in some cases)
% 18-07-2025    Pietro Califano     Improve robustness of sign switch detection
% 06-08-2025    Pietro Califano     [HOTFIX] Replace sign switch detection method with more robust one.
%                                   Previous method was failing in case any of smooth zero crossing of 
%                                   any of the components!
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Choose signs by adjacent dot product and widen the sign-run count.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dQuatSamples (:,4) double {mustBeNumeric}
end
arguments (Output)
    dDataMatrix              (4,:) double
    bIsSignSwitched          (:,1) logical
    ui32NumSwitches          (1,1) uint32
    bSignSwitchDetectionMask (:,1) logical
end

%% Function code

% Keep the initial sign and allocate per-sample run metadata.
dNumSamples = size(dQuatSamples, 1);
bSignSwitchDetectionMask = false(dNumSamples, 1);
bIsSignSwitched = false(dNumSamples, 1);
ui32NumSwitches = uint32(0);

% Resolve each sample against the preceding corrected quaternion.
for dSample = 2:dNumSamples
    if real(dot(dQuatSamples(dSample - 1, :), dQuatSamples(dSample, :))) < 0
        dQuatSamples(dSample, :) = -dQuatSamples(dSample, :);
        bIsSignSwitched(dSample) = true;
        if ~bIsSignSwitched(dSample - 1)
            bSignSwitchDetectionMask(dSample) = true;
            ui32NumSwitches = ui32NumSwitches + 1;
        end
    end
end
dDataMatrix = dQuatSamples';
end
