function dDCM = QuatSeq2DCM(dQuatRot, bIS_VSRPplus) %#codegen
%% SIGNATURE
% dDCM = QuatSeq2DCM(dQuatRot, bIS_VSRPplus)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Convert each unit quaternion column to a passive DCM using Quat2DCM.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dQuatRot     (4,N) Unit quaternion columns.
% bIS_VSRPplus (1,1) Required order flag. True for scalar last (VSRP+), false for scalar first (SVRP+).
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dDCM (3,3,N) Direction cosine matrices. Failed validation raises in MATLAB and MEX.
%      Standalone code returns a zero matrix for each invalid page.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 16-12-2023    Pietro Califano     Coded from reference.
% 16-07-2025    Pietro Califano     Change expected input shape
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Document the required convention and standalone page validation.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% Quat2DCM.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dQuatRot     (4,:) double {mustBeNumeric}
    bIS_VSRPplus (1,1) logical
end
arguments (Output)
    dDCM (3,3,:) double
end

%% Function code

% Keep each conversion and validation local to its page.
dNumQuats = size(dQuatRot, 2);
dDCM = coder.nullcopy(zeros(3, 3, dNumQuats));
for dPage = 1:dNumQuats
    dDCM(:, :, dPage) = Quat2DCM(dQuatRot(:, dPage), bIS_VSRPplus);
end
end
