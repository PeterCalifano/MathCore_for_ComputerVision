function dRotatedCovBlock = RotateCovBlock(dRotMatrix, dCovMatrix)
%% SIGNATURE
% dRotatedCovBlock = RotateCovBlock(dRotMatrix, dCovMatrix)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Rotate a three-dimensional covariance by the congruence R * P * transpose(R).
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dRotMatrix       (3,3) Rotation from the input covariance frame to the output frame.
% dCovMatrix       (3,3) Covariance in the input frame.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dRotatedCovBlock (3,3) Covariance in the output frame.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 12-09-2025    Pietro Califano     First implementation.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Describe the covariance congruence and its frame convention.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dRotMatrix (3,3) double
    dCovMatrix (3,3) double
end
arguments (Output)
    dRotatedCovBlock (3,3) double
end

%% Function code

dRotatedCovBlock = dRotMatrix * dCovMatrix * transpose(dRotMatrix);
end
