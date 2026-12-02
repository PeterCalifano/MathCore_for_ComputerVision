function [dDCM, bValidity] = Quat2DCM(dQuatRot, bIS_VSRPplus) %#codegen
%% SIGNATURE
% [dDCM, bValidity] = Quat2DCM(dQuatRot, bIS_VSRPplus)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Convert a unit quaternion to a passive DCM (Markley and Crassidis, section 2.9.3).
% Validate the resulting DCM using the standard DCM tolerance.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dQuatRot     (4,1) Unit quaternion.
% bIS_VSRPplus (1,1) True for scalar last (VSRP+), false for scalar first (SVRP+, default).
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dDCM         (3,3) Proper DCM. Failed validation raises in MATLAB and MEX.
%              Standalone code returns a zero matrix.
% bValidity    (1,1) True if the DCM is valid, false on standalone failure.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 01-09-2023    Pietro Califano     Coded from reference. Validated.
% 27-04-2024    Pietro Califano     Modified convention of quaternion.
% 25-09-2025    Pietro Califano     Minor revision (update validations of args)
% 08-06-2026    Pietro Califano     Improve validation of DCM and remove previous checks
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Retain the DCM validation and zero fallback for every standalone call form.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% ValidateDCM.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dQuatRot     (4,1) double
    bIS_VSRPplus (1,1) logical = false
end
arguments (Output)
    dDCM      (3,3) double
    bValidity (1,1) logical
end

%% Function code

% DCM initialization
dDCM = coder.nullcopy(zeros(3, 3));

% Get quaternion components depending on quaternion order
if ~bIS_VSRPplus
    % Read the scalar-first components.
    dScalar  = dQuatRot(1);
    dQuatX = dQuatRot(2);
    dQuatY = dQuatRot(3);
    dQuatZ = dQuatRot(4);
else
    % Read the scalar-last components.
    dQuatX = dQuatRot(1);
    dQuatY = dQuatRot(2);
    dQuatZ = dQuatRot(3);
    dScalar  = dQuatRot(4);
end

% Form the passive rotation using the original product order.
dDCM(1, 1) = dScalar^2 + dQuatX^2 - dQuatY^2 - dQuatZ^2;
dDCM(2, 1) = 2*(dQuatX*dQuatY - dQuatZ*dScalar);
dDCM(3, 1) = 2*(dQuatX*dQuatZ + dQuatY*dScalar);

dDCM(1, 2) = 2*(dQuatX*dQuatY + dQuatZ*dScalar);
dDCM(2, 2) = dScalar^2 - dQuatX^2 + dQuatY^2 - dQuatZ^2;
dDCM(3, 2) = 2*(dQuatY*dQuatZ - dQuatX*dScalar);

dDCM(1, 3) = 2*(dQuatX*dQuatZ - dQuatY*dScalar);
dDCM(2, 3) = 2*(dQuatY*dQuatZ + dQuatX*dScalar);
dDCM(3, 3) = dScalar^2 - dQuatX^2 - dQuatY^2 + dQuatZ^2;

% Keep validation in the native control flow even for the one-output call.
bValidity = ValidateDCM(dDCM);
if ~bValidity
    dDCM = zeros(3);
end

end
