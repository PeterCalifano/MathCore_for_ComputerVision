function dProduct = qCross(dQuat1, dQuat2, bIS_VSRPplus) %#codegen
%% SIGNATURE
% dProduct = qCross(dQuat1, dQuat2, bIS_VSRPplus)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Multiply ordered quaternions using the established product matrix for each convention.
% For the imaginary basis products, i times j gives -k in scalar-last order and +k
% in scalar-first Hamilton order. If either operand is integer, promote both to double.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dQuat1       (4,1) Left quaternion.
% dQuat2       (4,1) Right quaternion.
% bIS_VSRPplus (1,1) Required convention flag. True for scalar last, false for scalar first.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dProduct     (4,1) Quaternion product using the selected convention.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 05-09-2023    Pietro Califano   Coded and validated for std quat.lib.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Document both required conventions and promote integer operands.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dQuat1       (4,1) {isvector, mustBeNumeric}
    dQuat2       (4,1) {isvector, mustBeNumeric}
    bIS_VSRPplus (1,1) logical {isscalar, islogical}
end
arguments (Output)
    dProduct (4,1)
end

%% Function code

% Convert integer operands before forming signed matrix entries.
if isinteger(dQuat1) || isinteger(dQuat2)
    dLeft = double(dQuat1);
    dRight = double(dQuat2);
else
    dLeft = dQuat1;
    dRight = dQuat2;
end

% Form the multiplication matrix in the requested convention.
if bIS_VSRPplus
    dProductMatrix = [dLeft(4), dLeft(3), -dLeft(2), dLeft(1);
                     -dLeft(3), dLeft(4), dLeft(1), dLeft(2);
                      dLeft(2), -dLeft(1), dLeft(4), dLeft(3);
                     -dLeft(1), -dLeft(2), -dLeft(3), dLeft(4)];
else
    dProductMatrix = [dLeft(1), -dLeft(2), -dLeft(3), -dLeft(4);
                      dLeft(2), dLeft(1), -dLeft(4), dLeft(3);
                      dLeft(3), dLeft(4), dLeft(1), -dLeft(2);
                      dLeft(4), -dLeft(3), dLeft(2), dLeft(1)];
end
dProduct = dProductMatrix * dRight;
end
