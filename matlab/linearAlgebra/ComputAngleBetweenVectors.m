function dAngle_rad = ComputAngleBetweenVectors(dVec1, dVec2, bNearParallelRobust) %#codegen
%% SIGNATURE
% dAngle_rad = ComputAngleBetweenVectors(dVec1, dVec2, bNearParallelRobust)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Computes the angle between two 3D vectors in radians. Two formulations are available:
%   - Default: acos(dot) — simple and sufficient for general use.
%   - Robust:  atan2(norm(cross), dot) — numerically stable near 0 and pi where acos loses precision.
% The formulation is selected via bNearParallelRobust. Finite, nonzero real vectors can have any scale.
% Identical finite, nonzero vectors have angle zero.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dVec1                 (3,1) First vector [any unit]
% dVec2                 (3,1) Second vector [any unit]
% bNearParallelRobust   (1,1) If true, use atan2 formulation for near-parallel robustness [default: false]
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dAngle_rad            (1,1) Angle between the two vectors [rad], or NaN for an undefined angle.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 12-04-2026    Pietro Califano     Modernized interface, imported to MathCore from RCS-1. Added dual formulation with bNearParallelRobust switch.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Clamp the cosine, resolve identical inputs and preserve native buffers.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% [-]
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dVec1               (3,1) double {mustBeNumeric}
    dVec2               (3,1) double {mustBeNumeric}
    bNearParallelRobust (1,1) logical {coder.mustBeConst} = false
end
arguments (Output)
    dAngle_rad (1,1) double
end

%% Function code

% Return NaN when the real angle is undefined.
dNorm1 = norm(dVec1);
dNorm2 = norm(dVec2);
if ~isreal(dVec1) || ~isreal(dVec2) || dNorm1 == 0 || dNorm2 == 0
    dAngle_rad = NaN;
    return
end

% Keep the legacy cosine ratio when the product has a normal finite scale.
bNormalNorms = isfinite(dNorm1) && isfinite(dNorm2) && dNorm1 >= realmin && dNorm2 >= realmin;
if ~bNearParallelRobust && bNormalNorms
    dNormProduct = dNorm1 * dNorm2;
    if isfinite(dNormProduct) && dNormProduct >= realmin
        dDot = dot(dVec1, dVec2);
        if isfinite(dDot)
            % Resolve exact coincidence before the norm product can round the cosine below one.
            if all(dVec1 == dVec2)
                dAngle_rad = 0.0;
            else
                dAngle_rad = acos(min(1, max(-1, dDot / dNormProduct)));
            end
            return
        end
    end
end

% Retain unit normalization where both norms are well resolved.
if bNearParallelRobust && bNormalNorms
    dScaledVec1 = dVec1 / dNorm1;
    dScaledVec2 = dVec2 / dNorm2;
else
    % Distinguish finite norms that overflow from undefined input components.
    if ~bNormalNorms && (~all(isfinite(dVec1)) || ~all(isfinite(dVec2)))
        dAngle_rad = NaN;
        return
    end

    % Cancel each vector's scale before taking its cross and dot products.
    dScaledVec1 = dVec1 / max(abs(dVec1));
    dScaledVec2 = dVec2 / max(abs(dVec2));
end
dAngle_rad = atan2(norm(cross(dScaledVec1, dScaledVec2)), dot(dScaledVec1, dScaledVec2));
end
