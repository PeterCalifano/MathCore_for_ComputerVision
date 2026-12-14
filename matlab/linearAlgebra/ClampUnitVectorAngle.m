function [dLimited, dAngleRad] = ClampUnitVectorAngle(dDirection, dReference, dMaxAngleRad) %#codegen
%% SIGNATURE
% [dLimited, dAngleRad] = ClampUnitVectorAngle(dDirection, dReference, dMaxAngleRad)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Limit the angle from the reference by rotating toward the input direction in their common plane.
% Return the input unchanged at or below the cap. When clamping and the original cross product
% has norm at most eps for double precision or the stabilized plane vanishes, return the reference
% with angle zero.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDirection    (3,1) Unit direction before clamping.
% dReference    (3,1) Unit reference direction.
% dMaxAngleRad  (1,1) Finite, nonnegative angle cap [rad]. A cap of pi or greater leaves any direction unchanged.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dLimited     (3,1) Unit direction after clamping.
% dAngleRad    (1,1) Angle between dLimited and dReference [rad].
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Add a frame-independent clamp with a stable unit tangent near the antipode.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dDirection   (3,1) double
    dReference   (3,1) double
    dMaxAngleRad (1,1) double
end
arguments (Output)
    dLimited  (3,1) double
    dAngleRad (1,1) double
end

% Resolve sine from the plane normal, using the small displacement near the antipode.
dPlaneNormal = cross(dReference, dDirection);
dSinAngle = norm(dPlaneNormal);
bPlaneResolved = dSinAngle > eps('double');
dCosAngle = dot(dDirection, dReference);
bNearAntipode = dCosAngle < 0 && dSinAngle <= sqrt(eps('double'));
if bNearAntipode
    dPlaneNormal = cross(dReference, dDirection + dReference);
    dSinAngle = norm(dPlaneNormal);
end
dAngleRad = atan2(dSinAngle, dCosAngle);
if dAngleRad > dMaxAngleRad
    if bPlaneResolved && dSinAngle > 0
        % Rotate the reference through the cap in the resolved plane.
        dTangent = cross(dPlaneNormal / dSinAngle, dReference);
        if bNearAntipode
            dTangent = dTangent / norm(dTangent);
        end
        dLimited = cos(dMaxAngleRad) * dReference + sin(dMaxAngleRad) * dTangent;
        dAngleRad = dMaxAngleRad;
    else
        % Return the reference when the rotation plane cannot be resolved.
        dLimited = dReference;
        dAngleRad = 0.0;
    end
else
    dLimited = dDirection;
end
end
