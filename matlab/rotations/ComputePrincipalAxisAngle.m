function [dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(dDCM) %#codegen
%% SIGNATURE
% [dAxis, dAngleRad, dSinMagnitude] = ComputePrincipalAxisAngle(dDCM)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Recover the principal axis and angle of a proper rotation. For negative trace-derived cosine, recover
% the axis line from the symmetric part and project the skew onto it to resolve the direction near pi.
% Use the first index if the largest diagonal entries tie. Retain the selected column's sign if the
% projected sine is zero. The caller chooses its ambiguity threshold on dSinMagnitude and its small-angle policy.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDCM           (3,3) Proper rotation matrix with the active right-hand rotation convention.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dAxis          (3,1) Unit rotation axis. Return +X when the skew and principal angle are both zero.
% dAngleRad      (1,1) Principal rotation angle in [0, pi] [rad].
% dSinMagnitude  (1,1) Magnitude of the measured sine, using the axis projection for negative cosine.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Extract the principal axis, angle and sine magnitude; scale a subnormal skew part.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dDCM (3,3) double
end
arguments (Output)
    dAxis         (3,1) double
    dAngleRad     (1,1) double
    dSinMagnitude (1,1) double
end

% Recover the sine-scaled skew vector and trace-derived cosine.
dSkew = [dDCM(3, 2) - dDCM(2, 3); dDCM(1, 3) - dDCM(3, 1); dDCM(2, 1) - dDCM(1, 2)];
dCosAngle = 0.5 * (trace(dDCM) - 1);
if dCosAngle < 0
    % Recover the axis line from the symmetric part, which stays well-conditioned near pi.
    dAxisProjector = 0.5 * (dDCM + dDCM') - dCosAngle * eye(3);
    [~, dAxisColumn] = max(diag(dAxisProjector));
    dAxis = dAxisProjector(:, dAxisColumn);
    dAxis = dAxis / norm(dAxis);

    % Resolve the axis sign using only the skew component along the axis line.
    dSignedSin = 0.5 * dot(dAxis, dSkew);
    dAngleRad = atan2(abs(dSignedSin), dCosAngle);
    dSinMagnitude = abs(dSignedSin);
    if dSignedSin ~= 0
        dAxis = sign(dSignedSin) * dAxis;
    end
else
    % Resolve small rotations from the skew even when the trace rounds to the identity value.
    dSkewNorm = norm(dSkew);
    dSinMagnitude = 0.5 * dSkewNorm;
    dAxis = [1; 0; 0];
    if dSkewNorm > 0 && dSkewNorm < realmin
        % Scale the axis calculation and restore the sine magnitude with one final rounding.
        dSkewScale = max(abs(dSkew));
        dScaledSkew = dSkew / dSkewScale;
        dScaledNorm = norm(dScaledSkew);
        dAxis = dScaledSkew / dScaledNorm;
        dSinMagnitude = (0.5 * dScaledNorm) * dSkewScale;
    elseif dSkewNorm > 0
        dAxis = dSkew / dSkewNorm;
    end
    dAngleRad = atan2(dSinMagnitude, dCosAngle);
end
end
