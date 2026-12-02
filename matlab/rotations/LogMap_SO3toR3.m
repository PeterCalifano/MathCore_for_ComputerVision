function dPhiVec = LogMap_SO3toR3(dRot3) %#codegen
%% SIGNATURE
% dPhiVec = LogMap_SO3toR3(dRot3)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Compute the principal SO(3) logarithm as a rotation vector. Small angles use the skew part directly; rotations near
% pi recover the axis from the symmetric part to avoid division by a vanishing sine.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dRot3       Proper orthogonal 3-by-3 direction cosine matrix.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dPhiVec     Principal rotation vector with norm in [0, pi] [rad].
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 01-05-2026  Pietro Califano     First prototype.
% 13-08-2026  Pietro Califano, Codex gpt-5.6     Stabilize the principal logarithm near pi.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Share signed principal-axis recovery and preserve tiny skew entries.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% ComputePrincipalAxisAngle.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dRot3 (3,3) double {mustBeFinite}
end
arguments (Output)
    dPhiVec (3,1) double
end

%% Function code

% Recover the signed axis, using the first dominant axis at an exact half-turn.
[dAxis, dAngleRad] = ComputePrincipalAxisAngle(dRot3);

if dAngleRad < 1.0e-10
    % Preserve the first-order terms, including representable subnormal entries.
    dPhiVec = 0.5 .* [dRot3(3, 2) - dRot3(2, 3); dRot3(1, 3) - dRot3(3, 1); ...
                      dRot3(2, 1) - dRot3(1, 2)];
else
    dPhiVec = dAngleRad .* dAxis;

    % Correct the last-bit norm overshoot possible when rounding a half-turn.
    if dAngleRad >= pi - 4*eps(pi)
        dPhiNorm = norm(dPhiVec);
        if dPhiNorm > pi
            dPhiVec = ((pi - eps(pi)) / dPhiNorm) .* dPhiVec;
        end
    end
end
end
