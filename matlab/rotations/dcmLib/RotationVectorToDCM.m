function [dDCM, dLeftJacobian] = RotationVectorToDCM(dRotationVector, dSmallAngleThreshold) %#codegen
%% SIGNATURE
% [dDCM, dLeftJacobian] = RotationVectorToDCM(dRotationVector, dSmallAngleThreshold)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Evaluate R(phi) = Exp(skew(phi)) and optionally its SO(3) left Jacobian.
% The vector axis and norm define the rotation axis and angle. The differential
% satisfies R(phi+dphi) = Exp(skew(J_l(phi)*dphi))*R(phi) to first order.
% Rotation and Jacobian share the Rodrigues coefficients and their small-angle
% series. For passive rotations Exp(-skew(b)), evaluate this function at -b.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dRotationVector       Three-entry rotation vector [rad].
% dSmallAngleThreshold  Constant angle threshold for series evaluation [rad],
%                       default 1e-4. The minimum series range is wider in single precision.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dDCM           Rotation matrix associated with dRotationVector. Invalid sizes or nonfinite
%                angles raise in MATLAB/MEX and return zero outputs in standalone code.
% dLeftJacobian  Additive-vector increment to left local rotation increment.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 14-06-2026    Pietro Califano     Add exact DCM construction from rotation vector.
% 09-09-2026  Pietro Califano, Codex gpt-6    Share coefficients with optional left Jacobian.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Preserve tiny rotations, widen the single-precision series and protect angle squaring.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% skewSymm
% -------------------------------------------------------------------------------------------------------------
arguments (Input)
    dRotationVector       (:,1) {mustBeNumeric}
    dSmallAngleThreshold  (1,1) {mustBeNumeric, mustBeNonnegative, coder.mustBeConst} = 1e-4
end
arguments (Output)
    dDCM          (3,3)
    dLeftJacobian (3,3)
end

%% Function code

% Give every generated return path the same precision as the Rodrigues calculation.
if coder.target('MATLAB')
    dIdentity = eye(3);
else
    dIdentity = eye(3, 'like', real(dRotationVector));
end

% Reject an invalid vector length before reading its components.
if numel(dRotationVector) ~= 3
    dDCM = zeros(3, 'like', dIdentity);
    dLeftJacobian = dDCM;
    if coder.target('MATLAB') || coder.target('MEX')
        error('RotationVectorToDCM:InvalidInput', 'Rotation vector must contain exactly 3 elements.');
    end
    return
end

% Compiler constant
bComputeJacobian = coder.const(nargout > 1);

% Compute rotation angle and vector norm
dRotationVector = dRotationVector(:);
dRotationAngle = norm(dRotationVector);

% The limiting rotation and differential are both identity.
dLeftJacobian = dIdentity;
if dRotationAngle == 0
    dDCM = dIdentity;
    return
end

% Bound the exceptional path by the angle's own floating-point range.
if ~isfinite(dRotationAngle)
    dDCM = zeros(3, 'like', dIdentity);
    dLeftJacobian = dDCM;
    if coder.target('MATLAB') || coder.target('MEX')
        error('RotationVectorToDCM:InvalidAngle', 'Rotation angle must be finite.');
    end
    return
end
dRotationAngleSq = dRotationAngle * dRotationAngle;
if ~isfinite(dRotationAngleSq)
    % Apply Rodrigues and its differential to a unit-axis skew matrix.
    dAxisSkew = skewSymm(dRotationVector / dRotationAngle);
    dAxisSkewSq = dAxisSkew * dAxisSkew;
    dSinAngle = sin(dRotationAngle);
    dOneMinusCos = 1.0 - cos(dRotationAngle);
    dDCM = dIdentity + dSinAngle*dAxisSkew + dOneMinusCos*dAxisSkewSq;
    if bComputeJacobian
        dLeftJacobian = dIdentity + (dOneMinusCos/dRotationAngle)*dAxisSkew + ...
            (1.0 - dSinAngle/dRotationAngle)*dAxisSkewSq;
    end
    return
end

% Retain the Rodrigues operation order within the ordinary range.
dSkewRotationVector = skewSymm(dRotationVector);
dSkewSquared = dSkewRotationVector * dSkewRotationVector;

dSeriesThreshold = max(1e-4, dSmallAngleThreshold);
if isa(dRotationVector, 'single')
    % Keep the series where direct subtraction loses single-precision accuracy.
    dSeriesThreshold = max(dSeriesThreshold, sqrt(sqrt(double(eps('single')))));
end
if dRotationAngle <= eps + dSeriesThreshold
    % Series avoid subtraction of nearly equal trigonometric terms near zero.
    dSinCoefficient = 1.0 - dRotationAngleSq/6.0 + dRotationAngleSq^2/120.0;
    dCosCoefficient = 0.5 - dRotationAngleSq/24.0 + dRotationAngleSq^2/720.0;

    if bComputeJacobian
        dJacCoefficient = 1/6 - dRotationAngleSq/120 + dRotationAngleSq^2/5040;
    end
else
    % Full Rodrigues formula and left Jacobian
    dSinCoefficient = sin(dRotationAngle)/dRotationAngle;
    dCosCoefficient = (1.0-cos(dRotationAngle))/dRotationAngleSq;

    if bComputeJacobian
        dJacCoefficient = (1.0-dSinCoefficient)/dRotationAngleSq;
    end
end

dDCM = dIdentity + dSinCoefficient*dSkewRotationVector + dCosCoefficient*dSkewSquared;

if bComputeJacobian
    dLeftJacobian = dIdentity + dCosCoefficient*dSkewRotationVector + dJacCoefficient*dSkewSquared;
end
end
