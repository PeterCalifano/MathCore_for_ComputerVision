function dUnitVector = NormalizeVector(dVector, dMinNorm, dDefaultVector) %#codegen
%% SIGNATURE
% dUnitVector = NormalizeVector(dVector, dMinNorm, dDefaultVector)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Normalize a 3-vector. With a default, silently normalize the default when an input component is
% non-finite or the input norm is at or below dMinNorm. For an invalid selected default, raise an
% error in MATLAB and MEX or return zero in standalone code.
% Without a default, return zero for zero norm or below dMinNorm and warn in MATLAB.
% Normalize at a nonzero norm equal to dMinNorm.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dVector        (3,1) Vector to normalize.
% dMinNorm       (1,1) Positive norm threshold. Defaults to eps for double precision.
% dDefaultVector (3,1) Optional fallback. When used, it must be finite and nonzero.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dUnitVector    (3,1) Normalized input or default, or zero when no direction can be returned.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Add an optional fallback and guard exceptional scales and native zero norms.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dVector        (3,1) double
    dMinNorm       (1,1) double {mustBePositive} = eps
    dDefaultVector (3,1) double = [1; 0; 0]
end
arguments (Output)
    dUnitVector (3,1) double
end

coder.inline('always');

% Scale the vector and its threshold together if the norm overflows or loses subnormal precision.
dNorm = norm(dVector);
if (dNorm > 0 && dNorm < realmin) || (isinf(dNorm) && all(isfinite(dVector), 'all'))
    [dScaledVector, dScale] = ScaleFiniteVector_(dVector);
    dNorm = norm(dScaledVector);
    dMinNorm = dMinNorm / dScale;
else
    dScaledVector = dVector;
end

% Normalize at a strictly greater norm when the caller provides a fallback.
if nargin >= 3
    if dNorm > dMinNorm && all(isfinite(dVector), 'all')
        dUnitVector = dScaledVector ./ dNorm;
        return
    end

    % Validate the default only when it supplies the output direction.
    dDefaultNorm = norm(dDefaultVector);
    if dDefaultNorm == 0 || ~all(isfinite(dDefaultVector), 'all')
        if coder.target('MATLAB') || coder.target('MEX')
            error('NormalizeVector:InvalidDefaultVector', 'The default vector must be finite and nonzero.');
        end
        dUnitVector = zeros(3, 1);
        return
    end

    % Normalize exceptional defaults before their norm can overflow or round to a subnormal.
    if dDefaultNorm < realmin || isinf(dDefaultNorm)
        dScaledDefault = ScaleFiniteVector_(dDefaultVector);
        dUnitVector = dScaledDefault ./ norm(dScaledDefault);
    else
        dUnitVector = dDefaultVector ./ dDefaultNorm;
    end
    return
end

% Keep the inclusive normalization boundary and warning for calls without a fallback.
if dNorm == 0 || dNorm < dMinNorm
    dUnitVector = zeros(3, 1);
    if coder.target('MATLAB')
        warning('NormalizeVector:ZeroNorm', 'Vector norm is below minimum threshold. Returning zero vector.');
    end
else
    dUnitVector = dScaledVector ./ dNorm;
end
end

function [dScaled, dScale] = ScaleFiniteVector_(dVector)
%% SIGNATURE
% [dScaled, dScale] = ScaleFiniteVector_(dVector)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Scale a finite, nonzero vector without overflowing a complex component's magnitude.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dVector  (3,1) Finite, nonzero vector.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dScaled  (3,1) Vector divided by the scale.
% dScale   (1,1) Largest absolute real or imaginary component.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Scale input and fallback vectors at exceptional norms.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dVector (3,1) double
end
arguments (Output)
    dScaled (3,1) double
    dScale  (1,1) double
end

% Bound each real and imaginary component independently to keep the scale finite.
dScale = max(max(abs(real(dVector))), max(abs(imag(dVector))));
dScaled = dVector ./ dScale;
end
