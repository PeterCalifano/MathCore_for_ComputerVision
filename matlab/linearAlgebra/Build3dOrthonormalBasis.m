function [dAxisX, dAxisY, dAxisZ, bValid] = Build3dOrthonormalBasis(dVec3, ui8HelperAxis) %#codegen
%% SIGNATURE
% [dAxisX, dAxisY, dAxisZ, bValid] = Build3dOrthonormalBasis(dVec3, ui8HelperAxis)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Construct a right-handed frame with its third axis along the input. If ui8HelperAxis is omitted, use +Z
% as the helper when abs(dAxisZ(3)) < 0.9 and +X otherwise, then normalize dAxisZ cross helper for dAxisX
% and normalize dAxisZ cross dAxisX for dAxisY. If supplied, normalize helper cross dAxisZ for dAxisX and
% use dAxisZ cross dAxisX for dAxisY. For an invalid helper selector or a parallel explicit helper,
% raise an error in MATLAB and MEX or return a zero frame and false in standalone code.
% Return a zero frame and false for a zero or non-finite direction on every target.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dVec3          (3,1) Finite, nonzero direction. Its norm may exceed the floating-point range.
% ui8HelperAxis  (1,1) Optional uint8. Use 0 for the least-aligned coordinate axis (first index on ties),
%                or 1, 2, 3 to select +X, +Y, +Z explicitly.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dAxisX         (3,1) First unit transverse axis.
% dAxisY         (3,1) Second unit transverse axis.
% dAxisZ         (3,1) Input direction normalized to unit length.
% bValid         (1,1) True for a valid frame.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Add helper-axis selection, reject invalid directions and scale exceptional norms.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dVec3         (3,1) double
    ui8HelperAxis (1,1) uint8 = uint8(0)
end
arguments (Output)
    dAxisX (3,1) double
    dAxisY (3,1) double
    dAxisZ (3,1) double
    bValid (1,1) logical
end

% Reject an invalid selector before indexing the helper vector.
bValid = true;
if nargin >= 2 && ui8HelperAxis > 3
    if coder.target('MATLAB') || coder.target('MEX')
        error('Build3dOrthonormalBasis:InvalidHelperAxis', 'Helper axis must be 0, 1, 2, or 3.');
    end
    dAxisX = zeros(3, 1);
    dAxisY = zeros(3, 1);
    dAxisZ = zeros(3, 1);
    bValid = false;
    return
end

% Reject unusable directions before division.
dAxisZ = dVec3;
dAxisZNorm = norm(dAxisZ);
if dAxisZNorm == 0 || (~isfinite(dAxisZNorm) && ~all(isfinite(dVec3)))
    dAxisX = zeros(3, 1);
    dAxisY = zeros(3, 1);
    dAxisZ = zeros(3, 1);
    bValid = false;
    return
end

% Normalize in scaled coordinates when a finite direction has an exceptional norm.
if dAxisZNorm < realmin || ~isfinite(dAxisZNorm)
    dScale = max(max(abs(real(dAxisZ))), max(abs(imag(dAxisZ))));
    dAxisZ = dAxisZ / dScale;
    dAxisZNorm = norm(dAxisZ);
end
dAxisZ = dAxisZ / dAxisZNorm;

% Preserve the original helper, cross-product order, and both normalizations for one-input calls.
if nargin < 2
    if abs(dAxisZ(3)) < 0.9
        dAuxAxis = [0; 0; 1];
    else
        dAuxAxis = [1; 0; 0];
    end

    dAxisX = cross(dAxisZ, dAuxAxis);
    dAxisX = dAxisX ./ norm(dAxisX);
    dAxisY = cross(dAxisZ, dAxisX);
    dAxisY = dAxisY ./ norm(dAxisY);
    return
end

% Select the requested helper or the first minimum of the absolute direction components.
if ui8HelperAxis == 0
    [~, dHelperIndex] = min(abs(dAxisZ));
else
    dHelperIndex = double(ui8HelperAxis);
end
dAuxAxis = zeros(3, 1);
dAuxAxis(dHelperIndex) = 1.0;

% Recover small transverse components from the original direction before they round away.
dAxisX = cross(dAuxAxis, dAxisZ);
dAxisXNorm = norm(dAxisX);
if ui8HelperAxis ~= 0 && dAxisXNorm < realmin
    dAxisX = cross(dAuxAxis, dVec3);
    dAxisXNorm = norm(dAxisX);
    if dAxisXNorm == 0
        if coder.target('MATLAB') || coder.target('MEX')
            error('Build3dOrthonormalBasis:ParallelHelperAxis', ...
                'The explicit helper is parallel to the input direction.');
        end
        dAxisX = zeros(3, 1);
        dAxisY = zeros(3, 1);
        dAxisZ = zeros(3, 1);
        bValid = false;
        return
    end
    if dAxisXNorm < realmin
        dAxisX = dAxisX / max(abs(dAxisX));
        dAxisXNorm = norm(dAxisX);
    end
end

% Complete the right-handed frame in grid order.
dAxisX = dAxisX / dAxisXNorm;
dAxisY = cross(dAxisZ, dAxisX);
end
