function [bValidity] = ValidateDCM(dDCM, dTol, bAssertOnInvalid, bUseFrobeniusTest)%#codegen
%% SIGNATURE
% [bValidity] = ValidateDCM(dDCM, dTol, bAssertOnInvalid, bUseFrobeniusTest)%#codegen
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check whether dDCM is a valid direction cosine matrix. A valid DCM is a real-valued and finite 3x3 matrix,
% each column has unit norm within dTol (abs(dot(Ci, Ci) - 1) <= dTol), the columns are pairwise orthogonal
% within dTol (abs(dot(Ci, Cj)) <= dTol for i < j), and they are right-handed within dTol
% (norm(cross(C1, C2) - C3) <= dTol).
% With bUseFrobeniusTest, use strict bounds on the full Gram matrix error and
% the determinant error in place of the individual column tests.
% The function has two branches, selected by bAssertOnInvalid:
% - true (default), assert branch: in MATLAB and MEX, assert on the first failed condition, in the order
%   3x3 size, real-valued, finite, unit norm, pairwise orthogonal, right-handed. Generated code does not
%   assert and only returns bValidity.
% - false, output branch: return bValidity and never assert or error on an invalid numeric input of any size,
%   in MATLAB, MEX or generated code. Use it to test a matrix as a predicate.
% Integer inputs are promoted to double. Both logical flags must be constant for code generation.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDCM              {mustBeNumeric}, matrix to check; any size other than 3x3 is invalid
% dTol              (1,1) {mustBePositive} = eps('single'), tolerance of the unit-norm, orthogonality and
%                   cross-product checks
% bAssertOnInvalid  (1,1) logical {coder.mustBeConst} = true, compile-time flag: true asserts on an invalid
%                   matrix in MATLAB and MEX, false only returns bValidity
% bUseFrobeniusTest  Require norm(C'*C-I, 'fro') < dTol and abs(det(C)-1) < dTol when true.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% bValidity (1,1) logical, true if dDCM is real-valued, finite, has unit-norm and pairwise orthogonal columns
%           and is right-handed under the selected test. MATLAB and MEX assert on failure instead of returning
%           false.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 08-06-2026    Pietro Califano     First implementation
% 08-11-2026    Pietro Califano, Claude Opus 5.5    Add assert and output branches (compile-time flag) and a
%                                                   real-valued check: complex input such as diag([1i, -1i, 1])
%                                                   is now invalid.
% 08-11-2026    Pietro Califano, Claude Opus 5.5    Check pairwise column orthogonality: the cross product
%                                                   alone accepts a column 1-2 angle error up to sqrt(2*dTol).
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Promote integer inputs and short-circuit in diagnostic order.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Treat a non-3x3 input as invalid: the output branch returns
%                                                 false instead of raising a size validation error.
% 15-12-2026  Pietro Califano, Codex (GPT-6.3 Astra)  Support strict matrix and determinant bounds.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% [-]
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dDCM              {mustBeNumeric}
    dTol              (1,1) {mustBePositive} = eps('single')
    bAssertOnInvalid  (1,1) logical {coder.mustBeConst} = true
    bUseFrobeniusTest (1,1) logical {coder.mustBeConst} = false
end
arguments (Output)
    bValidity (1,1) logical
end

%% Function code

bAssertInHost = bAssertOnInvalid && (coder.target('MATLAB') || coder.target('MEX'));
bValidity = false;

% Reject an input that is not 3x3 before reading its columns.
if ~isequal(size(dDCM), [3, 3])
    if bAssertInHost
        % Defer rejection of a fixed-size MEX specialization to the call.
        assert(coder.ignoreConst(false), 'ERROR: invalid DCM. Must be 3x3.');
    end
    return
end

% Reject non-real or nonfinite inputs before constructing column products.
if ~isreal(dDCM)
    if bAssertInHost
        % Defer rejection of a complex MEX specialization to the call.
        assert(coder.ignoreConst(false), 'ERROR: invalid DCM. Must be real-valued.');
    end
    return
end
if ~all(isfinite(dDCM), 'all')
    if bAssertInHost
        assert(false, 'ERROR: invalid DCM. Contains NaN or Inf.');
    end
    return
end

% Promote integers before dot and cross while retaining floating-point precision. Constant indices give
% generated code a fixed 3x3 matrix for a variable-size input.
if isinteger(dDCM)
    dMatrix = double(dDCM(1:3, 1:3));
else
    dMatrix = dDCM(1:3, 1:3);
end

% Bound the aggregate orthogonality error for callers with a matrix tolerance.
if bUseFrobeniusTest
    bValidity = norm(dMatrix' * dMatrix - eye(3), 'fro') < dTol && abs(det(dMatrix) - 1) < dTol;
    if bAssertInHost && ~bValidity
        assert(false, 'ERROR: invalid DCM. Gram matrix or determinant error exceeds the bound.');
    end
    return
end

% Test the columns separately for the original validation policy.
dCol1 = dMatrix(:, 1);
dCol2 = dMatrix(:, 2);
dCol3 = dMatrix(:, 3);

% Apply each inclusive test before proceeding to the next diagnostic.
if ~(abs(dot(dCol1, dCol1) - 1.0) <= dTol && ...
     abs(dot(dCol2, dCol2) - 1.0) <= dTol && ...
     abs(dot(dCol3, dCol3) - 1.0) <= dTol)
    if bAssertInHost
        assert(false, 'ERROR: invalid DCM. Columns must have unit norm.');
    end
    return
end
if ~(abs(dot(dCol1, dCol2)) <= dTol && abs(dot(dCol1, dCol3)) <= dTol && ...
     abs(dot(dCol2, dCol3)) <= dTol)
    if bAssertInHost
        assert(false, 'ERROR: invalid DCM. Columns must be pairwise orthogonal.');
    end
    return
end
bValidity = norm(cross(dCol1, dCol2) - dCol3) <= dTol;
if bAssertInHost && ~bValidity
    assert(false, 'ERROR: invalid DCM. Columns must be orthonormal and right-handed.');
end
end
