function [dChbvInterpVector, bValidity] = evalChbvPolyWithCoeffs(ui32PolyDeg, ui32OutputSize, ...
    dEvalPoint, dChbvCoeffs, dDomainLB, dDomainUB, ui32PtrToLastCoeff, ui32PolyMaxDeg) %#codegen
%% SIGNATURE
% [dChbvInterpVector, bValidity] = evalChbvPolyWithCoeffs(ui32PolyDeg, ui32OutputSize, ...
%     dEvalPoint, dChbvCoeffs, dDomainLB, dDomainUB, ui32PtrToLastCoeff, ui32PolyMaxDeg)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Evaluate a vector Chebyshev series with a runtime degree and a fixed maximum workspace.
% Pack active coefficients by component: all degree + 1 coefficients of component 1, then component 2,
% and so on. Ignore storage after the active prefix. For static codegen, output size and maximum
% degree must be constant; active degree, coefficients, time and domain bounds may change at runtime.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% ui32PolyDeg           Active degree, at least 2 and no greater than ui32PolyMaxDeg.
% ui32OutputSize        Number of vector components.
% dEvalPoint            Evaluation time in [dDomainLB, dDomainUB].
% dChbvCoeffs           Packed active coefficients, optionally followed by unused storage.
% dDomainLB             Lower bound of the interpolation interval.
% dDomainUB             Upper bound, strictly greater than dDomainLB.
% ui32PtrToLastCoeff    Active coefficient count; defaults to (degree + 1)*output size.
% ui32PolyMaxDeg        Workspace degree bound; defaults to the active degree.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dChbvInterpVector     Interpolated vector, with ui32OutputSize components.
% bValidity         True when degree, active storage and evaluation domain are valid.
%                   Invalid calls raise in MATLAB/MEX; standalone code returns zeros and false.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 07-04-2024    Pietro Califano     First version, verified in unit test.
% 01-02-2025    Pietro Califano     Upgrade of functions for codegen with static-sized arrays.
% 18-07-2025    Pietro Califano     Fix basis and fitting problem errors.
% 09-09-2026    Pietro Califano, Codex gpt-6    Evaluate active degrees within fixed capacity.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Validate inputs on every target and scale narrow and extreme domains safely.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% EvalRecursiveChbv, ScaleChebyshevDomain.
% -------------------------------------------------------------------------------------------------------------
arguments (Input)
    ui32PolyDeg         (1,1) uint32
    ui32OutputSize      (1,1) uint32
    dEvalPoint          (1,1) double
    dChbvCoeffs         (:,1) double
    dDomainLB           (1,1) double
    dDomainUB           (1,1) double
    ui32PtrToLastCoeff  (1,1) uint32 = ui32OutputSize * (ui32PolyDeg + 1)
    ui32PolyMaxDeg      (1,1) uint32 {coder.mustBeConst} = ui32PolyDeg
end
arguments (Output)
    dChbvInterpVector (:,1) double
    bValidity         (1,1) logical
end

%% Function code

% Reject dimensions and interval errors before forming any basis or coefficient index.
bDegreeInCapacity = ui32PolyDeg <= ui32PolyMaxDeg;
ui64ExpectedCount = (uint64(ui32PolyDeg) + 1) * uint64(ui32OutputSize);
bCountValid = ui32PtrToLastCoeff == ui64ExpectedCount && ...
    ui64ExpectedCount <= uint64(numel(dChbvCoeffs));
bDomainValid = isfinite(dDomainLB) && isfinite(dDomainUB) && dDomainUB > dDomainLB;
bPointValid = dEvalPoint >= dDomainLB && dEvalPoint <= dDomainUB;
bValidity = bDegreeInCapacity && bCountValid && bDomainValid && bPointValid && ui32PolyDeg >= 2;

if ~bValidity
    dChbvInterpVector = zeros(ui32OutputSize, 1);
    if coder.target('MATLAB') || coder.target('MEX')
        assert(bDegreeInCapacity, 'evalChbvPolyWithCoeffs:DegreeExceedsMaximum', ...
            'Active polynomial degree exceeds the configured maximum.');
        assert(bCountValid, 'evalChbvPolyWithCoeffs:CoefficientCount', ...
            'Coefficient storage does not contain the requested active series.');
        assert(bDomainValid, 'evalChbvPolyWithCoeffs:InvalidDomain', ...
            'Interpolation bounds must be finite and strictly ordered.');
        assert(bPointValid, 'ERROR: invalid evaluation point. Out of interpolation bound.');
        assert(ui32PolyDeg >= 2, 'Error: selected degree is too low!')
    end
    return
end

% An empty series has no components that need a basis.
if ui32OutputSize == 0
    dChbvInterpVector = zeros(0, 1);
    return
end

% Evaluate the basis and reduce each component in the original coefficient order.
dScaledPoint = ScaleChebyshevDomain(dEvalPoint, dDomainLB, dDomainUB);
dChbvPolynomial = EvalRecursiveChbv(ui32PolyDeg, dScaledPoint, ui32PolyMaxDeg);
dChbvInterpVector = coder.nullcopy(zeros(ui32OutputSize, 1));
for ui32Component = uint32(1):ui32OutputSize
    ui32CoeffOffset = (ui32Component - 1)*(ui32PolyDeg + 1);
    dComponentValue = 0.0;
    for ui32Term = uint32(1):ui32PolyDeg + 1
        dComponentValue = dComponentValue + ...
            dChbvCoeffs(ui32CoeffOffset + ui32Term)*dChbvPolynomial(ui32Term);
    end
    dChbvInterpVector(ui32Component) = dComponentValue;
end
end
