function [dChbvCoeffs, dScaledInterpDomain, strFitStats] = fitChbvPolynomials(ui32PolyDeg, ...
    dInterpDomain, dDataMatrix, dDomainLB, dDomainUB, bEnableFitCheck, bEnableErrorThrow, dPercRelErrorTol) %#codegen
%% SIGNATURE
% [dChbvCoeffs, dScaledInterpDomain, strFitStats] = fitChbvPolynomials(ui32PolyDeg, ...
%     dInterpDomain, dDataMatrix, dDomainLB, dDomainUB, bEnableFitCheck, bEnableErrorThrow, dPercRelErrorTol)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Fit a Chebyshev series for each row of the data matrix by least squares.
% For fixed storage in generated code, supply a constant degree and fit-check flag.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% ui32PolyDeg        Degree, at least 2 and less than the number of samples.
% dInterpDomain      Column of sample times.
% dDataMatrix        Columns of simultaneous vector observations.
% dDomainLB          Finite lower interpolation bound.
% dDomainUB          Finite upper bound, strictly greater than dDomainLB.
% bEnableFitCheck    Check the fit when true (default).
% bEnableErrorThrow  Report a tolerance failure as an error when true (default).
% dPercRelErrorTol   Fit-check relative error tolerance as a percentage (default 0.1).
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dChbvCoeffs         Active coefficients packed consecutively by component.
% dScaledInterpDomain Sample times in the normalized domain.
% strFitStats         Validation statistics or an empty struct if checking is disabled.
%                     Invalid dimensions or bounds raise in MATLAB/MEX. Standalone code
%                     returns zero coefficients and scaled times, with infinite errors if enabled.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 07-04-2024        Pietro Califano     First version. Validated.
% 08-05-2024        Pietro Califano     Updated with error checks.
% 18-07-2025        Pietro Califano     Fix basis and fitting problem errors
% 06-08-2025        Pietro Califano     Update input options to set error tols
% 11-09-2026  Pietro Califano, Codex gpt-6    Remove unused runtime sign-switch metadata.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Stabilize domain scaling and report failed standalone fits in the statistics.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% EvalRecursiveChbv, ScaleChebyshevDomain, checkFitChbvPoly.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    ui32PolyDeg        (1,1) uint32
    dInterpDomain      (:,1) double
    dDataMatrix        (:,:) double
    dDomainLB          (1,1) double
    dDomainUB          (1,1) double
    bEnableFitCheck    (1,1) logical {coder.mustBeConst} = true
    bEnableErrorThrow  (1,1) logical = true
    dPercRelErrorTol   (1,1) double {mustBeNumeric} = 0.1
end
arguments (Output)
    dChbvCoeffs         (:,1) double
    dScaledInterpDomain (:,1) double
    strFitStats         (1,1) struct
end

%% Function code

% Check dimensions and bounds before scaling or constructing the regression matrix.
dNumSamples = numel(dInterpDomain);
dOutputSize = size(dDataMatrix, 1);
bDimensionsValid = size(dDataMatrix, 2) == dNumSamples && ui32PolyDeg >= 2 && ...
    dNumSamples > ui32PolyDeg;
bDomainValid = isfinite(dDomainLB) && isfinite(dDomainUB) && dDomainUB > dDomainLB;
if bDimensionsValid && bDomainValid
    dScaledInterpDomain = ScaleChebyshevDomain(dInterpDomain, dDomainLB, dDomainUB);

    % Build one regressor column per sample and solve the transposed system.
    dRegrMatrix = zeros(ui32PolyDeg + 1, dNumSamples);
    for dSample = 1:dNumSamples
        dRegrMatrix(:, dSample) = EvalRecursiveChbv(ui32PolyDeg, dScaledInterpDomain(dSample));
    end
    dCoeffMatrixT = dRegrMatrix' \ dDataMatrix';
    dChbvCoeffs = reshape(dCoeffMatrixT, dOutputSize*(ui32PolyDeg + 1), 1);
else
    dChbvCoeffs = zeros(dOutputSize*(ui32PolyDeg + 1), 1);
    dScaledInterpDomain = zeros(size(dInterpDomain));
    if coder.target('MATLAB') || coder.target('MEX')
        assert(bDimensionsValid, 'MATLAB:assertion:failed', ...
            'Data and time sample counts must match and exceed the degree, which must be at least two.');
        assert(bDomainValid, 'fitChbvPolynomials:InvalidDomain', ...
            'Interpolation bounds must be finite and strictly ordered.');
    end

    % Invalidate the checker's evaluation domain when there is no fitted series.
    dDomainUB = dDomainLB;
end

% Keep the checked and unchecked statistics layouts separate for code generation.
if bEnableFitCheck
    strFitStats = checkFitChbvPoly(ui32PolyDeg, dInterpDomain, dChbvCoeffs, ...
        dDataMatrix, dDomainLB, dDomainUB, false, bEnableErrorThrow, dPercRelErrorTol);
else
    strFitStats = struct();
end
end
