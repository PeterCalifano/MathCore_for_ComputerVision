function [dChbvCoeffs, dScaledInterpDomain, dSwitchIntervals, strFitStats, ui32PtrToLastCoeff] = ...
    fitAttQuatChbvPolynmials(ui32PolyDeg, dInterpDomain, dDataMatrix, dDomainLB, dDomainUB, ...
                            bEnableFitCheck, ui32PolyMaxDeg, ui32OutputSize) %#codegen
%% SIGNATURE
% [dChbvCoeffs, dScaledInterpDomain, dSwitchIntervals, strFitStats, ui32PtrToLastCoeff] = ...
%     fitAttQuatChbvPolynmials(ui32PolyDeg, dInterpDomain, dDataMatrix, dDomainLB, dDomainUB, ...
%                             bEnableFitCheck, ui32PolyMaxDeg, ui32OutputSize)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Fit Chebyshev series to sign-continuous quaternion components and keep any spare capacity zero.
% Keep the fit-check flag constant for code generation.
% For fixed coefficient storage, supply a constant active degree, capacity and component count.
% An unchecked fit can take the capacity and component count at runtime with dynamic storage.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% ui32PolyDeg       Active degree, at least two and less than the number of samples.
% dInterpDomain     Column of sample times.
% dDataMatrix       (4,N) Attitude quaternion columns.
% dDomainLB         Finite lower interpolation bound.
% dDomainUB         Finite upper bound, strictly greater than dDomainLB.
% bEnableFitCheck   Check the fit when true (default).
% ui32PolyMaxDeg    Storage capacity degree, defaulting to the active degree.
% ui32OutputSize    Component count (4), defaulting to the number of data rows.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dChbvCoeffs         Packed active component series followed by zero padding.
% dScaledInterpDomain Sample times in the normalized domain.
% dSwitchIntervals    Each row gives the start of a negated run and the next sample after
%                     it, or the last sample if the run reaches the end.
% strFitStats         Validation statistics or an empty struct if checking is disabled.
% ui32PtrToLastCoeff  Number of active coefficients. Invalid dimensions or bounds raise
%                     in MATLAB/MEX. Standalone code returns zero coefficients, zero scaled
%                     times, empty intervals, and zero active count, with failed statistics if enabled.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 08-05-2024        Pietro Califano     fitChbvPolynomials specification for Attitude quaternions, with error checks.
% 01-02-2025        Pietro Califano     Minor changes for better compatibility with fncs of toolbox
% 18-07-2025        Pietro Califano     Fix basis and fitting problem errors
% 11-09-2026  Pietro Califano, Codex gpt-6    Remove unused runtime sign-switch metadata.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Pack active coefficients, retain sign runs and support runtime and fixed storage.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% fixQuatSignDiscontinuity, fitChbvPolynomials, checkFitChbvPoly.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    ui32PolyDeg        (1,1) uint32
    dInterpDomain      (:,1) double
    dDataMatrix        (:,:) double
    dDomainLB          (1,1) double
    dDomainUB          (1,1) double
    bEnableFitCheck    (1,1) logical {coder.mustBeConst} = true
    ui32PolyMaxDeg     (1,1) uint32 = ui32PolyDeg
    ui32OutputSize     (1,1) uint32 = size(dDataMatrix, 1)
end
arguments (Output)
    dChbvCoeffs         (:,1) double
    dScaledInterpDomain (:,1) double
    dSwitchIntervals    (:,2) double
    strFitStats         (1,1) struct
    ui32PtrToLastCoeff  (1,1) uint32
end

%% Function code

% Check the active series and the domain before fitting or indexing into capacity.
dNumSamples = numel(dInterpDomain);
bDimensionsValid = size(dDataMatrix, 1) == 4 && ui32OutputSize == 4 && ...
    size(dDataMatrix, 2) == dNumSamples && ui32PolyDeg >= 2 && ...
    dNumSamples > ui32PolyDeg && ui32PolyDeg <= ui32PolyMaxDeg;
bDomainValid = isfinite(dDomainLB) && isfinite(dDomainUB) && dDomainUB > dDomainLB;
dChbvCoeffs = zeros(ui32OutputSize*(ui32PolyMaxDeg + 1), 1);

if bDimensionsValid && bDomainValid
    % Resolve sample signs and preserve the original interval-end convention.
    [dFitData, bIsSignSwitched, ~, bRunStarts] = ...
        fixQuatSignDiscontinuity(transpose(dDataMatrix));
    dStartIndices = find(bRunStarts);
    dSwitchIntervals = zeros(numel(dStartIndices), 2);
    dSwitchIntervals(:, 1) = dStartIndices;
    for dRun = 1:numel(dStartIndices)
        dEnd = dStartIndices(dRun);
        while dEnd < dNumSamples && bIsSignSwitched(dEnd)
            dEnd = dEnd + 1;
        end
        dSwitchIntervals(dRun, 2) = dEnd;
    end

    % Fit the corrected components and place them in the contiguous active prefix.
    [dActiveCoeffs, dScaledInterpDomain] = fitChbvPolynomials(ui32PolyDeg, ...
        dInterpDomain, dFitData, dDomainLB, dDomainUB, false);
    ui32PtrToLastCoeff = ui32OutputSize*(ui32PolyDeg + 1);
    dChbvCoeffs(1:ui32PtrToLastCoeff) = dActiveCoeffs;
else
    dScaledInterpDomain = zeros(size(dInterpDomain));
    dSwitchIntervals = zeros(0, 2);
    ui32PtrToLastCoeff = uint32(0);
    if coder.target('MATLAB') || coder.target('MEX')
        assert(bDimensionsValid, 'fitAttQuatChbvPolynmials:InvalidDimensions', ...
            'Provide four components, matching sample counts and sufficient degree capacity.');
        assert(bDomainValid, 'fitAttQuatChbvPolynmials:InvalidDomain', ...
            'Interpolation bounds must be finite and strictly ordered.');
    end

    % Propagate a failed fit through the same statistics layout without evaluating it.
    dDomainUB = dDomainLB;
    dFitData = dDataMatrix;
end

if bEnableFitCheck
    strFitStats = checkFitChbvPoly(ui32PolyDeg, dInterpDomain, dChbvCoeffs, ...
        dFitData, dDomainLB, dDomainUB, true, true);
else
    strFitStats = struct();
end
end
