function [strFitStats, dChbvInterpVector] = checkFitChbvPoly(ui32PolyDeg, ...
                                                            dInterpDomain, ...
                                                            dChbvCoeffs, ...
                                                            dDataMatrix, ...
                                                            dDomainLB, ...
                                                            dDomainUB, ...
                                                            bIsAttQuat, ...
                                                            bEnableErrorThrow, ...
                                                            dPercRelErrorTol) %#codegen
%% SIGNATURE
% [strFitStats, dChbvInterpVector] = checkFitChbvPoly(ui32PolyDeg, ...
%                                                     dInterpDomain, ...
%                                                     dChbvCoeffs, ...
%                                                     dDataMatrix, ...
%                                                     dDomainLB, ...
%                                                     dDomainUB, ...
%                                                     bIsAttQuat, ...
%                                                     bEnableErrorThrow, ...
%                                                     dPercRelErrorTol) %#codegen
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check a Chebyshev fit at sampled input nodes and both domain endpoints.
% Compare quaternion series using a sign-invariant dot product.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% ui32PolyDeg         (1, 1) uint32
% dInterpDomain       (:, 1) double
% dChbvCoeffs         (:, 1) double
% dDataMatrix         (:, :) double
% dDomainLB           (1, 1) double
% dDomainUB           (1, 1) double
% bIsAttQuat        (1, 1) logical
% bEnableErrorThrow   (1,1) logical = true
% dPercRelErrorTol    (1,1) double {mustBeNumeric} = 0.1
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strFitStats        Absolute errors and, for vector fits, relative errors.
%                    A zero reference with zero residual has zero relative error.
%                    A zero reference with nonzero residual has infinite relative error.
% dChbvInterpVector  Series evaluated at 5000 sampled points.
% Invalid dimensions, coefficients or bounds raise in MATLAB/MEX and produce infinite errors
% and zero evaluations in standalone code. The comparison mode is constant for code generation.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 08-05-2024    Pietro Califano     Function adapted from testing script.
% 06-08-2025    Pietro Califano     Add error tolerance check and error throwing
% 10-09-2026  Pietro Califano, Codex gpt-6    Separate runtime attitude degree from fixed capacity.
% 11-09-2026  Pietro Califano, Codex gpt-6    Remove unused runtime sign-switch metadata.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Define zero-reference errors and assemble complete statistics.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% evalAttQuatChbvPolyWithCoeffs()
% evalChbvPolyWithCoeffs()
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    ui32PolyDeg         (1,1) uint32
    dInterpDomain       (:,1) double
    dChbvCoeffs         (:,1) double
    dDataMatrix         (:,:) double
    dDomainLB           (1,1) double
    dDomainUB           (1,1) double
    bIsAttQuat          (1,1) logical {coder.mustBeConst}
    bEnableErrorThrow   (1,1) logical = true
    dPercRelErrorTol    (1,1) double {mustBeNumeric} = 0.1
end
arguments (Output)
    strFitStats (1,1) struct
    dChbvInterpVector (:,:) double
end

%% Function code

% Validate the dimensions and coefficient prefix before sampling or evaluating.
dOutputSize = size(dDataMatrix, 1);
dNumSamples = numel(dInterpDomain);
dActiveCount = (double(ui32PolyDeg) + 1)*dOutputSize;
bDimensionsValid = dOutputSize > 0 && (~bIsAttQuat || dOutputSize == 4) && ...
    size(dDataMatrix, 2) == dNumSamples && dNumSamples > 0;
bCoeffsValid = ui32PolyDeg >= 2 && dActiveCount <= numel(dChbvCoeffs);
bBoundsValid = isfinite(dDomainLB) && isfinite(dDomainUB) && dDomainLB < dDomainUB;
bPointsValid = all(dInterpDomain >= dDomainLB & dInterpDomain <= dDomainUB);
bCanEvaluate = bDimensionsValid && bCoeffsValid && bBoundsValid && bPointsValid;
dNumTests = 5000;
dChbvInterpVector = zeros(dOutputSize, dNumTests);

if bCanEvaluate
    % Preserve the sample order, including both end samples and all random draws.
    dTestIndices = sort(randi(dNumSamples, dNumTests - 2, 1), 'ascend');
    dTestTimes = [dInterpDomain(1); dInterpDomain(dTestIndices); dInterpDomain(end)];
    dTestLabels = [dDataMatrix(:, 1), dDataMatrix(:, dTestIndices), dDataMatrix(:, end)];
    dEvalTimes = zeros(dNumTests, 1);
    for dTest = 1:dNumTests
        tic
        if bIsAttQuat
            ui32MaxDegree = coder.const(uint32(floor(numel(dChbvCoeffs) / dOutputSize) - 1));
            dChbvInterpVector(:, dTest) = evalAttQuatChbvPolyWithCoeffs(ui32PolyDeg, ...
                dOutputSize, dTestTimes(dTest), dChbvCoeffs, dDomainLB, dDomainUB, ui32MaxDegree);
        else
            dChbvInterpVector(:, dTest) = evalChbvPolyWithCoeffs(ui32PolyDeg, ...
                dOutputSize, dTestTimes(dTest), dChbvCoeffs, dDomainLB, dDomainUB);
        end
        dEvalTimes(dTest) = toc;
    end
    fprintf("\nAverage interpolant evaluation time: %4.4g [s]\n", mean(dEvalTimes));
else
    % Keep the output schema fixed for standalone calls with unusable input.
    dTestLabels = zeros(dOutputSize, dNumTests);
    if coder.target('MATLAB') || coder.target('MEX')
        assert(bDimensionsValid, 'checkFitChbvPoly:InvalidDimensions', ...
            'Provide matching nonempty time and data samples for the selected comparison.');
        assert(bCoeffsValid, 'checkFitChbvPoly:CoefficientCount', ...
            'Coefficient storage does not contain the requested active series.');
        assert(bBoundsValid, 'checkFitChbvPoly:InvalidDomain', ...
            'Interpolation bounds must be finite and strictly ordered.');
        assert(bPointsValid, 'ERROR: invalid evaluation point. Out of interpolation bound.');
    end
end

if bIsAttQuat
    % Compare attitudes using a sign-invariant dot product.
    if bCanEvaluate
        dAbsErrVec = abs(abs(dot(dChbvInterpVector, dTestLabels, 1)) - 1);
    else
        dAbsErrVec = inf(1, dNumTests);
    end
    strFitStats = struct( ...
        'dAbsErrVec', dAbsErrVec, ...
        'dMaxAbsErr', max(dAbsErrVec, [], 'all'), ...
        'dAvgAbsErr', mean(dAbsErrVec, 2));
    % Name the quaternion statistics type in generated code.
    coder.cstructname(strFitStats, "SChbvQuatFitStats");

    if bCanEvaluate
        fprintf('Max absolute difference of (q1-dot-q2 - 1): %4.4g [-]\n', strFitStats.dMaxAbsErr);
        fprintf('Average absolute difference of (q1-dot-q2 - 1): %4.4g [-]\n', strFitStats.dAvgAbsErr);
        if bEnableErrorThrow
            assert(all([strFitStats.dAvgAbsErr, strFitStats.dMaxAbsErr] < 1E-3), ...
                ['ERROR: fitting validation failed to meet tolerances for attitude quaternion. ' ...
                 'Found distance greater than 1E-3 at sampling nodes.']);
        end
    end
else
    % Use componentwise residuals relative to the reference vector norm at each sample.
    if bCanEvaluate
        dAbsErrVec = abs(dChbvInterpVector - dTestLabels);
        dReferenceNorms = vecnorm(dTestLabels, 2, 1);
        % Keep exact zero fits at zero and other residuals at zero scale infinite.
        bZeroReference = dReferenceNorms == 0;
        dReferenceNorms(bZeroReference) = 1;
        dRelErrVec = dAbsErrVec ./ dReferenceNorms;
        dRelErrVec(dAbsErrVec > 0 & bZeroReference) = Inf;
    else
        dAbsErrVec = inf(dOutputSize, dNumTests);
        dRelErrVec = dAbsErrVec;
    end
    strFitStats = struct( ...
        'dAbsErrVec', dAbsErrVec, ...
        'dRelErrVec', dRelErrVec, ...
        'dMaxAbsErr', max(dAbsErrVec, [], 'all'), ...
        'dAvgAbsErr', mean(dAbsErrVec, 2), ...
        'dMaxRelErr', 100*max(dRelErrVec, [], 'all'), ...
        'dAvgRelErr', 100*mean(dRelErrVec, 2));
    % Name the vector statistics type in generated code.
    coder.cstructname(strFitStats, "SChbvVectorFitStats");

    if bCanEvaluate
        fprintf('Max absolute error: %4.4g [-]\n', strFitStats.dMaxAbsErr);
        fprintf('Average absolute errors (per component): ');
        for dComponent = 1:dOutputSize
            fprintf('%4.4g ', strFitStats.dAvgAbsErr(dComponent));
        end
        fprintf('[-]\n');
        fprintf('\nMax relative error: %4.4g [%%]\n', strFitStats.dMaxRelErr);
        fprintf('Average relative errors (per component): ');
        for dComponent = 1:dOutputSize
            fprintf('%4.4g ', strFitStats.dAvgRelErr(dComponent));
        end
        fprintf('[%%]\n');
        if bEnableErrorThrow
            assert(all([strFitStats.dMaxRelErr, max(strFitStats.dAvgRelErr)] <= dPercRelErrorTol), ...
                ['ERROR: fitting validation failed to meet relative tolerances. ' ...
                 'Found relative error greater than 0.1% at sampling nodes.']);
        end
    end
end
end
