function dScaledPoints = ScaleChebyshevDomain(dPoints, dDomainLB, dDomainUB) %#codegen
%% SIGNATURE
% dScaledPoints = ScaleChebyshevDomain(dPoints, dDomainLB, dDomainUB)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Map a finite, strictly ordered interval to [-1, 1] for Chebyshev fitting and evaluation.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dPoints    (:,1) Scalar or column of coordinates.
% dDomainLB  (1,1) Finite lower bound, strictly less than dDomainUB.
% dDomainUB  (1,1) Finite upper bound.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dScaledPoints (:,1) Affine coordinates in [-1, 1] for points within the bounds.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Share cancellation- and overflow-safe scaling between fit and evaluation.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dPoints   (:,1) double
    dDomainLB (1,1) double
    dDomainUB (1,1) double
end
arguments (Output)
    dScaledPoints (:,1) double
end

%% Function code

dDomainWidth = dDomainUB - dDomainLB;
if ~isfinite(dDomainWidth)
    % Halve the bounds and coordinates before subtracting across a wide interval.
    dHalfWidth = dDomainUB/2 - dDomainLB/2;
    dScaledPoints = 2.*((dPoints/2 - dDomainLB/2) ./ dHalfWidth) - 1;
elseif dDomainWidth <= sqrt(eps) * max(abs(dDomainLB), abs(dDomainUB))
    % Subtract the lower bound directly when rounding the bound sum can lose node spacing.
    dScaledPoints = 2.*((dPoints - dDomainLB) ./ dDomainWidth) - 1;
else
    % Keep the original operation order where its result is finite and in range.
    dNumerators = 2.*dPoints - (dDomainLB + dDomainUB);
    dScaledPoints = dNumerators ./ dDomainWidth;
    bOverflow = isinf(dNumerators) | (isnan(dNumerators) & isfinite(dPoints));
    bEscaped = abs(dScaledPoints) > 1 & dPoints >= dDomainLB & dPoints <= dDomainUB;
    bUseDistance = bOverflow | bEscaped;
    if any(bUseDistance)
        % Repair only affected coordinates without variable-size indexing.
        for dIndex = 1:numel(dPoints)
            if bUseDistance(dIndex)
                dScaledPoints(dIndex) = 2*((dPoints(dIndex) - dDomainLB) / dDomainWidth) - 1;
            end
        end
    end
end
end
