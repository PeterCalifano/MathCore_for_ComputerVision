function dAdjusted = AdjustPValuesHolm(dPValues)
%% SIGNATURE
% dAdjusted = AdjustPValuesHolm(dPValues)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Adjust p-values by the step-down procedure of Holm (1979, Scand. J. Statist.).
% Enforce monotonicity in increasing raw p-value order and cap at one.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dPValues    Vector of real finite raw p-values in [0,1].
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dAdjusted   Adjusted p-values with the shape and order of dPValues.
% Errors      AdjustPValuesHolm:InvalidPValues for invalid input.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Add Holm step-down p-value adjustment.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dPValues
end
arguments (Output)
    dAdjusted double
end

if ~isnumeric(dPValues) || ~isreal(dPValues) || (~isvector(dPValues) && ~isequal(size(dPValues), [0, 0])) || ...
        any(~isfinite(dPValues(:)) | dPValues(:) < 0 | dPValues(:) > 1)
    error('AdjustPValuesHolm:InvalidPValues', 'Supply a vector of real finite p-values in [0,1].');
end

% Sort for the step-down adjustment, then undo the permutation.
[dOrdered, dOrder] = sort(double(dPValues(:)));
dNumTests = numel(dOrdered);
dAdjusted = zeros(size(dPValues));
dAdjusted(dOrder) = min(1, cummax(dOrdered .* (dNumTests:-1:1)'));
end
