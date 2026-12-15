function bValid = IsFiniteRealScalar(varValue) %#codegen
%% SIGNATURE
% bValid = IsFiniteRealScalar(varValue)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Return true when varValue is one real, finite number of any numeric class. Logical values, text, structs,
% cells and empty arrays return false. The checks short-circuit, so isfinite runs only on a numeric scalar.
% Callers that need class double check isa(varValue, 'double') as well.
% The input stays untyped in the arguments block so that any class can be tested, also in generated code.
% The last check reduces isfinite with all: generated code needs scalar operands for && also when the input has
% a variable size. For a scalar input the result equals isfinite(varValue).
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% varValue   Value of any class and size.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% bValid     True for a real, finite numeric scalar.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Move the finite real scalar check from the backend readers.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    varValue
end
arguments (Output)
    bValid (1,1) logical
end

%% Function code
bValid = isnumeric(varValue) && isreal(varValue) && isscalar(varValue) && all(isfinite(varValue), 'all');
end
