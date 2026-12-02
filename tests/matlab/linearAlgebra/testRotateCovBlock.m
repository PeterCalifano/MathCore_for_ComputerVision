function tests = testRotateCovBlock
%% SIGNATURE
% tests = testRotateCovBlock
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify covariance congruence through the public scalar-block entry.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB tests.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Add regression coverage.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% RotateCovBlock.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function testQuarterTurnSwapsPrincipalVariances(testCase)
dActiveZ = [0, -1, 0; 1, 0, 0; 0, 0, 1];
verifyEqual(testCase, RotateCovBlock(dActiveZ, diag([1, 2, 3])), diag([2, 1, 3]));
end
