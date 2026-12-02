function tests = testVectorizedRotateVec3
%% SIGNATURE
% tests = testVectorizedRotateVec3
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify index bounds and rotation-page ownership.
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
% VectorizedRotateVec3.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function testFullHistorySubsetSelectsMatchingPages(testCase)
dPages = cat(3, eye(3), [0, -1, 0; 1, 0, 0; 0, 0, 1], diag([-1, -1, 1]));
dVectors = repmat([1; 0; 0], 1, 3);
verifyEqual(testCase, VectorizedRotateVec3(dPages, dVectors, uint32([1, 2])), [1, 0; 0, 1; 0, 0]);
verifyEqual(testCase, VectorizedRotateVec3(dPages, dVectors, uint32([1, 3])), [1, -1; 0, 0; 0, 0]);
[dResult, bInvalid] = VectorizedRotateVec3(dPages, dVectors, uint32(3));
verifyEqual(testCase, dResult, [-1; 0; 0]);
verifyFalse(testCase, bInvalid);
end

function testPreselectedPageOrderAndTiedLayout(testCase)
dPages = cat(3, diag([-1, -1, 1]), eye(3));
dVectors = [1, 2, 3; 0, 0, 0; 0, 0, 0];
verifyEqual(testCase, VectorizedRotateVec3(dPages, dVectors, uint32([3, 1])), [-3, 1; 0, 0; 0, 0]);
verifyEqual(testCase, VectorizedRotateVec3(dPages, dVectors(:, 1:2), uint32([2, 1])), ...
    [-2, 1; 0, 0; 0, 0]);
verifyEqual(testCase, VectorizedRotateVec3(dPages, dVectors(:, 1:2)), [-1, 2; 0, 0; 0, 0]);
end

function testEmptyAndInvalidSelections(testCase)
[dResult, bInvalid] = VectorizedRotateVec3(eye(3), ones(3, 3), zeros(1, 0, 'uint32'));
verifySize(testCase, dResult, [3, 0]);
verifyFalse(testCase, bInvalid);
for ui32Index = uint32([0, 4])
    verifyError(testCase, @() VectorizedRotateVec3(eye(3), ones(3, 3), ui32Index), ...
        'VectorizedRotateVec3:InvalidIndex');
end
verifyError(testCase, @() VectorizedRotateVec3(eye(3), ones(3, 3), uint32([1, 2])), ...
    'VectorizedRotateVec3:InvalidPageCount');
end
