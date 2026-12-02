function tests = testQuaternionConversions
%% SIGNATURE
% tests = testQuaternionConversions
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check convention, input promotion and validation for quaternion utilities.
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
% DCM2quat, DCM2quatSeq, Quat2DCM, QuatSeq2DCM, qCross.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function testUnsignedCyclicRotation(testCase)
dPermutation = [0, 0, 1; 1, 0, 0; 0, 1, 0];
ui8Pages = uint8(cat(3, dPermutation, eye(3)));
verifyEqual(testCase, DCM2quatSeq(ui8Pages, false), [-.5, 1; .5, 0; .5, 0; .5, 0]);
verifyEqual(testCase, DCM2quatSeq(ui8Pages), [.5, 0; .5, 0; .5, 0; -.5, 1]);
verifyEqual(testCase, DCM2quat(uint8(dPermutation), false), [-.5; .5; .5; .5]);
end

function testQuaternionSequenceExplicitOrders(testCase)
dHalfTurn = diag([-1, -1, 1]);
dExpected = cat(3, eye(3), dHalfTurn);
verifyEqual(testCase, QuatSeq2DCM([1, 0; 0, 0; 0, 0; 0, 1], false), dExpected);
verifyEqual(testCase, QuatSeq2DCM([0, 0; 0, 0; 0, 1; 1, 0], true), dExpected);
verifySize(testCase, QuatSeq2DCM(zeros(4, 0), true), [3, 3, 0]);
[dDCM, bValid] = Quat2DCM([0; 0; 1; 0], true);
verifyEqual(testCase, dDCM, dHalfTurn);
verifyTrue(testCase, bValid);
end

function testInvalidRotationConversionsRaise(testCase)
verifyError(testCase, @() DCM2quat(zeros(3), false), '');
verifyError(testCase, @() Quat2DCM(zeros(4, 1), false), '');
verifyError(testCase, @() QuatSeq2DCM(zeros(4, 1), true), '');
end

function testQuaternionProductsByConvention(testCase)
dIFirst = [0; 1; 0; 0];
dJFirst = [0; 0; 1; 0];
dKFirst = [0; 0; 0; 1];
verifyEqual(testCase, qCross(dIFirst, dJFirst, false), dKFirst);
verifyEqual(testCase, qCross(dJFirst, dIFirst, false), -dKFirst);
verifyEqual(testCase, qCross([1; 0; 0; 0], dJFirst, false), dJFirst);
dILast = [1; 0; 0; 0];
dJLast = [0; 1; 0; 0];
dKLast = [0; 0; 1; 0];
verifyEqual(testCase, qCross(dILast, dJLast, true), -dKLast);
verifyEqual(testCase, qCross(dJLast, dILast, true), dKLast);
verifyEqual(testCase, qCross([0; 0; 0; 1], dJLast, true), dJLast);
verifyEqual(testCase, qCross(int8([1; 0; 0; 0]), int8([1; 0; 0; 0]), false), [1; 0; 0; 0]);
end
