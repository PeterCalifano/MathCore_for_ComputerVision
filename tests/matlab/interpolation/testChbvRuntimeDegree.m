function tests = testChbvRuntimeDegree
%% SIGNATURE
% tests = testChbvRuntimeDegree
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify active Chebyshev degrees within fixed storage, coefficient packing and static MEX execution.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based MATLAB tests.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 09-09-2026  Pietro Califano, Codex gpt-6    Cover runtime degrees and fixed maximum allocation.
% 10-09-2026  Pietro Califano, Codex gpt-6    Check quaternion series at changing runtime degrees.
% 11-09-2026  Pietro Califano, Codex gpt-6    Remove unused runtime sign-switch metadata.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Test wide and narrow domains, evaluator status and native boundaries.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% evalChbvPolyWithCoeffs, EvalRecursiveChbv, MATLAB Coder for the MEX test.
% -------------------------------------------------------------------------------------------------------------
tests = functiontests(localfunctions);
end

function testActiveDegreeBelowCapacity(testCase)
for ui32Degree = uint32([2, 3, 8])
    [dStorage, dActive] = MakeCoefficients_(ui32Degree);
    for dTime = [-2, -.3, 1, 4]
        dScaledTime = (2*dTime-2)/6;
        dBasis = cos((0:double(ui32Degree))'*acos(dScaledTime));
        dExpected = reshape(dActive,double(ui32Degree)+1,3)'*dBasis;
        dActual = evalChbvPolyWithCoeffs(ui32Degree,uint32(3),dTime,dStorage,-2,4, ...
            uint32(numel(dActive)),uint32(8));
        verifyEqual(testCase,dActual,dExpected,'AbsTol',2e-13);
        verifyEqual(testCase,evalChbvPolyWithCoeffs(ui32Degree,uint32(3), ...
            dTime,dActive,-2,4),dExpected,'AbsTol',2e-13);
    end
end
end

function testRejectInvalidCapacity(testCase)
verifyError(testCase,@() evalChbvPolyWithCoeffs(uint32(9),uint32(3),0,zeros(30,1), ...
    -2,4,uint32(30),uint32(8)), 'evalChbvPolyWithCoeffs:DegreeExceedsMaximum');
verifyError(testCase,@() evalChbvPolyWithCoeffs(uint32(3),uint32(3),0,zeros(9,1), ...
    -2,4,uint32(12),uint32(8)), 'evalChbvPolyWithCoeffs:CoefficientCount');
verifyError(testCase,@() EvalRecursiveChbv(uint32(9),0,uint32(8)), ...
    'EvalRecursiveChbv:DegreeExceedsMaximum');
end

function testQuaternionRuntimeDegree(testCase)
% Compare against the explicit cosine basis; unused capacity must not affect the output.
for ui32Degree = uint32(2:8)
    dActive = sin((1:4 * (double(ui32Degree) + 1))');
    dStorage = nan(36, 1);
    dStorage(1:numel(dActive)) = dActive;
    for dTime = [-2, -0.3, 4]
        dBasis = cos((0:double(ui32Degree))' * acos((2 * dTime - 2) / 6));
        dExpected = reshape(dActive, double(ui32Degree) + 1, 4)' * dBasis;
        dActual = evalAttQuatChbvPolyWithCoeffs(ui32Degree, uint32(4), dTime, ...
            dStorage, -2, 4, uint32(8));
        verifyEqual(testCase, dActual, dExpected, 'AbsTol', 2e-13);
    end
end
end

function testQuaternionStaticMex(testCase)
assumeFalse(testCase, isempty(which('codegen')), 'MATLAB Coder is required.');
charBuildDir = tempname;
mkdir(charBuildDir);
addpath(charBuildDir);
testCase.addTeardown(@() CleanupMex_(charBuildDir));
objConfig = coder.config('mex');
objConfig.EnableVariableSizing = false;
objConfig.EnableDynamicMemoryAllocation = false;
cellInputs = {uint32(2), coder.Constant(uint32(4)), 0, zeros(36, 1), ...
    -2, 4, coder.Constant(uint32(8))};
codegen('-config', objConfig, 'evalAttQuatChbvPolyWithCoeffs', '-args', cellInputs, ...
    '-o', fullfile(charBuildDir, 'QuatRuntimeDegree_mex'), '-d', fullfile(charBuildDir, 'build'));

% Reuse one binary with different active degrees and NaNs in the unused tail.
for ui32Degree = uint32(2:8)
    dActive = sin((1:4 * (double(ui32Degree) + 1))');
    dStorage = nan(36, 1);
    dStorage(1:numel(dActive)) = dActive;
    for dTime = [-2, -0.3, 4]
        dBasis = cos((0:double(ui32Degree))' * acos((2 * dTime - 2) / 6));
        dExpected = reshape(dActive, double(ui32Degree) + 1, 4)' * dBasis;
        dActual = QuatRuntimeDegree_mex(ui32Degree, uint32(4), dTime, ...
            dStorage, -2, 4, uint32(8));
        verifyEqual(testCase, dActual, dExpected, 'AbsTol', 2e-13);
    end
end
verifyError(testCase, @() QuatRuntimeDegree_mex(uint32(9), uint32(4), 0, ...
    zeros(36, 1), -2, 4, uint32(8)), ...
    'evalChbvPolyWithCoeffs:DegreeExceedsMaximum');
end

function testStaticMexWithRuntimeDegree(testCase)
assumeFalse(testCase,isempty(which('codegen')),'MATLAB Coder is required.');
charBuildDir = tempname;
mkdir(charBuildDir);
addpath(charBuildDir);
testCase.addTeardown(@() CleanupMex_(charBuildDir));
objConfig = coder.config('mex');
objConfig.EnableVariableSizing = false;
objConfig.EnableDynamicMemoryAllocation = false;
cellInputs = {uint32(2),coder.Constant(uint32(3)),0,zeros(27,1),-2,4, ...
    uint32(9),coder.Constant(uint32(8))};
codegen('-config',objConfig,'evalChbvPolyWithCoeffs','-args',cellInputs, ...
    '-o',fullfile(charBuildDir,'ChbvRuntimeDegree_mex'),'-d',fullfile(charBuildDir,'build'));
for ui32Degree = uint32(2:8)
    [dStorage, dActive] = MakeCoefficients_(ui32Degree);
    for dTime = [-2, -.3, 4]
        dBasis = cos((0:double(ui32Degree))' * acos((dTime - 1) / 3));
        dExpected = reshape(dActive, double(ui32Degree) + 1, 3)' * dBasis;
        dActual = ChbvRuntimeDegree_mex(ui32Degree,uint32(3),dTime,dStorage,-2,4, ...
            uint32(numel(dActive)),uint32(8));
        verifyEqual(testCase,dActual,dExpected,'AbsTol',2e-13);
    end
end
verifyError(testCase,@() ChbvRuntimeDegree_mex(uint32(9),uint32(3),0,zeros(27,1), ...
    -2,4,uint32(30),uint32(8)), 'evalChbvPolyWithCoeffs:DegreeExceedsMaximum');
end

function [dStorage, dActive] = MakeCoefficients_(ui32Degree)
%% SIGNATURE
% [dStorage, dActive] = MakeCoefficients_(ui32Degree)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Generate independent packed coefficient data with unused NaN padding.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% ui32Degree  Active Chebyshev degree.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dStorage    Fixed capacity storage.
% dActive     Packed active series.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Document test fixture setup.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------
arguments (Input)
    ui32Degree (1,1) uint32
end
arguments (Output)
    dStorage (27,1) double
    dActive  (:,1) double
end

%% Function code
dActive = sin((1:3*(double(ui32Degree) + 1))');
dStorage = nan(27, 1);
dStorage(1:numel(dActive)) = dActive;
end

function CleanupMex_(charBuildDir)
%% SIGNATURE
% CleanupMex_(charBuildDir)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Unload generated MEX files and remove their temporary build folder.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% charBuildDir  Build folder owned by the test.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Document test fixture setup.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------
arguments (Input)
    charBuildDir (1,:) char
end

%% Function code
clear ChbvRuntimeDegree_mex
clear QuatRuntimeDegree_mex
rmpath(charBuildDir);
rmdir(charBuildDir, 's');
end

function testLargeFiniteEvaluationDomains(testCase)
dCoeffs = [0; 1; 0];
for dDomain = [realmax/2, -realmax; realmax, realmax]
    dEnd = evalChbvPolyWithCoeffs(uint32(2), uint32(1), dDomain(2), ...
        dCoeffs, dDomain(1), dDomain(2), uint32(3), uint32(2));
    verifyEqual(testCase, dEnd, 1);
end
verifyEqual(testCase, evalChbvPolyWithCoeffs(uint32(2), uint32(1), 0, dCoeffs, -realmax, realmax), 0);
end

function testLargeFiniteEvaluationDomainStatus(testCase)
dCoeffs = [0; 1; 0];
dQuatCoeffs = repmat(dCoeffs, 4, 1);
for dDomain = [realmax/2, -realmax; realmax, realmax]
    [~, bValid] = evalChbvPolyWithCoeffs(uint32(2), uint32(1), dDomain(2), ...
        dCoeffs, dDomain(1), dDomain(2), uint32(3), uint32(2));
    verifyTrue(testCase, bValid);
    [dQuat, bValid] = evalAttQuatChbvPolyWithCoeffs(uint32(2), uint32(4), dDomain(1), ...
        dQuatCoeffs, dDomain(1), dDomain(2), uint32(2));
    verifyEqual(testCase, dQuat, -ones(4, 1));
    verifyTrue(testCase, bValid);
end
end

function testNarrowEvaluationDomain(testCase)
dNodes = 1 + (0:3) * eps(1);
dExpected = [-1, -1/3, 1/3, 1];
for dNode = 1:numel(dNodes)
    dValue = evalChbvPolyWithCoeffs(uint32(2), uint32(1), dNodes(dNode), ...
        [0; 1; 0], dNodes(1), dNodes(end));
    if dNode == 1 || dNode == numel(dNodes)
        verifyEqual(testCase, dValue, dExpected(dNode));
    else
        verifyEqual(testCase, dValue, dExpected(dNode), 'AbsTol', eps);
    end
end
end

function testRejectInvalidDomainAndActiveCount(testCase)
verifyError(testCase, @() evalChbvPolyWithCoeffs(uint32(2), uint32(1), 0, ...
    zeros(6, 1), -1, 1, uint32(4), uint32(5)), 'evalChbvPolyWithCoeffs:CoefficientCount');
verifyError(testCase, @() evalAttQuatChbvPolyWithCoeffs(uint32(2), uint32(4), 0, ...
    zeros(12, 1), -Inf, 1, uint32(2)), 'evalChbvPolyWithCoeffs:InvalidDomain');
end
