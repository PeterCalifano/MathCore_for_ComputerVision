function [dRotatedArrayVec3, bSizeErrorFlag] = VectorizedRotateVec3(dArrayDCM, dArrayVec3ToRot, ui32ValidColsIdx) %#codegen
%% SIGNATURE
% [dRotatedArrayVec3, bSizeErrorFlag] = VectorizedRotateVec3(dArrayDCM, dArrayVec3ToRot, ui32ValidColsIdx)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Rotate selected vector columns in the requested order, allowing repeated indices.
% When there is one page per selected column, use the pages in their supplied order.
% Otherwise require a full history and select each page with its vector column index.
% An empty selection succeeds with a 3-by-0 result.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dArrayDCM        (3,3,N) Rotation pages, full history or preselected.
% dArrayVec3ToRot  (3,M) Vector columns.
% ui32ValidColsIdx (1,K) One-based column indices. Defaults to all columns.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dRotatedArrayVec3 (3,K) Rotated columns. Invalid inputs return zeros in standalone code.
% bSizeErrorFlag    (1,1) True for invalid indices or page count in standalone code.
%                  MATLAB and MEX report these errors with an assertion.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 17-08-2025    Pietro Califano     First implementation
% 04-10-2025    Pietro Califano     Fix implementation bug related to index using valid indices and assert;
%                                   extend implementation to handle different use cases (inputs)
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Validate indices and rotate matching pages with a direct generated loop.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% pagemtimes.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dArrayDCM        (3,3,:) double
    dArrayVec3ToRot  (3,:) double
    ui32ValidColsIdx (1,:) uint32 = uint32(1:size(dArrayVec3ToRot, 2))
end
arguments (Output)
    dRotatedArrayVec3 (3,:) double
    bSizeErrorFlag    (1,1) logical
end

%% Function code

dNumSelected = numel(ui32ValidColsIdx);
dNumVectors = size(dArrayVec3ToRot, 2);
dNumPages = size(dArrayDCM, 3);
bUseSelectedPages = dNumPages == dNumSelected;
bSizeErrorFlag = false;

% Return the empty selection before inspecting page counts or gathering.
if dNumSelected == 0
    dRotatedArrayVec3 = zeros(3, 0);
    return
end

% Validate both storage layouts before any indexed access.
bInvalidIndex = any(ui32ValidColsIdx < 1 | ui32ValidColsIdx > dNumVectors);
bInvalidLayout = ~bUseSelectedPages && dNumPages ~= dNumVectors;
if bInvalidIndex || bInvalidLayout
    bSizeErrorFlag = true;
    dRotatedArrayVec3 = zeros(3, dNumSelected);
    if coder.target('MATLAB') || coder.target('MEX')
        assert(~bInvalidIndex, 'VectorizedRotateVec3:InvalidIndex', ...
            'Vector column indices must be between 1 and the number of columns.');
        assert(~bInvalidLayout, 'VectorizedRotateVec3:InvalidPageCount', ...
            'Supply one rotation page per selection or per input vector.');
    end
    return
end

if coder.target('MATLAB')
    % Use page multiplication for MATLAB after selecting the matching pages.
    dSelectedVectors = reshape(dArrayVec3ToRot(:, ui32ValidColsIdx), 3, 1, dNumSelected);
    if bUseSelectedPages
        dRotatedPages = pagemtimes(dArrayDCM, dSelectedVectors);
    else
        dRotatedPages = pagemtimes(dArrayDCM(:, :, ui32ValidColsIdx), dSelectedVectors);
    end
    dRotatedArrayVec3 = reshape(dRotatedPages, 3, dNumSelected);
else
    % Multiply directly in generated code to avoid temporary rotation and vector histories.
    dRotatedArrayVec3 = coder.nullcopy(zeros(3, dNumSelected));
    for dColumn = 1:dNumSelected
        dVectorIdx = double(ui32ValidColsIdx(dColumn));
        dPageIdx = dVectorIdx;
        if bUseSelectedPages
            dPageIdx = dColumn;
        end
        dRotatedArrayVec3(:, dColumn) = dArrayDCM(:, :, dPageIdx) * dArrayVec3ToRot(:, dVectorIdx);
    end
end
end
