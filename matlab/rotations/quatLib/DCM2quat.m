function dQuatRot = DCM2quat(dDCM, bIS_VSRPplus) %#codegen
%% SIGNATURE
% dQuatRot = DCM2quat(dDCM, bIS_VSRPplus)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Convert a proper passive direction cosine matrix to a unit quaternion.
% Use the largest component for numerical stability (Markley and Crassidis, section 2.9.3).
% Validate the matrix before extracting its quaternion.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDCM         (3,3) Proper DCM, converted to double.
% bIS_VSRPplus (1,1) True for scalar last (VSRP+), false for scalar first (SVRP+, default).
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dQuatRot     (4,1) Unit quaternion. Invalid matrices raise in MATLAB and MEX.
%              Standalone code returns the zero quaternion when validation fails.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 16-12-2023    Pietro Califano     Coded from reference. Validated against
%                                   MATLAB functions.
% 27-04-2024    Pietro Califano     Modified convention of quaternion.
% 25-09-2025    Pietro Califano     Minor revision (update validations of args)
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Consume the DCM predicate before extracting a quaternion.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% ValidateDCM.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dDCM         (3,3) double
    bIS_VSRPplus (1,1) logical = false
end
arguments (Output)
    dQuatRot (4,1) double
end

%% Function code

% Stop invalid matrices before they reach the extraction and normalization.
if ~ValidateDCM(dDCM)
    dQuatRot = zeros(4, 1);
    return
end

% Select the most reliable component after allocating the output.
dQuatRot = coder.nullcopy(zeros(4, 1));
dTrace = trace(dDCM);

[~, dDominantIndex] = max([dDCM(1, 1), dDCM(2, 2), dDCM(3, 3), dTrace]);

% Adjust computation case for numerical accuracy to convert DCM to NON
% UNITARY QUATERNION
switch dDominantIndex
    case 4
        % Scalar part is max
        dQuatRot = [dDCM(2, 3) - dDCM(3, 2);
            dDCM(3, 1) - dDCM(1, 3);
            dDCM(1, 2) - dDCM(2, 1);
            1 + dTrace];
    case 3
        % Third vector component is max
        dQuatRot = [dDCM(3, 1) + dDCM(1, 3);
            dDCM(3, 2) + dDCM(2, 3);
            1 + 2*dDCM(3, 3) - dTrace;
            dDCM(1, 2) - dDCM(2, 1)];

    case 2
        % Second vector component is max
        dQuatRot = [dDCM(2, 1) + dDCM(1, 2);
            1 + 2*dDCM(2, 2) - dTrace;
            dDCM(2, 3) + dDCM(3, 2);
            dDCM(3, 1) - dDCM(1, 3)];

    case 1
        % First vector component is max
        dQuatRot = [1 + 2*dDCM(1, 1) - dTrace;
            dDCM(1, 2) + dDCM(2, 1);
            dDCM(1, 3) + dDCM(3, 1);
            dDCM(2, 3) - dDCM(3, 2)];
end

% Normalize quaternion
dQuatRot = dQuatRot./norm(dQuatRot);

% Move the scalar component to the front for the SVRP+ convention.
if ~bIS_VSRPplus
    dQuatRot = [dQuatRot(4); dQuatRot(1:3)];
end

if coder.target('MATLAB') || coder.target('MEX')
    assert(all(abs(dQuatRot) <= 1.0 + eps, 'all'), ...
        'ERROR: invalid quaternion array. Must have a unitary norm!')
end
end
