function dQuatRot = DCM2quatSeq(dDCM, bIS_VSRPplus) %#codegen
%% SIGNATURE
% dQuatRot = DCM2quatSeq(dDCM, bIS_VSRPplus)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Convert proper passive DCM pages to unit quaternions (Markley and Crassidis, section 2.9.3).
% The caller supplies validated DCMs for this batch entry point in all targets.
% Integer pages are converted to double before extracting signed components.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDCM         (3,3,N) Proper DCM pages.
% bIS_VSRPplus (1,1) True for scalar last (VSRP+, default), false for scalar first (SVRP+).
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dQuatRot     (4,N) Unit quaternion columns.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 16-12-2023    Pietro Califano     Coded from reference. Validated against
%                                   MATLAB library.
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Promote integer pages and document the validated-input contract.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

arguments (Input)
    dDCM         (3,3,:) {mustBeNumeric}
    bIS_VSRPplus (1,1) {islogical, isscalar} = true
end
arguments (Output)
    dQuatRot (4,:)
end

%% Function code

% Prevent saturating integer arithmetic from removing signed components.
if isinteger(dDCM)
    dMatrix = double(dDCM);
else
    dMatrix = dDCM;
end

% Quaternion output initialization
dNumQuats = size(dMatrix, 3);
dQuatRot = coder.nullcopy(zeros(4, dNumQuats));

for dPage = 1:dNumQuats
    % Compute trace of DCM
    dTrace = trace(dMatrix(:, :, dPage));

    [~, dDominantIndex] = max([dMatrix(1, 1, dPage), dMatrix(2, 2, dPage), dMatrix(3, 3, dPage), dTrace]);

    % Adjust computation case for numerical accuracy to convert DCM to NON
    % UNITARY QUATERNION
    switch dDominantIndex
        case 4
            % Scalar part is max
            dQuatRot(:, dPage) = [dMatrix(2, 3, dPage) - dMatrix(3, 2, dPage);
                dMatrix(3, 1, dPage) - dMatrix(1, 3, dPage);
                dMatrix(1, 2, dPage) - dMatrix(2, 1, dPage);
                1 + dTrace];
        case 3
            % Third vector component is max
            dQuatRot(:, dPage) = [dMatrix(3, 1, dPage) + dMatrix(1, 3, dPage);
                                  dMatrix(3, 2, dPage) + dMatrix(2, 3, dPage);
                                  1 + 2*dMatrix(3, 3, dPage) - dTrace;
                                  dMatrix(1, 2, dPage) - dMatrix(2, 1, dPage)];
                  
        case 2
            % Second vector component is max
            dQuatRot(:, dPage) = [dMatrix(2, 1, dPage) + dMatrix(1, 2, dPage);
                1 + 2*dMatrix(2, 2, dPage) - dTrace;
                dMatrix(2, 3, dPage) + dMatrix(3, 2, dPage);
                dMatrix(3, 1, dPage) - dMatrix(1, 3, dPage)];

        case 1
            % First vector component is max
            dQuatRot(:, dPage) = [1 + 2*dMatrix(1, 1, dPage) - dTrace;
                dMatrix(1, 2, dPage) + dMatrix(2, 1, dPage);
                dMatrix(1, 3, dPage) + dMatrix(3, 1, dPage);
                dMatrix(2, 3, dPage) - dMatrix(3, 2, dPage)];
    end

end

% Normalize quaternion
dQuatRot = dQuatRot./vecnorm(dQuatRot, 2, 1);

% Move the scalar component to the front for the SVRP+ convention.
if ~bIS_VSRPplus
    dQuatRot = [dQuatRot(4, :);
                dQuatRot(1, :);
                dQuatRot(2, :);
                dQuatRot(3, :)];
end
end
