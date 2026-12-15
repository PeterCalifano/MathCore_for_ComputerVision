function [dSlope, dIntercept] = EstimateTheilSenLine(dPredictor, dResponse)
%% SIGNATURE
% [dSlope, dIntercept] = EstimateTheilSenLine(dPredictor, dResponse)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Estimate the median pairwise slope of Theil (1950, Indag. Math.) and Sen (1968,
% J. Am. Stat. Assoc.), omitting pairs with identical predictors. Estimate the joint
% intercept as the median response after subtracting the fitted slope term.
% If a pairwise difference overflows, both pairs are halved before the ratio. Halving is exact
% except for subnormal values.
% Memory: the slope buffer holds one double per pair of distinct predictors, at most N*(N-1)/2,
% and the median sorts a copy. Ties reduce the count, since pairs inside a tie run are skipped
% before allocation. All-distinct samples need about 8*N^2 bytes in total: 0.8 GB at N = 10^4 and
% 20 GB at N = 5*10^4. Keep distinct samples below about 2*10^4 points on a typical workstation.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dPredictor, dResponse   Equal-length vectors of real finite paired observations. The 0-by-0 empty
%                         array counts as a vector. Other matrices, including 0-by-K, are invalid.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dSlope, dIntercept   Coefficients of response = intercept + slope*predictor.
% Errors              With prefix EstimateTheilSenLine: InvalidData or ConstantPredictor
%                     (fewer than two distinct predictor values, including empty and singleton input).
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 03-12-2026  Pietro Califano, Codex (GPT-6.2)  Add the Theil–Sen slope and joint intercept.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Count distinct-predictor pairs before allocation.
% 14-12-2026  Pietro Califano, Claude (Opus 5.5)  Rescale overflowing differences and reject non-vector input.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------

%% Function code
arguments (Input)
    dPredictor
    dResponse
end
arguments (Output)
    dSlope (1,1) double
    dIntercept (1,1) double
end

% Accept vectors and the 0-by-0 empty array only.
bPredictorShapeValid = isvector(dPredictor) || isequal(size(dPredictor), [0, 0]);
bResponseShapeValid = isvector(dResponse) || isequal(size(dResponse), [0, 0]);
if ~isnumeric(dPredictor) || ~isnumeric(dResponse) || ~isreal(dPredictor) || ~isreal(dResponse) || ...
        ~bPredictorShapeValid || ~bResponseShapeValid || numel(dPredictor) ~= numel(dResponse) || ...
        any(~isfinite(dPredictor(:))) || any(~isfinite(dResponse(:)))
    error('EstimateTheilSenLine:InvalidData', 'Supply equally sized vectors of real finite observations.');
end

% Sort by predictor so tied predictors form contiguous runs.
[dPredictor, dOrder] = sort(double(dPredictor(:)));
dResponse = double(dResponse(:));
dResponse = dResponse(dOrder);
dCount = numel(dPredictor);
if dCount < 2 || dPredictor(1) == dPredictor(end)
    error('EstimateTheilSenLine:ConstantPredictor', 'At least two distinct predictor values are required.');
end

% Record the last index of each point's tie run. Only later runs pair with the point.
dRunEnd = zeros(dCount, 1);
dRunEnd(dCount) = dCount;
for dIndex = (dCount - 1):-1:1
    if dPredictor(dIndex) == dPredictor(dIndex + 1)
        dRunEnd(dIndex) = dRunEnd(dIndex + 1);
    else
        dRunEnd(dIndex) = dIndex;
    end
end

% Allocate only the pairs with distinct predictors.
dNumSlopes = sum(dCount - dRunEnd);
dSlopes = zeros(dNumSlopes, 1);
dNumFilled = 0;
for dFirst = 1:dCount
    if dRunEnd(dFirst) == dCount
        break;
    end
    dLater = ((dRunEnd(dFirst) + 1):dCount)';
    dResponseChange = dResponse(dLater) - dResponse(dFirst);
    dPredictorChange = dPredictor(dLater) - dPredictor(dFirst);

    % Differences of finite values overflow only near realmax. Halving both pairs keeps the ratio.
    bOverflow = ~isfinite(dResponseChange) | ~isfinite(dPredictorChange);
    if any(bOverflow)
        dResponseChange(bOverflow) = 0.5 * dResponse(dLater(bOverflow)) - 0.5 * dResponse(dFirst);
        dPredictorChange(bOverflow) = 0.5 * dPredictor(dLater(bOverflow)) - 0.5 * dPredictor(dFirst);
    end
    dSlopes(dNumFilled + (1:numel(dLater))) = dResponseChange ./ dPredictorChange;
    dNumFilled = dNumFilled + numel(dLater);
end

% Take the median slope, then the median intercept for that slope.
dSlope = median(dSlopes);
dIntercept = median(dResponse - dSlope * dPredictor);
end
