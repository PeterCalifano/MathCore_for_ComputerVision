function tests = testMathCoreHashes
%% SIGNATURE
% tests = testMathCoreHashes
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Check known SHA-256 digests for host byte and file hashing.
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
% DataHash, ComputeFileSha256, MATLAB JVM.
% -------------------------------------------------------------------------------------------------------------

%% Function code
tests = functiontests(localfunctions);
end

function testRawByteKnownAnswers(testCase)
verifyEqual(testCase, DataHash(uint8('abc'), 'SHA-256', 'bin', 'hex'), ...
    'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad');
verifyEqual(testCase, DataHash(zeros(0, 1, 'uint8'), 'SHA-256', 'bin', 'hex'), ...
    'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855');
end

function testFileKnownAnswersAcrossReadChunks(testCase)
charFile = tempname;
ui8Bytes = repmat(uint8(0:255), 1, 8192);
WriteBytes_(charFile, ui8Bytes);
testCase.addTeardown(@delete, charFile);
verifyEqual(testCase, ComputeFileSha256(charFile), ...
    '91d3beb88a9b2f778a6c44a1c53b63d3c79931845a9aef84b3fb414610bd1938');
WriteBytes_(charFile, uint8('abc'));
verifyEqual(testCase, ComputeFileSha256(charFile), ...
    'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad');
end

function WriteBytes_(charFile, ui8Bytes)
%% SIGNATURE
% WriteBytes_(charFile, ui8Bytes)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Write the binary fixture and close the file before hashing.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% charFile  Temporary file path.
% ui8Bytes  Bytes in file order.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 02-12-2026  Pietro Califano, Codex (GPT-6.2)    Write known-answer fixtures.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------
arguments (Input)
    charFile (1,:) char
    ui8Bytes (1,:) uint8
end

%% Function code
dFile = fopen(charFile, 'wb');
assert(dFile >= 0);
objCloseFile = onCleanup(@() fclose(dFile));
assert(fwrite(dFile, ui8Bytes, 'uint8') == numel(ui8Bytes));
end
