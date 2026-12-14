function root = exampleRoot()
%EXAMPLEROOT Osprey root folder that contains this test folder.
%   ROOT = EXAMPLEROOT returns the repository root (three levels above
%   ci/tests/examples). Used instead of which('OspreyJob') so that the tests
%   always run against the checkout they live in, even if other Osprey
%   checkouts/worktrees are on the MATLAB path.
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
end
