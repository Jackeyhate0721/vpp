function summary = run_tests()
% RUN_TESTS  Run the matlab.unittest verification suite for the VPP project.
%
%   summary = run_tests()
%
%   Runs the unit tests in VPPTests.m and prints a pass/fail summary.
%
%   summary is a struct with fields .pass and .fail (integer counts).

    root = fileparts(mfilename('fullpath'));
    addpath(fullfile(root, '..', 'data'));
    addpath(fullfile(root, '..', 'src'));

    fprintf('=============================================================\n');
    fprintf(' VPP Correctness Verification Suite (matlab.unittest)\n');
    fprintf('=============================================================\n\n');

    runner = matlab.unittest.TestRunner.withTextOutput;
    suite = matlab.unittest.TestSuite.fromFile(fullfile(root, 'VPPTests.m'));
    results = runner.run(suite);

    n = numel(results);
    fails = sum([results.Failed]);
    incs = sum([results.Incomplete]);
    n_pass = n - fails - incs;
    n_fail = fails;

    fprintf('\n----------------------------------------\n');
    fprintf('  Results: %d passed, %d failed\n', n_pass, n_fail);
    fprintf('----------------------------------------\n');

    summary.pass = n_pass;
    summary.fail = n_fail;
end
