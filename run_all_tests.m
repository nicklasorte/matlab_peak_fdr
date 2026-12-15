function results = run_all_tests()
%RUN_ALL_TESTS Run the matlab_peak_fdr test suite and error on any failure.
%   results = run_all_tests() runs every test in tests/ and returns the
%   matlab.unittest.TestResult array. It errors (fdr337:testsFailed) when
%   any test fails, so it works as a CI gate:
%       matlab -batch "run_all_tests"

root = fileparts(mfilename("fullpath"));
results = runtests(fullfile(root, "tests"));
disp(table(results));
n_fail = nnz([results.Failed]);
fprintf("%d passed, %d failed, %d incomplete (skipped by assumption).\n", ...
    nnz([results.Passed]), n_fail, nnz([results.Incomplete]));
if n_fail > 0
    error("fdr337:testsFailed", "%d test(s) failed.", n_fail);
end
end
