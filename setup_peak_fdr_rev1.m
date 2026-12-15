function root = setup_peak_fdr_rev1()
%SETUP_PEAK_FDR_REV1 Add the matlab_peak_fdr library to the MATLAB path.
%   root = setup_peak_fdr_rev1() adds src/ to the MATLAB path and returns
%   the repository root. Call it once per MATLAB session before calling
%   fdr_ifire_rev1. It is safe to call more than once.
%
%   From another repository that pins this one as a submodule in
%   external/matlab_peak_fdr:
%       run(fullfile(repo_root, "external", "matlab_peak_fdr", "setup_peak_fdr_rev1.m"))

root = fileparts(mfilename("fullpath"));
addpath(fullfile(root, "src"));
end
