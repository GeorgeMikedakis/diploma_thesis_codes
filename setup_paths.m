% SETUP_PATHS  Prepare MATLAB to run the code of this repository.
% Run once per MATLAB session from the repository root.
% It adds code/ and TS-EMO to the path and makes data/ the current folder,
% because all scripts read and write their files in the current folder.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'code'));

% TS-EMO v4 (Bradford et al., 2018) is not redistributed here. Download it from
% https://github.com/Eric-Bradford/TS-EMO and set its folder below. It is needed
% by the TS-EMO drivers and by the comparison scripts (paretofront, hypervolume).
tsemo_dir = fullfile(root, '..', 'TS-EMO');   % <-- edit if TS-EMO is elsewhere
if isfolder(tsemo_dir)
    addpath(genpath(tsemo_dir));
else
    warning('TS-EMO folder not found at %s. Edit tsemo_dir in setup_paths.m.', tsemo_dir);
end

cd(fullfile(root, 'data'));
fprintf('Paths set; current folder is data/. CasADi must also be on the path for DMC.m.\n');
