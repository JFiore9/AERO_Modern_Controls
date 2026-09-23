function startup_class()
%STARTUP_CLASS Put ElectroTherm and class-project functions on the MATLAB path.
%
% Run once per MATLAB session, or at the top of any class script.
% ElectroTherm is used LIVE from disk — edits there take effect immediately.

    classRoot = fileparts(mfilename("fullpath"));
    etRoot    = fullfile(fileparts(classRoot), "Robot_ElectroTherm");

    if ~isfolder(etRoot)
        error("startup_class:noElectroTherm", ...
              "Robot_ElectroTherm not found at:\n  %s\n" + ...
              "It must be a sibling folder of this repo.", etRoot);
    end

    addpath(etRoot);                                   % getProjectPaths.m
    addpath(genpath(fullfile(etRoot, "functions")));
    addpath(fullfile(etRoot, "runs", "setup"));      % robot import scripts
    addpath(genpath(fullfile(classRoot, "functions")));

    checkShadowing(etRoot, classRoot);

    fprintf("Class project ready.\n  ElectroTherm: %s\n", etRoot);
end

% -------------------------------------------------------------------------
function checkShadowing(etRoot, classRoot)
    et    = listFcns(fullfile(etRoot,    "functions"));
    cls   = listFcns(fullfile(classRoot, "functions"));
    dup   = intersect(et, cls);
    if ~isempty(dup)
        warning("startup_class:shadowing", ...
            "%d function name(s) exist in BOTH repos — MATLAB uses only one:\n  %s", ...
            numel(dup), strjoin(dup, ", "));
    end
end

function names = listFcns(root)
    if ~isfolder(root), names = strings(0); return; end
    f = dir(fullfile(root, "**", "*.m"));
    names = string({f.name});
end