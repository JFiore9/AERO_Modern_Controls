function runAllControllers()
%RUNALLCONTROLLERS Run every controller script in this folder; each one
%saves its figure to ../results/<script>.svg via saveFigSVG.
%
%   Each script starts with "clear", so it is run inside its own helper
%   function to keep this loop's variables alive.

    here = fileparts(mfilename('fullpath'));
    oldDir = cd(here);
    cleanup = onCleanup(@() cd(oldDir));

    scripts = {'SDR_3DOF', 'PI_SDR_3DOF', 'PI_SDR_3DOF_misModeledMass', ...
               'NZSP_3DOF', 'NZSP_3DOF_misModeledMass', ...
               'PI_NZSP_3DOF', 'PI_NZSP_3DOF_misModeledMass', ...
               'PI_CRW_NZSP_3DOF', 'PI_CRW_NZSP_3DOF_misModeledMass'};

    logFile = fullfile(fileparts(here), 'results', 'runAllControllers_log.txt');
    fid = fopen(logFile, 'w');
    for k = 1:numel(scripts)
        try
            runOne(scripts{k});
            fprintf(fid, 'OK    %s\n', scripts{k});
        catch ME
            fprintf(fid, 'FAIL  %s : %s\n', scripts{k}, ME.message);
            fprintf(2, 'FAIL %s: %s\n', scripts{k}, ME.message);
        end
    end
    fprintf(fid, 'DONE\n');
    fclose(fid);
end

function runOne(name)
    run(name);
end
