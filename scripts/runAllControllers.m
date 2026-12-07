function runAllControllers(tag)
%RUNALLCONTROLLERS Run every controller in "Joint Space Controllers" and
%"Task Space Controllers". Each one saves its own figure (results/joint_space
%or results/task_space). This includes the sinusoid-tracking versions
%(joint_sinusoid_*.m, task_sinusoid_*.m, nominal and mismodeled), which match
%the same joint_*.m / task_*.m patterns. A pass/fail log, including any closed-loop
%instability flagged by printModes, goes to results/runAllControllers_log.txt.
%
%   runAllControllers              runs everything
%   runAllControllers('sinusoid_') runs only joint_sinusoid_*.m and task_sinusoid_*.m
%   (any TAG works: files matching joint_<TAG>*.m and task_<TAG>*.m)
%
%   Each script starts with "clear", so it is run inside its own helper
%   function to keep this loop's variables alive.

    if nargin < 1, tag = ''; end
    repo    = fileparts(fileparts(mfilename('fullpath')));      % scripts -> repo
    folders = {'Joint Space Controllers', ['joint_' tag '*.m'];
               'Task Space Controllers',  ['task_'  tag '*.m']};

    logFile = fullfile(repo, 'results', 'runAllControllers_log.txt');
    fid = fopen(logFile, 'w');
    for f = 1:size(folders, 1)
        files = dir(fullfile(repo, folders{f,1}, folders{f,2}));
        for k = 1:numel(files)
            name = files(k).name;
            lastwarn('');
            try
                runOne(fullfile(files(k).folder, name));
                [~, wid] = lastwarn;
                if strcmp(wid, 'printModes:unstable')
                    status = 'UNSTABLE';
                else
                    status = 'OK';
                end
                fprintf(fid, '%-9s %s\n', status, name);
            catch ME
                fprintf(fid, 'FAIL      %s : %s\n', name, ME.message);
                fprintf(2, 'FAIL %s: %s\n', name, ME.message);
            end
        end
    end
    fprintf(fid, 'DONE\n');
    fclose(fid);
    fprintf('Log written: %s\n', logFile);
end

function runOne(scriptPath)
    run(scriptPath);
end
