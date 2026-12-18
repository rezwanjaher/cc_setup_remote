%% AMCS 504L Lab Project (Fall 2026): run all assigned problems (1, 3, 4, 6, 7)
% Each problem file is self-contained and can also be run on its own.
% The command-window output of each problem is saved in results/, and the
% MATLAB version and computer details are saved in results/environment.txt.
here = fileparts(mfilename('fullpath'));
cd(here);
resdir = fullfile(here, 'results');
if ~isfolder(resdir), mkdir(resdir); end

% ---- record the software and hardware used
envfile = fullfile(resdir, 'environment.txt');
if exist(envfile, 'file'), delete(envfile); end
diary(envfile);
fprintf('Date of run : %s\n', datestr(now, 'dd-mmm-yyyy HH:MM'));
fprintf('MATLAB      : %s\n', version);
fprintf('Platform    : %s\n', computer);
try
    if ispc
        [~, cpu] = system('powershell -NoProfile -Command "(Get-CimInstance Win32_Processor).Name"');
        [~, ram] = system('powershell -NoProfile -Command "[math]::Round((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory/1GB,1)"');
        [~, os]  = system('powershell -NoProfile -Command "(Get-CimInstance Win32_OperatingSystem).Caption"');
        fprintf('CPU         : %s\n', strtrim(cpu));
        fprintf('RAM (GB)    : %s\n', strtrim(ram));
        fprintf('OS          : %s\n', strtrim(os));
    else
        [~, cpu] = system('grep -m1 "model name" /proc/cpuinfo | cut -d: -f2');
        fprintf('CPU         : %s\n', strtrim(cpu));
    end
catch
    fprintf('CPU         : (could not be read)\n');
end
try
    fprintf('CPU cores   : %d\n', feature('numcores'));
catch
    fprintf('CPU cores   : %d\n', nproc);           % Octave
end
diary off;

% ---- run the problems
problems = {'P1A_duck', 'P1B_car', 'P3_pendulum', 'P4_populations', ...
            'P6_beam', 'P7A_vanderpol_ivp', 'P7B_vanderpol_bvp'};
for i = 1:numel(problems)
    logfile = fullfile(resdir, [problems{i} '_output.txt']);
    if exist(logfile, 'file'), delete(logfile); end
    diary(logfile);
    feval(problems{i});
    diary off;
    close all;
end
fprintf('\nDone. Outputs in %s\n', resdir);
