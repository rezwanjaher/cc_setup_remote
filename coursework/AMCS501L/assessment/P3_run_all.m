% Problem 3: run all three cases (i)-(iii)
here = fileparts(mfilename('fullpath'));
for k = 1:3
    run(fullfile(here, sprintf('P3_case%d.m', k)));
end
