% Problem 1: run all ten cases (i)-(x)
here = fileparts(mfilename('fullpath'));
for k = 1:10
    run(fullfile(here, sprintf('P1_case%02d.m', k)));
end
