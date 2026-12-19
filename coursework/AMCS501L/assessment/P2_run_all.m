% Problem 2: run all four cases (i)-(iv)
here = fileparts(mfilename('fullpath'));
for k = 1:4
    run(fullfile(here, sprintf('P2_case%d.m', k)));
end
