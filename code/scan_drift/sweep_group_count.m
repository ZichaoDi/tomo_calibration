function sweep_group_count(workers)
% Evaluate 2% noise scans with both acquisitions and all motion controls.
if nargin==0; workers=6; end
here=fileparts(mfilename('fullpath')); root=fullfile(here,'single_image_smooth256');
out=fullfile(root,'group_count','fits'); if ~isfolder(out);mkdir(out);end
jobs=readtable(fullfile(root,'adaptive_grid','design.csv'));
ids=[];
for n=[48 24 96]
    k=jobs.views==n & jobs.noise==2;
    mid=strcmp(jobs.kind,'within') | jobs.bound==2;
    ids=[ids;jobs.id(k & mid);jobs.id(k & ~mid)]; %#ok<AGROW>
end
assert(numel(ids)==120 && numel(unique(ids))==120)
if workers>1
    if isempty(gcp('nocreate'));parpool('Processes',workers);end
    parfor k=1:numel(ids)
        run_group_count(ids(k))
    end
else
    run_group_count(ids)
end
end
