function result = run_multilevel(method, views)
%RUN_MULTILEVEL Run one multilevel comparison with its own MATLAB paths.
%   run_multilevel('smoothing')       original 25-view MAGMA comparison
%   run_multilevel('smoothing', 50)   50-view MAGMA comparison from main
%   run_multilevel('mr_fista')        50-view MR-FISTA comparison
%
%   The returned struct has the view count and the three final PSNRs.
%   Each driver also creates its original comparison figures.
if nargin < 2
    views = [];
end
root = fileparts(mfilename('fullpath'));
mag = fullfile(root,'Tomo_MAGMA');
src = fullfile(root,'code','XH201202');
smoothing = fullfile(mag,'MAGMA_pre_post_smoothing');
oldPath = path;
oldRng = rng;
restorePath = onCleanup(@()path(oldPath));
restoreRng = onCleanup(@()rng(oldRng));

% The variants have identically named functions with different signatures.
% Use the smoothing variant's FISTA, AGM and Lipschitz helpers for MR-FISTA.
addpath(src,fullfile(src,'lib'),mag,fullfile(mag,'RP_operators'),smoothing,'-begin');
switch lower(method)
    case 'smoothing'
        assert(strcmp(which('run_magma'),fullfile(smoothing,'run_magma.m')))
        result = runSmoothing(views);
    case 'mr_fista'
        if ~isempty(views)
            error('The archived MR-FISTA driver fixes the view count at 50.')
        end
        mr = fullfile(mag,'MR_FISTA');
        addpath(mr,'-begin');
        assert(strcmp(which('main'),fullfile(mr,'main.m')))
        result = runFista();
    otherwise
        error('Choose smoothing or mr_fista.')
end
end

% The legacy scripts clear their workspaces. Run each in a separate function
% so that the caller retains its variables and the cleanup guards survive.
function result = runSmoothing(magmaViews)
run_magma
result = struct('views',NTheta,'magma',psnr_magma,'fista',psnr_fista,'agm',psnr_agm);
end

function result = runFista()
main
result = struct('views',NTheta,'mr_fista',psnr_mrfista,'fista',psnr_fista,'agm',psnr_agm);
end
