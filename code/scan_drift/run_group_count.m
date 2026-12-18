function run_group_count(ids,counts)
% Split the saved chronological order into G equal consecutive blocks.
% Keep the nominal rays, measurements, TV targets and time order unchanged.
% The uncorrected baseline (G=1) and G=6 fits are available in adaptive_grid.
here=fileparts(mfilename('fullpath')); root=fullfile(here,'single_image_smooth256');
old=fullfile(root,'adaptive_grid'); out=fullfile(root,'group_count','fits');
if ~isfolder(out); mkdir(out); end
src=fullfile(here,'..','XH201202');
addpath(fullfile(src,'lib'),fullfile(src,'lib','TwIST_v2'));
addpath(here,'-begin'); addpath(fullfile(here,'siddon_projector'),'-begin');
jobs=readtable(fullfile(old,'design.csv'));
if nargin<1 || isempty(ids); ids=jobs.id(jobs.noise==2); end
if nargin<2; counts=[2 3 4 8 12 24];end
D=load(fullfile(old,'inputs.mat'),'normalizer');
nt=0;
for id=ids(:)'
    r=load(fullfile(old,sprintf('pair_%03d.mat',id)));
    t=load(fullfile(old,'noise_tv',sprintf('tv_%03d.mat',id)),'id','weight','warp');
    assert(id==r.id && id==t.id && r.settings.id==id)
    if nt~=size(r.y,1)
        [nt,ns]=size(r.y); A=XTM_Tensor_XH([64 64],nt,ns,0)/D.normalizer;
    end
    timeOrder=r.groups(:);
    assert(isequal(sort(timeOrder),(1:nt)'))
    scan=struct('nominal',A,'y',r.y,'eta',r.eta,'T',r.T,'seed',r.seed,...
        'objectSize',[64 64],'lambda0',1e-5*nt/90,'matchedLambda',t.weight);
    for G=counts(:)'
        assert(mod(nt,G)==0 && G>=2)
        dst=fullfile(out,sprintf('id%03d_g%02d.mat',id,G)); if isfile(dst);continue; end
        scan.groups=reshape(timeOrder,nt/G,G); scan.G=G;
        timer=tic;
        warp=run_variational_alignment(scan);
        seconds=toc(timer);
        assert(norm(warp.images(:,:,1)-r.base.images(:,:,1),'fro')<1e-5)
        assert(isequal(scan.groups(:),timeOrder))
        % All ground-truth quantities are used only after fitting.
        F=warp.forward; transfer=F(r.truth);
        sc=@(v)[scan_psnr(v,r.truth) ssim(v,r.truth) norm(F(v)-r.y,'fro')/norm(r.y,'fro')];
        warm=sc(warp.img); common=sc(warp.matched);
        if G==6
            assert(norm(warp.img-r.warp.img,'fro')<1e-6 && norm(warp.matched-t.warp,'fro')<1e-6)
        end
        groups=scan.groups; weight=t.weight;
        warp=rmfield(warp,{'forward','images','d'});
        partial=[dst '.part.mat'];
        save(partial,'warp','id','G','groups','seconds','warm','common','weight','transfer','-v7')
        movefile(partial,dst)
        fprintf('id %d v%d G%d %.2fs PSNR %.3f SSIM %.4f common %.3f\n',id,nt,G,seconds,warm(1),warm(2),common(1))
    end
end
end
