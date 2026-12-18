function run_time_refinement(ids,variants,workers)
% Factorial ablation. All models use the same final partition, ten rounds,
% adaptive image TV and adaptive log roughness. Never change acquisition.
here=fileparts(mfilename('fullpath'));
root=fullfile(here,'single_image_smooth256');
old=fullfile(root,'adaptive_grid'); out=fullfile(root,'time_refinement','fits');
if ~isfolder(out);mkdir(out);end
if nargin<1 || isempty(ids)
    j=readtable(fullfile(old,'design.csv'));
    ids=j.id(j.noise==2 & j.order==1);
    assert(numel(ids)==60)
end
if nargin<2;variants={'split','smooth','both'};end
if nargin<3;workers=1;end
if workers>1
    if isempty(gcp('nocreate'));parpool('Processes',workers);end
    parfor k=1:numel(ids)
        run_time_refinement(ids(k),variants,1)
    end
    return
end
src=fullfile(here,'..','XH201202');
addpath(fullfile(src,'lib'),fullfile(src,'lib','TwIST_v2'));
addpath(here,'-begin');addpath(fullfile(here,'siddon_projector'),'-begin');
D=load(fullfile(old,'inputs.mat'),'normalizer');
nt=0;G=12;
for id=ids(:)'
    r=load(fullfile(old,sprintf('pair_%03d.mat',id)));
    t=load(fullfile(old,'noise_tv',sprintf('tv_%03d.mat',id)),'id','weight');
    assert(id==r.id && id==t.id && r.settings.id==id)
    if nt~=size(r.y,1)
        [nt,ns]=size(r.y); A=XTM_Tensor_XH([64 64],nt,ns,0)/D.normalizer;
    end
    timeOrder=r.groups(:);groups=reshape(timeOrder,nt/G,G);
    scan=struct('nominal',A,'y',r.y,'eta',r.eta,'T',r.T,'seed',r.seed,'groups',groups,...
        'G',G,'objectSize',[64 64],'lambda0',1e-5*nt/90,'matchedLambda',t.weight);
    for z=1:numel(variants)
        variant=variants{z};
        assert(ismember(variant,{'plain','split','smooth','both'}))
        dst=fullfile(out,sprintf('id%03d_%s.mat',id,variant));
        if isfile(dst);continue;end
        levels=12*ones(1,10);
        if ismember(variant,{'split','both'});levels=[3 3 3 6 6 6 12 12 12 12];end
        temporal=ismember(variant,{'smooth','both'});
        scan.levels=levels;scan.temporal=temporal;
        timer=tic;
        f=run_variational_alignment(scan);
        seconds=toc(timer);
        assert(norm(f.images(:,:,1)-r.base.images(:,:,1),'fro')<1e-5)
        if strcmp(variant,'plain')
            ref=load(fullfile(root,'group_count','fits',sprintf('id%03d_g12.mat',id)));
            assert(norm(f.img-ref.warp.img,'fro')<1e-6 && norm(f.matched-ref.warp.matched,'fro')<1e-6)
        end
        % Score after the two frozen-geometry image solves.
        F=f.forward; transfer=F(r.truth);
        sc=@(v)[scan_psnr(v,r.truth) ssim(v,r.truth) norm(F(v)-r.y,'fro')/norm(r.y,'fro')];
        warm=sc(f.img);common=sc(f.matched);
        weight=t.weight;
        warp=rmfield(f,{'forward','d'});
        partial=[dst '.part.mat'];
        save(partial,'warp','id','G','groups','seconds','warm','common','weight','transfer',...
            'levels','temporal','variant','-v7')
        movefile(partial,dst)
        fprintf('id %d v%d %s %.2fs PSNR %.3f SSIM %.4f common %.3f\n',id,nt,variant,seconds,warm(1),warm(2),common(1))
    end
end
end
