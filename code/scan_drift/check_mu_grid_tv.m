function check_mu_grid_tv(ids)
% Fixed geometry. One common image weight given by the RMS component
% of backprojected white noise under the nominal operator.
here=fileparts(mfilename('fullpath')); root=fullfile(here,'single_image_smooth256','adaptive_grid');
src=fullfile(here,'..','XH201202');
addpath(fullfile(src,'lib'),fullfile(src,'lib','TwIST_v2'));
addpath(here,'-begin'); addpath(fullfile(here,'siddon_projector'),'-begin')
D=load(fullfile(root,'inputs.mat'),'normalizer');
out=fullfile(root,'noise_tv'); if ~isfolder(out);mkdir(out);end
sz=[64 64]; ns=100;
ops={'xSz',sz,'regFun','TV','isNonNegative',1,'xGT',[],'maxSVDofA',1e-4,'verbose',false,...
    'tolA',1e-12,'x0',zeros(sz),'minIterA',120,'maxIterA',120};
if nargin==0; ids=1:264; end
nt=0; started=tic; count=0;
for id=ids(:)'
    dst=fullfile(out,sprintf('tv_%03d.mat',id)); if isfile(dst);continue;end
    path=fullfile(root,sprintf('pair_%03d.mat',id)); if ~isfile(path);continue;end
    r=load(path); assert(r.id==id);
    if size(r.y,1)~=nt
        nt=size(r.y,1); ray=@(u)XTM_Tensor_XH(sz,nt,ns,u)/D.normalizer;
        A=ray(0); index=reshape(1:nt*ns,nt,ns);
    end
    b=r.y(:); eta=r.eta;
    weight=eta/sqrt(numel(b))*norm(A,'fro')/sqrt(prod(sz));
    assert(weight>0 && isfinite(weight))
    [base,~,o]=solveTwist(b,A,'regWt',weight,ops{:});assert(numel(o)==121)
    B=ray(r.cubic.u);
    [cubic,~,o]=solveTwist(b,B,'regWt',weight,ops{:});assert(numel(o)==121)
    ix=reshape(index(r.groups(:),:),nt/6,6,ns);
    ix=reshape(permute(ix,[1,3,2]),[],6);
    rays=cell(1,6);
    for j=1:6; rays{j}=A(ix(:,j),:); end
    [F,Ft]=subimage_operators(rays,r.warp.d,sz,true);
    [warp,~,o]=solveTwist('b',b(ix(:)),'AFun',F,'AtFun',Ft,'regWt',weight,ops{:});
    assert(numel(o)==121)
    t=r.truth;
    assert(norm(B*t(:)-r.cubic.transfer(:))<1e-9 && norm(F(t)-r.warp.transfer(ix(:)))<1e-9)
    sc=@(z)[scan_psnr(z,t) ssim(z,t)];
    scores=[sc(base);sc(cubic);sc(warp)];
    residual=[norm(A*base(:)-b);norm(B*cubic(:)-b);norm(F(warp)-b(ix(:)))]/norm(b);
    partial=[dst '.part.mat'];
    save(partial,'id','base','cubic','warp','weight','scores','residual','-v7'); movefile(partial,dst)
    count=count+1;
    if count==1 || mod(count,20)==0; fprintf('Noise TV %d pairs in %.1fs\n',count,toc(started)); end
end
fprintf('Done %d in %.1fs\n',count,toc(started))
end
