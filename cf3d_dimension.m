function out=cf3d_dimension(options)
%CF3D_DIMENSION 3D continued-fraction candidates and optional INTLAB certificate.
% Uses the supplied Schottky make_P1_mesh_ball through make_P1_mesh_cf3d.
% See the two run_3D_continued_fractions*.m scripts for editable settings.
% Exact maps: phi_e(x)=(x+e)/|x+e|^2, e1>=1. Uses the conformal derivative
% norm |x+e|^-2, NOT the Jacobian determinant |x+e|^-6.
% 'five': paper E5; 'box': original finite rectangular alphabet (no tail);
% 'lattice': {1,2,...} x Z^2, |e|<R+2 retained with an upper-tail bound.
% The one-step and two-step operators have the same spectral-radius-one
% dimension criterion. No squaring of the alphabet or halving of dimension.
%
% Speed revision: full double-precision branch geometry is cached within the
% existing GeometryCacheMB budget, after reserving the old ID coverage.
% Nearby eigensolves reuse starting vectors. Endpoint vectors are reused
% ONLY after strict componentwise diagnostics pass; otherwise eigs is run.
% The independent INTLAB checker is unchanged. Floating evaluation order
% changes. See out.timings and out.cacheInfo for actual stage costs.
% MATLAB/INTLAB execution was unavailable in the authoring environment.
if nargin<1, options=struct;end
cfg=defaults_local(options);
cert=struct('certified',false);
if cfg.Certify
    try
        intval(1);assert(getround==0,'Set nearest rounding with setround(0).');
    catch ME
        error('CF3D:INTLAB','Initialize INTLAB with startintlab. Original error: %s',ME.message);
    end
    assert(exist('certify_cf3d_intlab','file')==2,'Put certify_cf3d_intlab.m on the MATLAB path.');
    if cfg.Selftest, certify_cf3d_intlab('selftest');end
end
workerLimit=0;
if cfg.UseParallel && license('test','Distrib_Computing_Toolbox'),workerLimit=cfg.MaxWorkers;end
[alphabet,infinite]=alphabet_local(cfg.SystemMode,cfg.R);
workerLimit=min(workerLimit,size(alphabet,1));
fprintf('3D branch calculations: worker limit %d (zero means serial).\n',workerLimit);
if infinite
    % This bound is independent of the mesh. Reject an impossible upper
    % endpoint before spending time/RAM constructing millions of tetrahedra.
    preflight=struct('R',cfg.R,'tailStrategy',cfg.TailStrategy,'originID',1,'infinite',true);
    tailAtThree=tail_local(preflight,3,1);
    fprintf('Tail coefficient at t=3: %.12g (diagnostic only).\n',tailAtThree.coefficient);
    assert(tailAtThree.coefficient<1,'Tail alone is >=1 at t=3; increase R before meshing.');
end
runClock=tic;meshClock=tic;
mesh=make_P1_mesh_cf3d(cfg.Hcap,cfg.MeshOptions);
P=mesh.p;T=mesh.tet;DT=triangulation(T,P);N=size(P,1);nb=size(alphabet,1);
meshInfo=rmfield(mesh,{'p','tet','elem2dof','boundaryFaces'});clear mesh
meshSeconds=toc(meshClock);
h=meshInfo.h;
eta = 0.98;
C0 = 6/eta;
CH = 42/eta^2;
interpErr = (3*CH/16)*exp(C0*h)*h^2;
assert(h<=cfg.Hcap && interpErr<1,'Require h<=Hcap and interpolation error<1.');
fprintf('Mode=%s; branches=%d; vertices=%d; tetrahedra=%d\n',cfg.SystemMode,nb,N,size(T,1));
fprintf('Actual hmax=%.12g; global interpolation error=%.12g\n',h,interpErr);
ctx=struct('N',N,'alphabet',alphabet,'infinite',infinite,'R',cfg.R, ...
    'err',interpErr,'originID',meshInfo.originID,'tailStrategy',cfg.TailStrategy, ...
    'workerLimit',workerLimit);
cacheClock=tic;
assert(size(T,1)<=double(intmax('uint32')),'Too many tetrahedra for uint32 cache IDs.');
assert(N<=double(intmax('uint32')),'Too many vertices for uint32 geometry nodes.');
bytesPerID=4*double(N)+128;
bytesPerGeometry=56*double(N)+1024; % 4 uint32 nodes, 4 double BC, double log norm
cacheBudget=cfg.GeometryCacheMB*1024^2;
nc=min(nb,floor(cacheBudget/bytesPerID));
% Preserve ID coverage. Only leftover budget upgrades branches to full data.
nf=min(nc,floor(max(0,cacheBudget-nc*bytesPerID)/(bytesPerGeometry-bytesPerID)));
[~,order]=sort(sum(alphabet.^2,2));cached=cell(nc,1);fullCached=cell(nc,1);
parfor (j=1:nc,workerLimit)
    e=alphabet(order(j),:);
    if j<=nf
        fullCached{j}=branch_geometry_local(DT,e,[]);
        cached{j}=[];
    else
        shifted=bsxfun(@plus,P,e);q=bsxfun(@rdivide,shifted,sum(shifted.^2,2));
        ids=pointLocation(DT,q);assert(all(isfinite(ids)),'A branch image is outside the mesh.');
        cached{j}=uint32(ids);fullCached{j}=[];
    end
end
IDs=cell(nb,1);geometry=cell(nb,1);
IDs(order(1:nc))=cached;geometry(order(1:nc))=fullCached;
clear cached fullCached order
cacheInfo=struct('cachedBranches',nc,'totalBranches',nb, ...
    'fullGeometryBranches',nf,'idOnlyBranches',nc-nf,'uncachedBranches',nb-nc, ...
    'estimatedBytes',nc*bytesPerID+nf*(bytesPerGeometry-bytesPerID), ...
    'estimatedFullBytes',nb*bytesPerID,'estimatedAllGeometryBytes',nb*bytesPerGeometry);
fprintf('Branch cache: %d full geometry, %d IDs only, %d uncached; %.1f MiB per copy.\n', ...
    nf,nc-nf,nb-nc,cacheInfo.estimatedBytes/1024^2);
geometrySeconds=toc(cacheClock);
batch=max(1,min(cfg.BranchBatchSize,floor(64*1024^2/(96*double(N)))));
if workerLimit>0,batch=min(batch,max(1,ceil(nb/(2*workerLimit))));end
payload=struct('DT',DT,'N',N,'alphabet',alphabet,'IDs',{IDs}, ...
    'geometry',{geometry},'batch',batch);
clear IDs geometry
ctx.batch=batch;ctx.workerData=[];ctx.payload=[];
if workerLimit>0
    workerData=parallel.pool.Constant(payload);ctx.workerData=workerData;
else,ctx.payload=payload;end
clear payload
if infinite
    range=[1.5001 3];guess=2.57;
else
    range=[0 3];guess=1.45;if strcmp(cfg.SystemMode,'box'),guess=2.5;end
end
eigopts=struct('tol',1e-11,'maxit',1500,'disp',0,'v0',ones(N,1)/sqrt(N));
rootopts=optimset('TolX',1e-8,'Display','off');
searchClock=tic;
[sl0,lowerSearch,lowerSeed]=root_local(ctx,-1,guess,range,rootopts,eigopts);
if valid_seed_local(lowerSeed,N),eigopts.v0=lowerSeed/norm(lowerSeed);end
[su0,upperSearch,upperSeed]=root_local(ctx,+1,sl0,range,rootopts,eigopts);
searchSeconds=toc(searchClock);
sl=sl0-cfg.EndpointPadding;su=su0+cfg.EndpointPadding;
assert(sl>range(1) && su<=range(2) && sl<su,'Padded endpoints left the valid range.');
endpointClock=tic;
[L,lowerTail]=assemble_local(ctx,sl,-1);
[vl,rl,lowerRatio,checkl,lowerEndpointEigs]=endpoint_local(L,lowerSeed,-1,eigopts);
clear L lowerSeed
[U,upperTail]=assemble_local(ctx,su,+1);
[vu,ru,upperRatio,checku,upperEndpointEigs]=endpoint_local(U,upperSeed,+1,eigopts);
clear U upperSeed
endpointSeconds=toc(endpointClock);
clear ctx workerData DT eigopts
timings=struct('mesh',meshSeconds,'geometryCache',geometrySeconds, ...
    'rootSearches',searchSeconds,'endpointTests',endpointSeconds, ...
    'endpointEigensolves',double(lowerEndpointEigs)+double(upperEndpointEigs));
fprintf('Candidate timings: mesh %.1fs; cache %.1fs; roots %.1fs; endpoints %.1fs (%d eigensolves).\n', ...
    meshSeconds,geometrySeconds,searchSeconds,endpointSeconds,timings.endpointEigensolves);
out=struct('settings',cfg,'mesh3D',struct('p',P,'tet',T),'meshInfo',meshInfo, ...
    'alphabet',alphabet,'infiniteAlphabet',infinite,'h',h,'interpErr',interpErr, ...
    'sl_root',sl0,'su_root',su0,'sl',sl,'su',su,'l_vec',vl,'u_vec',vu, ...
    'l_eig',rl,'u_eig',ru,'lowerRatio',lowerRatio,'upperRatio',upperRatio, ...
    'checkl',checkl,'checku',checku,'lowerTail',lowerTail,'upperTail',upperTail, ...
    'lowerSearch',lowerSearch,'upperSearch',upperSearch,'cacheInfo',cacheInfo, ...
    'midpoint',(sl+su)/2,'halfwidth',(su-sl)/2, ...
    'numericalChecksPassed',checkl>0 && checku<0 && lowerRatio>1 && upperRatio<1, ...
    'certified',false,'cert',cert,'timings',timings,'elapsedCandidate',toc(runClock));
prefix='CF3D_data_';if cfg.Certify,prefix='CF3D_certification_data_';end
outputFile=[prefix cfg.SystemMode '.mat'];
save(outputFile,'-struct','out','-v7.3');
assert(out.numericalChecksPassed,'Strict floating-point tests failed; improve vectors or endpoint padding.');
fprintf('UN-CERTIFIED candidate: [%.12f, %.12f]; ratios %.12g and %.12g\n',sl,su,lowerRatio,upperRatio);
fprintf('At su: omitted weight bound=%.12g; tail coefficient=%.12g\n',upperTail.weightBound,upperTail.coefficient);
if cfg.Certify
    verification=struct('SystemMode',cfg.SystemMode,'R',cfg.R,'TailStrategy',cfg.TailStrategy);
    certOpts=struct('ChunkSize',cfg.ChunkSize,'Verbose',true,'KeepResiduals',false);
    clear P T vl vu
    cert=certify_cf3d_intlab(out.mesh3D,sl,su,out.l_vec,out.u_vec,verification,certOpts);
    out.cert=cert;out.certified=cert.certified;certified=cert.certified; 
    save(outputFile,'cert','certified','verification','certOpts','-append');
    inputFile=outputFile;certificateFile=['CF3D_certificate_' cfg.SystemMode '.mat']; 
    save(certificateFile,'cert','verification','inputFile','sl','su','-v7.3');
    assert(cert.certified,'INTLAB did not certify this bracket; inspect the saved residual diagnostics.');
    infsup(cert.dimension)
else
    fprintf('No INTLAB certification has been performed. Saved %s.\n',outputFile);
end
end

function cfg=defaults_local(x)
assert(isstruct(x)&&isscalar(x),'Options must be a scalar struct.');
cfg=struct('SystemMode','five','Hcap',.01,'R',40,'TailStrategy','cutoff', ...
    'UseParallel',true,'MaxWorkers',2,'GeometryCacheMB',128,'BranchBatchSize',8, ...
    'EndpointPadding',1e-6,'Certify',true,'Selftest',true,'ChunkSize',4096, ...
    'MeshOptions',struct('MaxTetrahedra',4e7,'ReturnEdges',false,'Verbose',true));
names=fieldnames(x);
for j=1:numel(names),assert(isfield(cfg,names{j}),'Unknown option %s.',names{j});cfg.(names{j})=x.(names{j});end
cfg.SystemMode=char(validatestring(cfg.SystemMode,{'five','lattice','box'}));
cfg.TailStrategy=char(validatestring(cfg.TailStrategy,{'cutoff','paper'}));
validateattributes(cfg.Hcap,{'double'},{'scalar','real','finite','positive'});
validateattributes(cfg.R,{'double'},{'scalar','finite','integer','>=',1,'<=',2^20-2});
validateattributes(cfg.MaxWorkers,{'double'},{'scalar','finite','integer','positive'});
validateattributes(cfg.GeometryCacheMB,{'double'},{'scalar','finite','nonnegative'});
validateattributes(cfg.BranchBatchSize,{'double'},{'scalar','finite','integer','positive'});
validateattributes(cfg.EndpointPadding,{'double'},{'scalar','finite','positive'});
validateattributes(cfg.ChunkSize,{'double'},{'scalar','finite','integer','positive'});
for name={'UseParallel','Certify','Selftest'},validateattributes(cfg.(name{1}),{'logical'},{'scalar'});end
end

function [A,infinite]=alphabet_local(mode,R)
infinite=strcmp(mode,'lattice');
if strcmp(mode,'five'),A=[1 0 0;1 1 0;1 -1 0;1 0 1;1 0 -1];return;end
if strcmp(mode,'box')
    [m,n,p]=ndgrid(1:R,-R:R,-R:R);A=[m(:),n(:),p(:)];return
end
K=R+2;[m,n,p]=ndgrid(1:K,-K:K,-K:K);keep=m.^2+n.^2+p.^2<K^2;
A=[m(keep),n(keep),p(keep)];
end

function [L,tail]=assemble_local(ctx,t,side)
assert(t>=0&&t<=3,'Require 0<=t<=3.');if ctx.infinite,assert(t>1.5,'The infinite tail requires t>3/2.');end
N=ctx.N;blocks=ceil(size(ctx.alphabet,1)/ctx.batch);workerLimit=ctx.workerLimit;L=sparse(N,N);
if workerLimit>0
    data=ctx.workerData;
    parfor (j=1:blocks,workerLimit),L=L+batch_local(data.Value,t,j);end
else
    data=ctx.payload;for j=1:blocks,L=L+batch_local(data,t,j);end
end
if side==-1,L=L/(1+ctx.err);elseif side==1,L=L/(1-ctx.err);end
tail=tail_local(ctx,t,side);
if tail.coefficient>0,L(:,ctx.originID)=L(:,ctx.originID)+tail.coefficient;end
end

function g=branch_geometry_local(DT,e,ids)
P=DT.Points;sh=bsxfun(@plus,P,e);den=sum(sh.^2,2);
image=bsxfun(@rdivide,sh,den);
if isempty(ids),ids=pointLocation(DT,image);end
assert(all(isfinite(ids)),'An image is outside the computational mesh.');
nodes=DT.ConnectivityList(ids,:);v4=P(nodes(:,4),:);
a=P(nodes(:,1),:)-v4;b=P(nodes(:,2),:)-v4;c=P(nodes(:,3),:)-v4;q=image-v4;
bc=cross(b,c,2);ca=cross(c,a,2);ab=cross(a,b,2);detT=sum(a.*bc,2);
assert(all(detT~=0),'Degenerate interpolation tetrahedron.');
b1=sum(q.*bc,2)./detT;b2=sum(q.*ca,2)./detT;b3=sum(q.*ab,2)./detT;
B=[b1 b2 b3 1-b1-b2-b3];
assert(all(isfinite(B(:))) && min(B(:))>=-1e-10,'Invalid barycentric coordinates.');
B=max(B,0);B=bsxfun(@rdivide,B,sum(B,2));
g=struct('nodes',uint32(nodes),'B',B,'logNorm2',log(den));
end

function L=batch_local(d,t,block)
first=(block-1)*d.batch+1;last=min(block*d.batch,size(d.alphabet,1));count=last-first+1;
N=d.N;cols=zeros(N,4*count);values=cols;
for i=first:last
    g=d.geometry{i};
    if isempty(g),g=branch_geometry_local(d.DT,d.alphabet(i,:),d.IDs{i});end
    weights=exp(-t*g.logNorm2);
    slot=4*(i-first)+(1:4);
    cols(:,slot)=double(g.nodes);values(:,slot)=bsxfun(@times,g.B,weights);
end
rows=repmat((1:N)',1,4*count);L=sparse(rows(:),cols(:),values(:),N,N);
end

function tail=tail_local(ctx,t,side)
tail=struct('weightBound',0,'coefficient',0,'strategy',ctx.tailStrategy,'referenceID',ctx.originID);
if side~=1||~ctx.infinite,return;end
assert(t>1.5,'The 3D lattice tail requires t>3/2.');
q=.5;if strcmp(ctx.tailStrategy,'cutoff'),q=1-1.01/(ctx.R+2);end
C=4*pi*(1+sqrt(3))*(1+sqrt(3)/4)^2;
logA=log(4*C)-2*t*log(q)-log(2*t-3)+(3-2*t)*log(ctx.R);
C0 = 6/0.98;
tail.weightBound = exp(logA);
tail.coefficient = exp(logA + C0/(ctx.R+0.99));
assert(isfinite(tail.coefficient),'Tail overflow; increase R.');
end

function [root,info,seed]=root_local(ctx,side,guess,range,rootopts,eigopts)
seenT=[];seenF=[];width=.04;seed=[];warm=eigopts.v0;
warmStarts=0;retries=0;
while true
    a=max(range(1),guess-width);b=min(range(2),guess+width);fa=pressure(a);fb=pressure(b);
    if fa>0&&fb<0,break;end
    if a==range(1)&&b==range(2)
        error('CF3D:PressureSign','Side %d has rho(%.8g)=%.12g and rho(%.8g)=%.12g. Refine mesh/increase R.',side,a,exp(fa),b,exp(fb));
    end
    width=2*width;
end
root=fzero(@pressure,[a b],rootopts);
info=struct('initialBracket',[a b],'uniqueEvaluations',numel(seenT), ...
    'eigenvectorWarmStarts',warmStarts,'eigensolverRetries',retries);
    function value=pressure(t)
        hit=find(seenT==t,1);if ~isempty(hit),value=seenF(hit);return;end
        L=assemble_local(ctx,t,side);opts=eigopts;
        if valid_seed_local(warm,ctx.N)
            opts.v0=warm/norm(warm);warmStarts=warmStarts+1;
        end
        [w,D,flag]=eigs(L,1,'largestreal',opts);rho=D(1,1);
        if flag~=0
            retries=retries+1;opts.v0=ones(ctx.N,1)/sqrt(ctx.N);
            [w,D,flag]=eigs(L,1,'largestreal',opts);rho=D(1,1);
        end
        assert(flag==0&&isfinite(rho)&&real(rho)>0&&abs(imag(rho))<=1e-10*max(1,abs(rho)),'eigs failed.');
        if isreal(w)&&all(isfinite(w))
            if sum(w)<0,w=-w;end
            if valid_seed_local(w,ctx.N),warm=w;seed=w/max(w);end
        end
        value=log(real(rho));seenT(end+1)=t;seenF(end+1)=value;
    end
end

function yes=valid_seed_local(v,N)
yes=isnumeric(v)&&isreal(v)&&iscolumn(v)&&numel(v)==N&&all(isfinite(v))&&all(v>0);
end

function [v,rho,ratio,residual,usedEigs]=endpoint_local(L,seed,side,opts)
% A positive test vector need not be an eigenvector. Reuse only after the
% same strict componentwise diagnostics used for a fresh endpoint solve.
usedEigs=false;passed=false;
if valid_seed_local(seed,size(L,1))
    v=seed/max(seed);product=L*v;
    if side==-1
        ratio=min(product./v);residual=min(product-v);passed=ratio>1&&residual>0;
    else
        ratio=max(product./v);residual=max(product-v);passed=ratio<1&&residual<0;
    end
end
if ~passed
    usedEigs=true;
    if valid_seed_local(seed,size(L,1)),opts.v0=seed/norm(seed);end
    [v,~]=perron_local(L,opts);product=L*v;
    if side==-1,ratio=min(product./v);residual=min(product-v);
    else,ratio=max(product./v);residual=max(product-v);end
end
% Reporting estimate only; acceptance uses every component above.
rho=real((v'*product)/(v'*v));
end

function [v,rho]=perron_local(L,opts)
[v,D,flag]=eigs(L,1,'largestreal',opts);assert(flag==0&&isreal(v),'eigs failed.');
if sum(v)<0,v=-v;end
assert(all(isfinite(v))&&all(v>0),'A strictly positive test vector is required.');v=v/max(v);rho=real(D(1,1));
end
