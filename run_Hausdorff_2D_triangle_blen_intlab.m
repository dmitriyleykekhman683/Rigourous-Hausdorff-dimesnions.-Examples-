%% 2D continued fractions: parallel candidates plus independent INTLAB checks.
% Initialize INTLAB with startintlab before running. Keep certify_cf2d_intlab.m
% on the MATLAB path. A dimension enclosure is certified ONLY when
% cert.certified is true. Candidate workers perform only double arithmetic.
% Requires PDE Toolbox; parallel workers optionally use Parallel Computing
% Toolbox. All helper functions, including the clipped-disk mesher, are below.
% Local functions in scripts require MATLAB R2016b or newer.
%
% Paper: Section 6.1 with the new first/second derivative Mobius corollary.
% Uniform constants: |grad rho| <= (4/eta)*rho and
% ||Hessian rho||_op <= (20/eta^2)*rho, eta=0.98, for 0<=t<=2.
% phi_e(x)=(x+e)/|x+e|^2. The one-step operator F_t and the uniformly
% contracting two-step operator F_t^2 have the same positive eigenfunction
% and the same spectral-radius-one dimension criterion. Do NOT square the
% branch list or divide the resulting dimension by two.
%
% systemMode='four': E4={(1,0),(1,1),(1,-1),(2,0)}; all branches, no tail.
% systemMode='lattice': E={1,2,...} x Z; retain |e|<R+2 and bound the tail.
% systemMode='gaussian_primes': Gaussian primes in E; use the same lattice
% tail majorant. This prime tail bound is deliberately conservative.
% The original attachment selected SIX digits; that is not the paper's E4.

cert=struct('certified',false);
certified=false;
try
    intval(1);
    assert(getround==0,'Set nearest rounding with setround(0) before running.');
catch ME
    error('CF2D:INTLAB','Initialize INTLAB with startintlab. Original error: %s',ME.message);
end
assert(exist('certify_cf2d_intlab','file')==2,'Put certify_cf2d_intlab.m on the MATLAB path.');
runCertificationSelftest=true;
if runCertificationSelftest, certify_cf2d_intlab('selftest'); end
certOpts=struct('ChunkSize',4096,'Verbose',true,'KeepResiduals',false);
numericalChecksPassed = false;
%systemMode = 'four';
systemMode='lattice';
%systemMode='gaussian_primes'
N = 30;                    % initial PDE Hmax=1/N; increase N for finer meshes
hcap = 1/N;         % Maximum accepted ACTUAL triangle diameter
                    % The code will check if it is acceptable 
R = 30;                    % integer tail parameter, used only in infinite modes
tailStrategy = 'cutoff';     % 'cutoff': tighter same-proof bound; 'paper': displayed bound
useParallel = true;
maxWorkers = 10;              % limit simultaneous mesh/matrix copies
geometryCacheMB = 256;       % triangle-ID cache MiB per copy; not total/peak RAM
branchBatchSize = 8;         % branches combined in each sparse construction
endpointPadding = 1e-6;
rootOptions = optimset('TolX',1e-8,'Display','off');
eigOptions = struct('tol',1e-11,'maxit',1500,'disp',0);

% Constants uniform for 0<=t<=2 (finite), 1<t<=2 (infinite).
meshEpsilon = 0.01;
eta = 0.98;
C0 = 4/eta;       % Gradient bound, uniform for 0 <= t <= 2
C2 = 20/eta^2;    % Direct Hessian operator-norm bound (legacy variable name)
CH = C2;          % Explicit alias for saved-data interpretation
validateattributes(N,{'double'},{'scalar','integer','finite','positive'});
validateattributes(R,{'double'},{'scalar','integer','finite','>=',1});
validateattributes(useParallel,{'logical'},{'scalar'});
validateattributes(maxWorkers,{'double'},{'scalar','integer','finite','positive'});
validateattributes(geometryCacheMB,{'double'},{'scalar','finite','nonnegative'});
validateattributes(branchBatchSize,{'double'},{'scalar','integer','finite','positive'});
validateattributes(endpointPadding,{'double'},{'scalar','finite','positive'});
systemMode = validatestring(systemMode,{'four','lattice','gaussian_primes'});
tailStrategy = validatestring(tailStrategy,{'cutoff','paper'});
workerLimit = 0;
if useParallel && license('test','Distrib_Computing_Toolbox')
    workerLimit = maxWorkers;
end
if workerLimit==0
    fprintf('Branch calculations: serial.\n');
else
    fprintf('Branch calculations: parfor, at most %d workers.\n',workerLimit);
end

[alphabet,infiniteAlphabet] = cf_alphabet(systemMode,R);
blen = size(alphabet,1);
runClock = tic;
[DT,meshInfo] = cf_mesh(N,meshEpsilon,hcap);
mesh2D = struct('p',DT.Points,'tri',DT.ConnectivityList);
Ndof = size(mesh2D.p,1);
h = meshInfo.hmax;           % measured maximum TRIANGLE DIAMETER, not 1/N
hTriangle = meshInfo.hTriangle;
% In 2D, the operator-norm P1 interpolation factor is 1/6.
localErrTriangle = (CH/6)*exp(C0*hTriangle).*hTriangle.^2;
interpErr = max(localErrTriangle);
% Use one global bound in BOTH candidate matrices and the interval checker.
% This valid, conservative paper comparison avoids trusting the containing
% triangle when an exact branch image lies on a shared element edge.
errTriangle = repmat(interpErr,size(hTriangle));
assert(h<=hcap && interpErr<1, ...
    'Mesh diameter cap or interpolation condition failed.');
fprintf('Mode=%s; retained branches=%d; nodes=%d; triangles=%d\n', ...
    systemMode,blen,Ndof,size(mesh2D.tri,1));
fprintf('Actual hmax=%.12g; requested Hmax=%.12g; max interpolation error=%.12g\n', ...
    h,meshInfo.requestedHmax,interpErr);

ctx = struct('DT',DT,'N',Ndof,'alphabet',alphabet,'infinite',infiniteAlphabet, ...
    'R',R,'epsilon',meshEpsilon,'C0',C0,'errTriangle',errTriangle, ...
    'originID',meshInfo.originID,'workerLimit',workerLimit,'tailStrategy',tailStrategy);
% Store ONLY containing-triangle IDs (4 bytes per branch/node), recomputing
% cheap barycentric weights algebraically. Never approximate their precision.
% Cache a subset when the whole alphabet does not fit; prefer small |e|,
% whose images cover larger regions. The alphabet and cutoff are unchanged.
assert(size(DT.ConnectivityList,1)<=double(intmax('uint32')), ...
    'Too many triangles for the uint32 triangle-ID cache.');
bytesPerBranch = 4*double(Ndof)+128; % approximate vector/cell overhead
cacheCount = min(blen,floor(geometryCacheMB*1024^2/bytesPerBranch));
[~,cacheOrder] = sort(sum(alphabet.^2,2));
cachedIDs = cell(cacheCount,1);
parfor (j=1:cacheCount,workerLimit)
    cachedIDs{j} = cf_triangle_ids(DT,alphabet(cacheOrder(j),:));
end
triangleIDs = cell(blen,1);
triangleIDs(cacheOrder(1:cacheCount)) = cachedIDs;
clear cachedIDs
cacheInfo = struct('cachedBranches',cacheCount,'totalBranches',blen, ...
    'estimatedBytes',cacheCount*bytesPerBranch, ...
    'estimatedFullBytes',blen*bytesPerBranch,'bytesPerID',4);
fprintf('Triangle-ID cache: %d/%d branches; %.1f MiB (full cache %.1f MiB).\n', ...
    cacheCount,blen,cacheInfo.estimatedBytes/1024^2,cacheInfo.estimatedFullBytes/1024^2);
if cacheCount<blen
    fprintf('Uncached branches still locate images in parallel when workers are enabled.\n');
end
% Bound triplet storage for each sparse-construction batch to roughly 64 MiB.
% This is a working-array estimate, not an overall process memory limit.
batchSize = max(1,min(branchBatchSize,floor(64*1024^2/(72*double(Ndof)))));
if workerLimit>0
    batchSize = min(batchSize,max(1,ceil(blen/(2*workerLimit))));
end
assemblyData = struct('DT',DT,'N',Ndof,'alphabet',alphabet, ...
    'errTriangle',errTriangle,'triangleIDs',{triangleIDs},'batchSize',batchSize);
clear triangleIDs
ctx.workerData = [];
ctx.assemblyData = [];
if workerLimit>0
    % Reuse frozen mesh/cache data across ALL root-search assemblies.
    workerData = parallel.pool.Constant(assemblyData);
    ctx.workerData = workerData;
    fprintf('Fixed assembly data reused on workers; batches contain up to %d branches.\n',batchSize);
else
    ctx.assemblyData = assemblyData;
end
ctx.batchSize = batchSize;
clear assemblyData
if infiniteAlphabet
    parameterMin = 1.0001;
    rootGuess = 1.85;
    if strcmp(systemMode,'gaussian_primes'), rootGuess=1.51; end
    tailAtTwo = cf_tail(ctx,2,1);
    fprintf('Tail strategy=%s; R=%d; upper tail coefficient at t=2: %.12g\n', ...
        tailStrategy,R,tailAtTwo.coefficient);
    assert(tailAtTwo.coefficient<1, ...
        'Tail correction alone is >=1 at t=2. Increase R to obtain an upper pressure test.');
else
    parameterMin = 0;
    rootGuess = 1.15;        % numerical starting guess only; not a dimension assumption
end
parameterMax = 2;
eigOptions.v0 = ones(Ndof,1)/sqrt(Ndof);
searchClock = tic;
[sl_root,lowerSearch] = cf_root(ctx,-1,rootGuess,[parameterMin parameterMax],rootOptions,eigOptions);
[su_root,upperSearch] = cf_root(ctx, 1,rootGuess,[parameterMin parameterMax],rootOptions,eigOptions);
sl = sl_root-endpointPadding;
su = su_root+endpointPadding;
assert(sl>parameterMin && su<=parameterMax && sl<su, ...
    'Padded endpoints left the supported parameter interval; refine N/R or adjust padding.');

% Strict componentwise DOUBLE-PRECISION endpoint diagnostics.
% Lower: every entry B^-(sl)*v-v >0. Upper: every entry B^+(su)*v-v <0.
[Al,lowerTail] = cf_assemble(ctx,sl,-1);
[l_vec,l_eig] = cf_perron_vector(Al,eigOptions);
product = Al*l_vec;
checkl = min(product-l_vec);
lowerRatio = min(product./l_vec);
clear Al product
[Au,upperTail] = cf_assemble(ctx,su,1);
[u_vec,u_eig] = cf_perron_vector(Au,eigOptions);
product = Au*u_vec;
checku = max(product-u_vec);
upperRatio = max(product./u_vec);
clear Au product
% Clear all client references to the Constant after the last endpoint test.
clear ctx workerData
elapsedSearch = toc(searchClock);
elapsed = toc(runClock);
numericalChecksPassed = checkl>0 && checku<0 && lowerRatio>1 && upperRatio<1;
certified = false;
midpoint = (sl+su)/2;
halfwidth = (su-sl)/2;
settings = struct('systemMode',systemMode,'N',N,'R',R,'C0',C0,'C2',C2,'CH',CH,'eta',eta, ...
    'meshEpsilon',meshEpsilon,'endpointPadding',endpointPadding, ...
    'useParallel',useParallel,'maxWorkers',maxWorkers,'geometryCacheMB',geometryCacheMB, ...
    'branchBatchSize',branchBatchSize,'actualBatchSize',batchSize,'tailStrategy',tailStrategy, ...
    'interpolationConvention','global maximum triangle error', ...
    'derivativeBoundConvention','Mobius gradient and Hessian operator norm; t<=2', ...
    'interpolationFormula','CH/6*exp(C0*h)*h^2');
outputFile = ['CF2D_certification_data_' systemMode '.mat'];
save(outputFile,'settings','alphabet','infiniteAlphabet','mesh2D','meshInfo', ...
    'h','hTriangle','localErrTriangle','errTriangle','interpErr','sl_root','su_root','sl','su', ...
    'l_vec','u_vec','l_eig','u_eig','checkl','checku','lowerRatio','upperRatio', ...
    'lowerTail','upperTail','lowerSearch','upperSearch','midpoint','halfwidth', ...
    'cacheInfo','numericalChecksPassed','certified','elapsedSearch','elapsed','-v7.3');
assert(numericalChecksPassed, ...
    'An endpoint diagnostic failed; inspect saved data and improve eigenvectors or padding.');
fprintf('UN-CERTIFIED floating-point dimension bracket: [%.12f, %.12f]\n',sl,su);
fprintf('Midpoint=%.12f; half-width=%.12g\n',midpoint,halfwidth);
fprintf('Lower ratio=%.12g (>1); upper ratio=%.12g (<1)\n',lowerRatio,upperRatio);
fprintf('Upper omitted-weight bound A_su(R)=%.12g; tail coefficient T_su(R)=%.12g\n', ...
    upperTail.weightBound,upperTail.coefficient);
fprintf('Elapsed %.1f s (search and endpoint tests %.1f s). Saved %s.\n', ...
    elapsed,elapsedSearch,outputFile);
fprintf('Starting independent serial INTLAB certification...\n');
verification=struct('SystemMode',systemMode,'R',R,'TailStrategy',tailStrategy);
% Floating caches, triangulation objects and eigs work arrays are not inputs
% to the certificate. The checker rebuilds all bounds from these frozen data.
clear DT eigOptions cacheOrder
cert=certify_cf2d_intlab(mesh2D,sl,su,l_vec,u_vec,verification,certOpts);
certified=cert.certified;
certificateFile=['CF2D_certificate_' systemMode '.mat'];
save(certificateFile,'cert','verification','certOpts','settings','mesh2D', ...
    'sl','su','l_vec','u_vec','-v7.3');
save(outputFile,'cert','certified','verification','certOpts','-append');
assert(cert.certified, ...
    'INTLAB did not certify the bracket. Inspect cert.lower/upper; widen the bracket or improve test vectors.');
fprintf('Certificate and reproducible inputs saved to %s\n',certificateFile);
infsup(cert.dimension)

%% Local functions
function [alphabet,infiniteAlphabet] = cf_alphabet(mode,R)
infiniteAlphabet = ~strcmp(mode,'four');
if ~infiniteAlphabet
    alphabet = [1 0;1 1;1 -1;2 0];
    return
end
% Strict cutoff |e|<R+2, exactly as in the paper; m>=1, both signs of n.
K = R+2;
[m,n] = ndgrid(1:K,-K:K);
keep = m.^2+n.^2<K^2;
m=m(keep); n=n(keep);
if strcmp(mode,'gaussian_primes')
    keep = (n~=0 & isprime(m.^2+n.^2)) ...
        | (n==0 & isprime(m) & mod(m,4)==3);
    m=m(keep); n=n(keep);
end
alphabet = [m n];
assert(~isempty(alphabet),'The retained alphabet is empty; increase R.');
end

function [DT,info] = cf_mesh(N,epsilon,hcap)
% PDE disk meshing clipped to x1>=0. An ordinary enlarged disk extends to
% x1<0 and violates the paper's one-step invariance argument.
assert(exist('createpde','file')==2 && exist('decsg','file')==2, ...
    'PDE Toolbox is required for this clipped-disk mesh.');
center = [0.5 0];
radius = 0.5+0.75*epsilon;
circle = [1;center(:);radius;zeros(6,1)];
% Oversize the rectangle vertically to avoid tangencies in the CSG model.
height = radius+epsilon;
rectangle = [3;4;0;1+epsilon;1+epsilon;0;-height;-height;height;height];
names = char('C1','R1').';
g = decsg([circle rectangle],'C1*R1',names);
hRequested = 1/N;
for attempt=1:6
    model = createpde();
    geometryFromEdges(model,g);
    msh = generateMesh(model,'Hmax',hRequested,'GeometricOrder','linear');
    p = msh.Nodes.'; T = msh.Elements.';
    assert(size(T,2)==3,'Linear triangles with exactly three vertices are required.');
    % Snap only roundoff-sized deviations from the flat geometry boundary.
    snapTolerance = 256*eps;
    p(abs(p(:,1))<=snapTolerance,1)=0;
    assert(all(p(:,1)>=0),'Mesh violates x1>=0.');
    [p,T,originID] = cf_insert_origin(p,T,snapTolerance);
    T = cf_orient(p,T);
    DT = triangulation(T,p);
    T = DT.ConnectivityList; p = DT.Points;
    E = freeBoundary(DT);
    boundaryDegree = accumarray(E(:),1,[size(p,1) 1]);
    assert(all(boundaryDegree(boundaryDegree>0)==2), ...
        'Boundary is not a simple polygon.');
    A = p(E(:,1),:); B = p(E(:,2),:);
    lengthE = hypot(B(:,1)-A(:,1),B(:,2)-A(:,2));
    assert(all(lengthE>0),'Degenerate boundary edge.');
    % The center is inside this simple clipped-disk mesh. Every boundary edge
    % lies outside the radius-1/2 disk if its supporting line has distance >=1/2.
    plane = abs((B(:,1)-A(:,1)).*(center(2)-A(:,2)) ...
        -(B(:,2)-A(:,2)).*(center(1)-A(:,1)))./lengthE;
    minPlane = min(plane);
    assert(isfinite(pointLocation(DT,center)),'Mesh does not contain the disk center.');
    maxRadius = max(hypot(p(:,1)-center(1),p(:,2)));
    assert(maxRadius<=0.5+epsilon,'Mesh extends outside the extension disk S.');
    % Triangle diameter: maximum of ALL three edges, including interior edges.
    hT = max([hypot(p(T(:,1),1)-p(T(:,2),1),p(T(:,1),2)-p(T(:,2),2)), ...
        hypot(p(T(:,2),1)-p(T(:,3),1),p(T(:,2),2)-p(T(:,3),2)), ...
        hypot(p(T(:,3),1)-p(T(:,1),1),p(T(:,3),2)-p(T(:,1),2))],[],2);
    hmax = max(hT);
    if hmax<=hcap && minPlane>=0.5
        info = struct('hmax',hmax,'hTriangle',hT,'initialN',N, ...
            'initialRequestedHmax',1/N,'requestedHmax',hRequested, ...
            'originID',originID,'boundaryPlaneMin',minPlane,'maxRadius',maxRadius, ...
            'minFirstCoordinate',min(p(:,1)),'nodeCount',size(p,1), ...
            'triangleCount',size(T,1),'mesher','PDE disk intersected with x1>=0');
        assert(isequal(p(originID,:),[0 0]),'An exact zero reference node is required.');
        return
    end
    fprintf('Refining PDE mesh: actual hmax=%.8g; supporting radius=%.8g\n',hmax,minPlane);
    hRequested = hRequested/2;
end
error('CF2D:Mesh','Could not achieve h<=hcap and disk inclusion.');
end

function [p,T,originID] = cf_insert_origin(p,T,tolerance)
% Splitting one straight boundary edge preserves the domain and cannot
% increase hmax. Zero is needed for the paper's upper-tail column.
near = find(p(:,1)==0 & abs(p(:,2))<=tolerance);
assert(numel(near)<=1,'Duplicate origin vertices.');
if ~isempty(near)
    originID=near; p(originID,:)=[0 0]; return
end
E = freeBoundary(triangulation(T,p));
ids = find(p(E(:,1),1)==0 & p(E(:,2),1)==0 ...
    & p(E(:,1),2).*p(E(:,2),2)<0);
assert(numel(ids)==1,'Cannot identify the flat boundary edge containing zero.');
edge = E(ids,:);
row = find(sum(ismember(T,edge),2)==2);
assert(numel(row)==1,'Expected one triangle adjacent to the origin boundary edge.');
vertex = T(row,~ismember(T(row,:),edge));
originID=size(p,1)+1; p(originID,:)=[0 0];
T(row,:)=[edge(1) originID vertex];
T(end+1,:)=[originID edge(2) vertex];
end

function T = cf_orient(p,T)
area2 = (p(T(:,2),1)-p(T(:,1),1)).*(p(T(:,3),2)-p(T(:,1),2)) ...
    -(p(T(:,2),2)-p(T(:,1),2)).*(p(T(:,3),1)-p(T(:,1),1));
assert(all(isfinite(area2)) && all(area2~=0),'Degenerate triangle.');
negative=area2<0;
T(negative,[2 3])=T(negative,[3 2]);
end

function ID = cf_triangle_ids(DT,e)
p=DT.Points;
shifted=bsxfun(@plus,p,e);
image=bsxfun(@rdivide,shifted,sum(shifted.^2,2));
ID=pointLocation(DT,image);
assert(all(isfinite(ID)),'A branch image is outside the mesh.');
ID=uint32(ID);
end

function data = cf_branch_geometry(DT,e,errTriangle,ID)
p=DT.Points;
shifted=bsxfun(@plus,p,e);
norm2=sum(shifted.^2,2);
image=bsxfun(@rdivide,shifted,norm2);
assert(all(isfinite(norm2)) && all(norm2>=1-1e-12),'Invalid branch denominator.');
assert(all(hypot(image(:,1)-0.5,image(:,2))<=0.5+1e-12), ...
    'A branch image violates the invariant disk.');
if isempty(ID)
    ID=pointLocation(DT,image);
    assert(all(isfinite(ID)),'Branch image outside the mesh.');
end
% Triangle IDs are independent of t. Reconstruct full double-precision
% barycentric coordinates directly, avoiding another pointLocation call.
cols=DT.ConnectivityList(ID,:);
v3=p(cols(:,3),:);
a=p(cols(:,1),:)-v3; b=p(cols(:,2),:)-v3; q=image-v3;
detT=a(:,1).*b(:,2)-a(:,2).*b(:,1);
assert(all(detT~=0),'Degenerate interpolation triangle.');
b1=(q(:,1).*b(:,2)-q(:,2).*b(:,1))./detT;
b2=(a(:,1).*q(:,2)-a(:,2).*q(:,1))./detT;
BC=[b1 b2 1-b1-b2];
assert(all(isfinite(BC(:))),'Invalid interpolation weights.');
assert(min(BC(:))>=-1e-10 && max(abs(sum(BC,2)-1))<=1e-10, ...
    'Invalid barycentric coordinates.');
BC=max(BC,0); BC=bsxfun(@rdivide,BC,sum(BC,2));
assert(size(p,1)<=double(intmax('uint32')),'Too many vertices for uint32 geometry cache.');
data=struct('cols',uint32(cols),'BC',BC, ...
    'logNorm2',log(norm2),'err',errTriangle(ID));
end

function L = cf_batch_matrix(shared,t,side,block)
N=shared.N;
first=(block-1)*shared.batchSize+1;
last=min(block*shared.batchSize,size(shared.alphabet,1));
count=last-first+1;
cols=zeros(N,3*count);
values=zeros(N,3*count);
for i=first:last
    data=cf_branch_geometry(shared.DT,shared.alphabet(i,:), ...
        shared.errTriangle,shared.triangleIDs{i});
    weights=exp(-t*data.logNorm2);
    if side==-1
        weights=weights./(1+data.err);
    elseif side==1
        weights=weights./(1-data.err);
    end
    loc=3*(i-first)+(1:3);
    cols(:,loc)=double(data.cols);
    values(:,loc)=bsxfun(@times,data.BC,weights);
end
rows=repmat((1:N).',1,3*count);
L=sparse(rows(:),cols(:),values(:),N,N);
end

function [L,tail] = cf_assemble(ctx,t,side)
assert(t>=0 && t<=2,'Derivative constants require 0<=t<=2.');
if ctx.infinite, assert(t>1,'Infinite alphabets require t>1.'); end
N=ctx.N; nb=size(ctx.alphabet,1);
nblocks=ceil(nb/ctx.batchSize);
workerLimit=ctx.workerLimit;
L=sparse(N,N);
if workerLimit>0
    workerData=ctx.workerData;
    parfor (block=1:nblocks,workerLimit)
        L=L+cf_batch_matrix(workerData.Value,t,side,block);
    end
else
    shared=ctx.assemblyData;
    for block=1:nblocks
        L=L+cf_batch_matrix(shared,t,side,block);
    end
end
tail=cf_tail(ctx,t,side);
if tail.coefficient>0
    L(:,ctx.originID)=L(:,ctx.originID)+tail.coefficient;
end
end

function tail = cf_tail(ctx,t,side)
tail=struct('weightBound',0,'coefficient',0,'referenceID',ctx.originID, ...
    'strategy',ctx.tailStrategy,'denominatorFraction',NaN);
if side~=1 || ~ctx.infinite, return; end
assert(t>1,'Lattice tail is summable only for t>1.');
Clat=2*pi*(1+sqrt(2));
if strcmp(ctx.tailStrategy,'paper')
    q=0.5;
else
    % For omitted |e|>=R+2 and |x|<=1+epsilon, the same triangle inequality
    % used in the paper gives |x+e| >= q*|e| with the sharper q below.
    % Thus replace 2^(2*t) in A_t(R) by q^(-2*t), retaining exactly the
    % paper's lattice shell-count/integral estimate and origin comparison.
    q=1-(1+ctx.epsilon)/(ctx.R+2);
end
assert(q>=0.5 && q<1,'Invalid omitted-branch denominator fraction.');
tail.denominatorFraction=q;
logA=-2*t*log(q)+log(Clat)-log(t-1)+(2-2*t)*log(ctx.R);
tail.weightBound=exp(logA);
tail.coefficient=exp(logA+ctx.C0/(ctx.R+1-ctx.epsilon));
% T_t(R) bounds the EXACT omitted eigenfunction contribution, as in the
% paper. No exp(C0*h) or 1/(1-err) factor belongs to this version.
% B^+ is a spectral comparison on that eigenfunction; the added column need
% not bound the omitted transfer operator on arbitrary test functions.
assert(isfinite(tail.coefficient),'Tail overflow; increase R.');
end

function [root,info] = cf_root(ctx,side,guess,range,rootOptions,eigOptions)
% Bracket near a numerical guess, expanding to the allowed range as needed.
% Memoization avoids repeating matrix/eigenvalue work at bracket endpoints.
seenT=[]; seenF=[];
if side<0, sideName='Lower'; else, sideName='Upper'; end
fprintf('%s comparison root search...\n',sideName);
width=0.04;
while true
    a=max(range(1),guess-width); b=min(range(2),guess+width);
    fa=pressure(a); fb=pressure(b);
    if fa>0 && fb<0, break; end
    if a<=range(1) && b>=range(2)
        error('CF2D:PressureSign', ...
            ['%s comparison has no strict pressure sign change: ' ...
             'rho(%.8g)=%.12g, rho(%.8g)=%.12g. Need left rho>1 and right rho<1. ' ...
             'R=%d; tail strategy=%s. For an upper failure increase R or use ' ...
             'tailStrategy=''cutoff''; refine N if interpolation error is large.'], ...
             sideName,a,exp(fa),b,exp(fb),ctx.R,ctx.tailStrategy);
    end
    width=2*width;
end
root=fzero(@pressure,[a b],rootOptions);
info=struct('initialBracket',[a b],'uniqueEvaluations',numel(seenT));
    function value=pressure(t)
        hit=find(seenT==t,1);
        if ~isempty(hit), value=seenF(hit); return; end
        L=cf_assemble(ctx,t,side);
        [~,D,flag]=eigs(L,1,'largestreal',eigOptions);
        rho=D(1,1);
        assert(flag==0 && isfinite(rho) && real(rho)>0 ...
            && abs(imag(rho))<=1e-10*max(1,abs(rho)), ...
            'Dominant eigenvalue computation failed.');
        value=log(real(rho));
        seenT(end+1)=t; seenF(end+1)=value;
    end
end

function [v,rho] = cf_perron_vector(L,eigOptions)
[v,D,flag]=eigs(L,1,'largestreal',eigOptions);
assert(flag==0 && isreal(v),'Perron eigenvector computation failed.');
if sum(v)<0, v=-v; end
assert(all(isfinite(v)) && all(v>0),'A strictly positive test vector is required.');
v=v/max(v); rho=real(D(1,1));
end
