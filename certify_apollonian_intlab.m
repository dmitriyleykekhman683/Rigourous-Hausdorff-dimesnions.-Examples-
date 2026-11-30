function cert=certify_apollonian_intlab(mesh,tLower,tUpper,vLower,vUpper,config,opts)
%CERTIFY_APOLLONIAN_INTLAB Independent verified Apollonian dimension bracket.
% Initialize INTLAB with startintlab. Example after a candidate run:
%  cfg=struct('SystemMode','full','Ncut',100,'Delta','0.01', ...
%             'TailStrategy','cusps','ReferenceIDs',reference.cuspIDs);
%  cert=certify_apollonian_intlab(mesh2D,sl,su,l_vec,u_vec,cfg);
%  assert(cert.certified); infsup(cert.dimension)
%
% mesh is a triangulation or struct with p (N-by-2 double) and tri (NT-by-3
% double integer indices). Coordinates, numeric endpoints and vector entries
% denote EXACT stored binary64 values. Decimal endpoint strings denote exact
% decimals enclosed by INTLAB. Test vectors must be strictly positive.
%
% config (optional scalar struct):
% SystemMode='full' | 'finite12' | 'odd'; Ncut=100 (finite12 requires 2);
% Delta='0.01': an auxiliary exact-decimal disk-enlargement witness;
% TailStrategy='cusps' | 'global'; ReferenceIDs=[] (choose existing nodes).
% For cusps, supplied ReferenceIDs has three indices in outer-rotation order
% [1, exp(2*pi*i/3), exp(4*pi*i/3)]. For global, supply one reference index.
% Selection may be heuristic; all ACTUAL distances are verified independently.
%
% opts: ChunkSize=4096, Verbose=true, KeepResiduals=false.
% Supported modes are the exact systems in the paper, not rounded maps:
% phi_(k,n)=R_(2*pi*k/3) o f^n o R_((-1)^k*2*pi/3) o f,
% f(z)=((sqrt(3)-1)*z+1)/(sqrt(3)+1-z).
% Full uses k=1:6,n>=1; odd uses k=1,3,5,n>=1; finite12 uses k=1:6,n=1,2.
%
% Verifies geometry, diameter, analytic constants C0=49/C2=186, conformal
% and invariant neighborhoods, weighted tails, and the strict interval tests
% M(tLower)*vLower-(1+epsBar)*vLower>0,
% M(tUpper)*vUpper+C(tUpper)*vUpper-(1-epsBar)*vUpper<0.
% C is an admissible upper comparison matrix for the full eigenfunction;
% it is not asserted to bound the actual omitted operator on arbitrary v.
% epsBar >=62*exp(49*hUpper)*hUpper^2. No interval sparse matrix is stored.
% pointLocation only chooses an auxiliary convex combination. Verified P1
% Lipschitz bounds control its displacement from the exact branch image,
% including images on/near triangle edges. Convex mesh geometry is verified.
%
% Geometry/analytic failures throw. Inconclusive strict endpoint tests return
% cert.certified=false with diagnostics; dimension exists ONLY on success.
% Run certify_apollonian_intlab('selftest') before a production computation.
% These tests exercise the runtime, not a numerical dimension certificate.
% MATLAB/INTLAB execution was unavailable in the authoring environment.

try
    savedRound=getround;
    roundCleanup=onCleanup(@() setround(savedRound));
    setround(0); intval(1);
catch ME
    error('apollonianCert:INTLAB', ...
        'Initialize INTLAB with startintlab. Original error: %s',ME.message);
end
if nargin==1 && (ischar(mesh)||isstring(mesh)) && strcmpi(mesh,'selftest')
    cert=selftest_local(); return
end
narginchk(5,7);
if nargin<6 || isempty(config), config=struct; end
if nargin<7 || isempty(opts), opts=struct; end
opts=options_local(opts);
cfg=configuration_local(config);
if isa(mesh,'triangulation')
    P=mesh.Points; T=mesh.ConnectivityList;
elseif isstruct(mesh) && isscalar(mesh) && isfield(mesh,'p') && isfield(mesh,'tri')
    P=mesh.p; T=mesh.tri;
else
    error('apollonianCert:Input','Supply a triangulation or a struct with p/tri.');
end
validateattributes(P,{'double'},{'real','finite','2d'});
validateattributes(T,{'double'},{'real','finite','2d','integer','positive'});
if size(P,2)~=2 || size(T,2)~=3
    error('apollonianCert:Input','Expected two coordinates and three-node triangles.');
end
N=size(P,1);
vLower=vector_local(vLower,N,'vLower'); vUpper=vector_local(vUpper,N,'vUpper');
tL=endpoint_local(tLower); tU=endpoint_local(tUpper);
a=analytic_local(cfg.Delta);
if cfg.infinite, minParameter=intval(1)/2; else, minParameter=intval(0); end
if inf(tL)<=sup(minParameter) || sup(tL)>=inf(tU) || sup(tU)>2
    error('apollonianCert:Parameter', ...
        'Require tLower<tUpper<=2, and tLower>1/2 (infinite) or >0 (finite12).');
end
if opts.Verbose, fprintf('Verifying Apollonian mesh geometry and P1 gradients...\n'); end
[T,geometry]=geometry_local(P,T,intval(0),intval(0), ...
    a.innerRadius,a.extensionRadius,opts);
hBar=geometry.hUpper;
if hBar>inf(a.delta)
    error('apollonianCert:MeshTooCoarse','Verified hUpper must be <= Delta; refine the mesh.');
end
epsI=intval(62)*exp(49*intval(hBar))*intval(hBar)^2;
finite_interval_local(epsI); epsBar=sup(epsI);
if epsBar>=1
    error('apollonianCert:MeshTooCoarse','Verified interpolation error is not below one.');
end
DT=triangulation(T,P);
LLower=lipschitz_local(P,T,vLower,opts.ChunkSize);
LUpper=lipschitz_local(P,T,vUpper,opts.ChunkSize);
reference=references_local(P,cfg,a);
tail=tail_local(tU,hBar,reference,cfg,a);
if opts.Verbose
    fprintf('Verified hUpper=%.17g; interpolation error upper=%.17g.\n',hBar,epsBar);
    fprintf('Verifying lower endpoint (retained branches, no tail)...\n');
end
lower=endpoint_test_local(DT,P,T,vLower,tL,epsBar,LLower,+1,cfg,a,tail,opts);
if opts.Verbose, fprintf('Verifying upper endpoint including the infinite tail...\n'); end
upper=endpoint_test_local(DT,P,T,vUpper,tU,epsBar,LUpper,-1,cfg,a,tail,opts);
publicConfig=rmfield(cfg,{'families','infinite'});
publicConfig.ReferenceIDs=reference.nodeIDs;
cert=struct('verifier','certify_apollonian_intlab, version 1.0', ...
    'certified',lower.passed && upper.passed,'systemMode',cfg.SystemMode, ...
    'Ncut',cfg.Ncut,'configuration',publicConfig,'tLower',tL,'tUpper',tU, ...
    'geometry',geometry,'analytic',a,'reference',reference,'tail',tail, ...
    'interpolationErrorUpper',epsBar,'lower',lower,'upper',upper);
cert.inputInterpretation= ...
    'Mesh/vectors/numeric endpoints: exact binary64; map constants: exact algebraic; decimal strings: exact decimals.';
cert.matlabVersion=version;
if cert.certified
    cert.dimension=infsup(inf(tL),sup(tU));
    if opts.Verbose
        fprintf('CERTIFIED %s Apollonian dimension enclosure (INTLAB):\n',cfg.SystemMode);
        infsup(cert.dimension)
    end
elseif opts.Verbose
    fprintf('NOT CERTIFIED: widen the bracket or improve positive test vectors; inspect residual diagnostics.\n');
end
end

function cfg=configuration_local(x)
if ~isstruct(x)||~isscalar(x), error('apollonianCert:Input','config must be a scalar struct.'); end
allowed={'SystemMode','Ncut','Delta','TailStrategy','ReferenceIDs'};
if any(~ismember(fieldnames(x),allowed)), error('apollonianCert:Input','Unknown config field.'); end
hadNcut=isfield(x,'Ncut');
cfg=x;
if ~isfield(cfg,'SystemMode'), cfg.SystemMode='full'; end
if ~isfield(cfg,'Ncut'), cfg.Ncut=100; end
if ~isfield(cfg,'Delta'), cfg.Delta='0.01'; end
if ~isfield(cfg,'TailStrategy'), cfg.TailStrategy='cusps'; end
if ~isfield(cfg,'ReferenceIDs'), cfg.ReferenceIDs=[]; end
cfg.SystemMode=validatestring(cfg.SystemMode,{'full','finite12','odd'});
cfg.TailStrategy=validatestring(cfg.TailStrategy,{'cusps','global'});
validateattributes(cfg.Ncut,{'double'},{'scalar','finite','integer','positive','<',flintmax-1});
switch cfg.SystemMode
    case 'full'
        cfg.families=1:6; cfg.infinite=true;
    case 'odd'
        cfg.families=[1 3 5]; cfg.infinite=true;
    case 'finite12'
        if hadNcut && cfg.Ncut~=2
            error('apollonianCert:Input','finite12 requires Ncut=2.');
        end
        cfg.Ncut=2; cfg.families=1:6; cfg.infinite=false;
end
end

function a=analytic_local(deltaInput)
% Rebuild every nonbinary constant within INTLAB from exact integers.
% All inequalities are rechecked on the entire Delta enclosure, avoiding an
% unverified comparison of rounded decimal 0.01 with exact 1/100.
one=intval(1); lam=sqrt(intval(3)); delta=endpoint_local(deltaInput);
if inf(delta)<=0 || sup(delta)>=inf(lam)
    error('apollonianCert:Analytic','Require a positive enlargement below sqrt(3).');
end
R=one+delta; inner=one+delta/2;
den=(lam+1)^2-R^2;
if inf(den)<=0, error('apollonianCert:Analytic','The f disk-image denominator is unverified.'); end
b=(lam+1+(lam-1)*R^2)/den;
r=3*R/den;
F=3/(lam-delta)^2;
q=1+b/2-r;
Ldisk=sqrt((1+b/2)^2+3*b^2/4)-r;
if inf(q)<=0 || inf(Ldisk)<=0
    error('apollonianCert:Analytic','The rotated disk separation is unverified.');
end
contraction=3*F/(q+lam)^2;
K=3*F/Ldisk^2;
if sup(contraction)>=1/2 || sup(K)>=4
    error('apollonianCert:Analytic','Cannot verify contraction <1/2 and omitted derivative <4/n^2.');
end
% The exact f disk-image identity b0+r0=1 proves f(D) subset D;
% exact rotations -1/2 +/- i*sqrt(3)/2 preserve D. Together with the
% verified contraction, radial projection proves phi(D_delta) subset D_inner.
% Recheck the paper's common W=B(0,1+sqrt(3)) circle-separation argument.
% For n>=1 the second center's x-coordinate increases by (n-1)/lambda,
% away from the negative first center; radii/y-coordinate stay fixed.
% Hence checking the n=1 separation proves it for every n>=1.
c1=-one/(lam*(2+lam));
c2x=(1+lam)/(2*lam)+one/lam; c2y=(lam+1)/2;
r1=(1+lam)/(lam*(2+lam)); r2=(lam+1)/lam;
neighborGap=sqrt((c2x-c1)^2+c2y^2)-(r1+r2);
if inf(neighborGap)<=0
    error('apollonianCert:Analytic','The common conformal-neighborhood separation is unverified.');
end
u=intval(3)/10; s=intval(31)/100;
if sup(u)>=inf(s) || sup(s)>=inf(sqrt(intval(2))-1)
    error('apollonianCert:Analytic','Invalid derivative-bound parameters.');
end
eta=lam-delta; c=one/(1-s*(2+s)); factor=exp(2*log(c));
grad=2*factor/(u*eta); second=4*factor/(u*eta)^2;
if sup(grad)>=49 || sup(second)>=186
    error('apollonianCert:Analytic','Cannot verify C0=49 and C2=186 for this Delta.');
end
a=struct('lambda',lam,'delta',delta,'innerRadius',inner,'extensionRadius',R, ...
    'conformalRadius',1+lam,'extensionMargin',eta,'diskImageCenter',b, ...
    'diskImageRadius',r,'firstDerivativeUpper',sup(F), ...
    'rotatedRealGapLower',inf(q),'contractionUpper',sup(contraction), ...
    'tailConstantUpper',sup(K),'commonNeighborhoodGapLower',inf(neighborGap), ...
    'gradientUpper',sup(grad),'secondDerivativeUpper',sup(second), ...
    'C0',49,'C2',186,'unitDiskInvariance','exact Mobius disk-image identity and exact unit rotations');
end

function ref=references_local(P,cfg,a)
N=size(P,1);
ids=cfg.ReferenceIDs;
if ~isempty(ids)
    validateattributes(ids,{'double'},{'vector','real','finite','integer','positive','<=',N});
    ids=ids(:);
end
if strcmp(cfg.TailStrategy,'global')
    if isempty(ids), [~,ids]=min(sum(P.^2,2)); end
    if numel(ids)~=1, error('apollonianCert:Input','Global tail needs one reference node index.'); end
    distance=sqrt(intval(P(ids,1)).^2+intval(P(ids,2)).^2);
else
    targetX=intval([1;-1/2;-1/2]); targetY=[intval(0);a.lambda/2;-a.lambda/2];
    if isempty(ids)
        ids=zeros(3,1);
        for j=1:3
            [~,ids(j)]=min((P(:,1)-mid(targetX(j))).^2+(P(:,2)-mid(targetY(j))).^2);
        end
    end
    if numel(ids)~=3, error('apollonianCert:Input','Cusp tail needs three reference indices.'); end
    distance=sqrt((intval(P(ids,1))-targetX).^2+(intval(P(ids,2))-targetY).^2);
end
finite_interval_local(distance);
ref=struct('strategy',cfg.TailStrategy,'nodeIDs',ids,'nodes',P(ids,:), ...
    'distanceUpper',sup(distance));
end

function tail=tail_local(t,hBar,ref,cfg,a)
tail=struct('strategy',cfg.TailStrategy,'nodeIDs',[], ...
    'coefficientNumeratorUpper',[],'weightUpper',0,'familyCounts',[], ...
    'proximityUpper',0,'referenceDistanceUpper',ref.distanceUpper);
if ~cfg.infinite, return; end
if inf(t)<=1/2, error('apollonianCert:Parameter','The tail requires t>1/2.'); end
cut=intval(cfg.Ncut);
betaOne=exp(t*log(intval(4))+(1-2*t)*log(cut))/(2*t-1);
finite_interval_local(betaOne);
tail.weightUpper=sup(numel(cfg.families)*betaOne);
if strcmp(cfg.TailStrategy,'global')
    counts=numel(cfg.families);
    coefficient=counts*betaOne*exp(49*(a.extensionRadius+intval(ref.distanceUpper)));
else
    counts=accumarray(mod(cfg.families(:),3)+1,1,[3 1]);
    proximity=a.lambda/(cut+1);
    coefficient=intval(counts).*betaOne.*exp(49*(intval(hBar)+proximity ...
        +intval(ref.distanceUpper)));
    tail.proximityUpper=sup(proximity);
end
finite_interval_local(coefficient);
tail.nodeIDs=ref.nodeIDs;
tail.coefficientNumeratorUpper=sup(coefficient);
tail.familyCounts=counts;
end

function result=endpoint_test_local(DT,P,T,v,t,epsBar,L,kind,cfg,a,tail,opts)
N=size(P,1); vrange=[min(v),max(v)];
minResidual=Inf; maxResidual=-Inf; minRatio=Inf; maxRatio=-Inf; badRows=[];
if opts.KeepResiduals, resLo=zeros(N,1); resHi=resLo; end
tailProduct=intval(0);
if kind==-1
    for j=1:numel(tail.nodeIDs)
        tailProduct=tailProduct+intval(tail.coefficientNumeratorUpper(j))*intval(v(tail.nodeIDs(j)));
    end
end
for first=1:opts.ChunkSize:N
    ids=first:min(first+opts.ChunkSize-1,N);
    x=intval(P(ids,1)); y=intval(P(ids,2));
    [fx,fy,D1]=f_local(x,y,a.lambda);
    product=intval(zeros(numel(ids),1));
    for n=1:cfg.Ncut
        for signInner=[-1 1]
            members=cfg.families((-1).^cfg.families==signInner);
            if isempty(members), continue; end
            wx=-fx/2-signInner*a.lambda.*fy/2;
            wy=signInner*a.lambda.*fx/2-fy/2;
            [bx,by,D2]=iterate_local(wx,wy,n,a.lambda);
            weight=exp(t.*log(D1.*D2));
            finite_interval_local(weight);
            for k=members(:).'
                [qx,qy]=rotate_outer_local(bx,by,k,a.lambda);
                imageRadius=sqrt(qx.^2+qy.^2);
                finite_interval_local(imageRadius);
                if any(sup(imageRadius)>=inf(a.innerRadius))
                    error('apollonianCert:Image','An exact branch image was not verified inside the inner disk.');
                end
                [cellId,bc]=pointLocation(DT,[mid(qx),mid(qy)]);
                if any(~isfinite(cellId)) || any(~isfinite(bc(:))) || ...
                    any(cellId<1 | cellId>size(T,1) | cellId~=fix(cellId))
                    error('apollonianCert:PointLocation','Could not choose a valid auxiliary triangle.');
                end
                nodes=T(cellId,:);
                value=p1_value_local(P,nodes,bc,v,0,qx,qy,L,vrange);
                product=product+weight.*value;
            end
        end
    end
    if kind==1
        denominator=(intval(1)+intval(epsBar)).*intval(v(ids));
    else
        product=product+tailProduct;
        denominator=(intval(1)-intval(epsBar)).*intval(v(ids));
    end
    residual=product-denominator; ratio=product./denominator;
    finite_interval_local(residual); finite_interval_local(ratio);
    lo=inf(residual); hi=sup(residual);
    minResidual=min(minResidual,min(lo)); maxResidual=max(maxResidual,max(hi));
    minRatio=min(minRatio,min(inf(ratio))); maxRatio=max(maxRatio,max(sup(ratio)));
    if kind==1, failed=lo<=0; else, failed=hi>=0; end
    if numel(badRows)<20
        more=ids(failed); badRows=[badRows,reshape(more,1,[])]; %#ok<AGROW>
        badRows=badRows(1:min(20,numel(badRows)));
    end
    if opts.KeepResiduals, resLo(ids)=lo; resHi(ids)=hi; end
end
if kind==1, passed=minResidual>0; else, passed=maxResidual<0; end
result=struct('passed',passed,'minimumResidualLower',minResidual, ...
    'maximumResidualUpper',maxResidual,'minimumRatioLower',minRatio, ...
    'maximumRatioUpper',maxRatio,'testFunctionLipschitzUpper',L, ...
    'firstInconclusiveRows',badRows,'tailProductUpper',sup(tailProduct));
if opts.KeepResiduals, result.residual=infsup(resLo,resHi); end
end

function [fx,fy,D]=f_local(x,y,lam)
den=(lam+1-x).^2+y.^2;
finite_interval_local(den);
if any(inf(den)<=0), error('apollonianCert:Derivative','The f denominator may vanish.'); end
fx=(((lam-1).*x+1).*(lam+1-x)-(lam-1).*y.^2)./den;
fy=3*y./den; D=3./den;
finite_interval_local(fx); finite_interval_local(fy); finite_interval_local(D);
end

function [bx,by,D]=iterate_local(wx,wy,n,lam)
ux=1-wx; uy=-wy; dx=lam+n*ux; dy=n*uy;
den=dx.^2+dy.^2;
finite_interval_local(den);
if any(inf(den)<=0), error('apollonianCert:Derivative','The f^n denominator may vanish.'); end
bx=1-lam*(ux.*dx+uy.*dy)./den;
% Exact simplification using lambda^2=3 avoids cancellation in the imaginary part.
by=3*wy./den;
D=3./den;
finite_interval_local(bx); finite_interval_local(by); finite_interval_local(D);
end

function [qx,qy]=rotate_outer_local(bx,by,k,lam)
j=mod(k,3);
if j==0
    qx=bx; qy=by;
elseif j==1
    qx=-bx/2-lam.*by/2; qy=lam.*bx/2-by/2;
else
    qx=-bx/2+lam.*by/2; qy=-lam.*bx/2-by/2;
end
finite_interval_local(qx); finite_interval_local(qy);
end
function opts=options_local(opts)
if ~isstruct(opts) || ~isscalar(opts)
    error('apollonianCert:Input','opts must be a scalar struct.');
end
allowed={'ChunkSize','Verbose','KeepResiduals'};
if any(~ismember(fieldnames(opts),allowed))
    error('apollonianCert:Input','Unknown option.');
end
if ~isfield(opts,'ChunkSize'), opts.ChunkSize=4096; end
if ~isfield(opts,'Verbose'), opts.Verbose=true; end
if ~isfield(opts,'KeepResiduals'), opts.KeepResiduals=false; end
validateattributes(opts.ChunkSize,{'double'},{'scalar','integer','positive','finite'});
validateattributes(opts.Verbose,{'logical'},{'scalar'});
validateattributes(opts.KeepResiduals,{'logical'},{'scalar'});
end

function v=vector_local(v,N,name)
validateattributes(v,{'double'},{'vector','real','finite','positive','numel',N}, ...
    mfilename,name);
v=full(v(:)); % Freeze the supplied double values; no normalization here.
end

function t=endpoint_local(x)
if isstring(x) && isscalar(x), x=char(x); end
if ischar(x) && isrow(x)
    x=strtrim(x);
    if isempty(regexp(x,'^[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?$','once'))
        error('apollonianCert:Input','An endpoint must be one decimal number.');
    end
    t=intval(x);
elseif isa(x,'double') && isscalar(x) && isreal(x) && isfinite(x)
    t=intval(x);
else
    error('apollonianCert:Input','Endpoints must be scalar doubles or decimal strings.');
end
finite_interval_local(t);
end

function [T,g]=geometry_local(P,T,cx,cy,radius,Sradius,opts)
% Positively oriented triangles form a planar 2-chain. Internal directed
% edges must cancel exactly and the remaining boundary must be one strictly
% convex CCW cycle. Winding numbers then force multiplicity one inside
% that polygon and zero outside: no overlaps/gaps/crossing/hanging edges.
N=size(P,1); NT=size(T,1);
if N<3 || NT<1 || any(T(:)>N) || ...
        any(T(:,1)==T(:,2) | T(:,2)==T(:,3) | T(:,3)==T(:,1)) || ...
        size(unique(P,'rows'),1)~=N || numel(unique(T(:)))~=N || ...
        N+3*NT>=flintmax
    error('apollonianCert:Geometry','Invalid vertex or triangle list.');
end
hBar=0; areaLower=Inf;
for first=1:opts.ChunkSize:NT
    ids=first:min(first+opts.ChunkSize-1,NT);
    [ax,ay,bx,by,detI]=triangle_data_local(P,T(ids,:));
    finite_interval_local(detI);
    pos=inf(detI)>0; neg=sup(detI)<0;
    if any(~(pos|neg))
        error('apollonianCert:Geometry','A triangle orientation is unverified.');
    end
    swap=ids(neg);
    T(swap,[2,3])=T(swap,[3,2]);
    areaLower=min(areaLower,min(inf(abs(detI))));
    lengths=[sqrt(ax.^2+ay.^2);sqrt(bx.^2+by.^2); ...
        sqrt((ax-bx).^2+(ay-by).^2)];
    finite_interval_local(lengths);
    hBar=max(hBar,max(sup(lengths)));
end

directed=[T(:,[1,2]);T(:,[2,3]);T(:,[3,1])];
[edges,~,which]=unique(sort(directed,2),'rows');
counts=accumarray(which,1,[size(edges,1),1]);
signs=2*(directed(:,1)<directed(:,2))-1;
balance=accumarray(which,signs,[size(edges,1),1]);
if any(counts>2) || any(balance(counts==2)~=0) || N-size(edges,1)+NT~=1
    error('apollonianCert:Geometry','Invalid/nonmanifold triangle complex.');
end
boundary=directed(counts(which)==1,:);
clear directed edges which counts signs balance
NB=size(boundary,1);
outdegree=accumarray(boundary(:,1),1,[N,1]);
indegree=accumarray(boundary(:,2),1,[N,1]);
boundaryNodes=find(outdegree|indegree);
if NB<3 || any(outdegree(boundaryNodes)~=1) || any(indegree(boundaryNodes)~=1)
    error('apollonianCert:Geometry','Boundary vertices must have degree two.');
end
successor=zeros(N,1); successor(boundary(:,1))=boundary(:,2);
cycle=zeros(NB,1); seen=false(N,1); j=boundary(1,1);
for k=1:NB
    if j==0 || seen(j)
        error('apollonianCert:Geometry','Boundary is not a single cycle.');
    end
    cycle(k)=j; seen(j)=true; j=successor(j);
end
if j~=cycle(1) || sum(seen)~=numel(boundaryNodes)
    error('apollonianCert:Geometry','Boundary is not a single closed cycle.');
end
clear successor seen outdegree indegree boundaryNodes

% Every other boundary vertex must be STRICTLY to the left of each edge.
% Local-turn tests alone would not exclude a self-intersecting star polygon.
Q=P(cycle,:);
for k=1:NB
    next=mod(k,NB)+1;
    ex=intval(Q(next,1))-intval(Q(k,1));
    ey=intval(Q(next,2))-intval(Q(k,2));
    for first=1:opts.ChunkSize:NB
        ids=first:min(first+opts.ChunkSize-1,NB);
        ids(ids==k | ids==next)=[];
        if isempty(ids), continue; end
        dx=intval(Q(ids,1))-intval(Q(k,1));
        dy=intval(Q(ids,2))-intval(Q(k,2));
        side=ex.*dy-ey.*dx;
        finite_interval_local(side);
        if any(inf(side)<=0)
            error('apollonianCert:Geometry','Strict global boundary convexity unverified.');
        end
    end
end

% Convexity of S_i makes vertex tests sufficient for the outer inclusion.
outerUpper=0;
for first=1:opts.ChunkSize:N
    ids=first:min(first+opts.ChunkSize-1,N);
    dx=intval(P(ids,1))-cx; dy=intval(P(ids,2))-cy;
    norm2=dx.^2+dy.^2;
    margin=Sradius^2-norm2;
    finite_interval_local(margin);
    if any(inf(margin)<0)
        error('apollonianCert:Geometry','Could not prove X_i^h subset S_i.');
    end
    outerUpper=max(outerUpper,max(sup(sqrt(norm2))));
end

% For each directed CCW boundary edge A->B, the entire EXACT disk is in
% its left half-plane if cross(A-c_i,B-c_i)>r*|B-A|.
distanceLower=Inf;
for first=1:opts.ChunkSize:NB
    ids=first:min(first+opts.ChunkSize-1,NB);
    A=P(boundary(ids,1),:); B=P(boundary(ids,2),:);
    ax=intval(A(:,1))-cx; ay=intval(A(:,2))-cy;
    bx=intval(B(:,1))-cx; by=intval(B(:,2))-cy;
    ex=intval(B(:,1))-intval(A(:,1));
    ey=intval(B(:,2))-intval(A(:,2));
    len=sqrt(ex.^2+ey.^2); cross=ax.*by-ay.*bx;
    margin=cross-radius.*len;
    finite_interval_local(margin);
    if any(inf(margin)<=0)
        error('apollonianCert:Geometry','Could not prove B_i subset X_i^h.');
    end
    distanceLower=min(distanceLower,min(inf(cross./len)));
end
g=struct('verified',true,'nodeCount',N,'triangleCount',NT, ...
    'boundaryEdgeCount',NB,'hUpper',hBar, ...
    'minimumDoubledTriangleAreaLower',areaLower, ...
    'boundaryDistanceLower',distanceLower,'outerRadiusUpper',outerUpper);
end

function [ax,ay,bx,by,d]=triangle_data_local(P,T)
ax=intval(P(T(:,2),1))-intval(P(T(:,1),1));
ay=intval(P(T(:,2),2))-intval(P(T(:,1),2));
bx=intval(P(T(:,3),1))-intval(P(T(:,1),1));
by=intval(P(T(:,3),2))-intval(P(T(:,1),2));
d=ax.*by-ay.*bx;
end

function L=lipschitz_local(P,T,v,chunk)
L=0;
for first=1:chunk:size(T,1)
    ids=first:min(first+chunk-1,size(T,1));
    S=T(ids,:);
    [ax,ay,bx,by,d]=triangle_data_local(P,S);
    if any(inf(d)<=0)
        error('apollonianCert:Geometry','The oriented determinant must be positive.');
    end
    dv2=intval(v(S(:,2)))-intval(v(S(:,1)));
    dv3=intval(v(S(:,3)))-intval(v(S(:,1)));
    gx=(dv2.*by-ay.*dv3)./d;
    gy=(ax.*dv3-dv2.*bx)./d;
    G=sqrt(gx.^2+gy.^2);
    finite_interval_local(G);
    L=max(L,max(sup(G)));
end
end

function value=p1_value_local(P,nodes,bc,v,offset,qx,qy,L,vrange)
% bc only chooses an auxiliary exact convex combination, not coordinates
% asserted to belong to the exact image. Clipping HERE is therefore safe.
b=max(bc,0);
den=intval(b(:,1))+intval(b(:,2))+intval(b(:,3));
if any(inf(den)<=0)
    error('apollonianCert:PointLocation','Auxiliary weights have zero total.');
end
q0x=intval(zeros(size(nodes,1),1)); q0y=q0x; v0=q0x;
for k=1:3
    bk=intval(b(:,k));
    q0x=q0x+bk.*intval(P(nodes(:,k),1));
    q0y=q0y+bk.*intval(P(nodes(:,k),2));
    v0=v0+bk.*intval(v(offset+nodes(:,k)));
end
q0x=q0x./den; q0y=q0y./den; v0=v0./den;
distance=sqrt((qx-q0x).^2+(qy-q0y).^2);
correction=intval(L).*distance;
finite_interval_local(correction);
radius=sup(correction);
value=v0+infsup(-radius,radius);
lo=max(inf(value),vrange(1)); hi=min(sup(value),vrange(2));
if any(lo>hi)
    error('apollonianCert:Internal','Inconsistent P1 value enclosures.');
end
value=infsup(lo,hi);
finite_interval_local(value);
end

function finite_interval_local(x)
lo=inf(x); hi=sup(x);
if ~isreal(lo) || ~isreal(hi) || any(~isfinite(lo(:))) || ...
        any(~isfinite(hi(:))) || any(lo(:)>hi(:))
    error('apollonianCert:Interval','An interval is invalid or unbounded.');
end
end


function report=selftest_local()
% Coarse fans test the runtime, geometry and product logic. Their large
% radial diameters are NOT valid for a production dimension certificate.
opts=options_local(struct('Verbose',false));
cfg=configuration_local(struct('SystemMode','finite12','Ncut',2));
a=analytic_local('0.01'); n=64; angle=(0:n-1)'*(2*pi/n);
P=[0 0;(403/400)*[cos(angle),sin(angle)]];
T=[ones(n,1),(2:n+1)',[3:n+1,2]'];
T(1:2:end,[2 3])=T(1:2:end,[3 2]);
[T,g]=geometry_local(P,T,intval(0),intval(0),a.innerRadius,a.extensionRadius,opts);
assert(g.verified && g.boundaryDistanceLower>sup(a.innerRadius));
DT=triangulation(T,P);
v=ones(size(P,1),1); L=lipschitz_local(P,T,v,opts.ChunkSize);
qx=midrad(1/16,1e-12); qy=midrad(0,1e-12);
[cellId,bc]=pointLocation(DT,[mid(qx),mid(qy)]);
value=p1_value_local(P,T(cellId,:),bc,v,0,qx,qy,L,[1 1]);
assert(inf(value)<=1 && sup(value)>=1);
v=3+P(:,1); L=lipschitz_local(P,T,v,opts.ChunkSize);
value=p1_value_local(P,T(cellId,:),bc,v,0,qx,qy,L,[min(v) max(v)]);
assert(inf(value)<=inf(3+qx) && sup(value)>=sup(3+qx));
% A deliberately wrong auxiliary triangle still gives a valid enclosure.
value=p1_value_local(P,T(20,:),[-1 1 1],v,0,qx,qy,L,[min(v) max(v)]);
assert(inf(value)<=inf(3+qx) && sup(value)>=sup(3+qx));
for k=1:6
    [fx,fy,D1]=f_local(intval(1)/4,intval(1)/8,a.lambda);
    signInner=(-1)^k;
    wx=-fx/2-signInner*a.lambda.*fy/2;
    wy=signInner*a.lambda.*fx/2-fy/2;
    for nn=[1 2 100]
        [bx,by,D2]=iterate_local(wx,wy,nn,a.lambda);
        [X,Y]=rotate_outer_local(bx,by,k,a.lambda);
        assert(inf(D1*D2)>0 && sup(D1*D2)<1/2);
        assert(sup(sqrt((bx-1).^2+by.^2))<inf(a.lambda/nn));
        assert(sup(sqrt(X.^2+Y.^2))<inf(a.innerRadius));
    end
end
% Verify both strict-test directions and deliberately inconclusive outcomes.
% epsBar=0 ONLY exercises product logic on this coarse mesh, not interpolation.
v=ones(size(P,1),1); ref=references_local(P,cfg,a);
tail=tail_local(intval(2),g.hUpper,ref,cfg,a);
assert(isempty(tail.nodeIDs));
low=endpoint_test_local(DT,P,T,v,intval(0),0,0,+1,cfg,a,tail,opts);
up=endpoint_test_local(DT,P,T,v,intval(2),0,0,-1,cfg,a,tail,opts);
badlow=endpoint_test_local(DT,P,T,v,intval(2),0,0,+1,cfg,a,tail,opts);
badup=endpoint_test_local(DT,P,T,v,intval(0),0,0,-1,cfg,a,tail,opts);
assert(low.passed && up.passed && ~badlow.passed && ~badup.passed);
fullCfg=configuration_local(struct('SystemMode','full','Ncut',100));
oddCfg=configuration_local(struct('SystemMode','odd','Ncut',100));
fullRef=references_local(P,fullCfg,a); oddRef=references_local(P,oddCfg,a);
fullTail=tail_local(intval(13)/10,g.hUpper,fullRef,fullCfg,a);
oddTail=tail_local(intval(13)/10,g.hUpper,oddRef,oddCfg,a);
assert(isequal(fullTail.familyCounts,[2;2;2]) && isequal(oddTail.familyCounts,[1;1;1]));
assert(all(fullTail.coefficientNumeratorUpper>=oddTail.coefficientNumeratorUpper));
% Corrupted geometry, invalid parameter ranges and invalid witness constants.
expect_failure_local(@() geometry_local(P*.99,T,intval(0),intval(0), ...
    a.innerRadius,a.extensionRadius,opts),'apollonianCert:Geometry');
expect_failure_local(@() geometry_local(P*1.02,T,intval(0),intval(0), ...
    a.innerRadius,a.extensionRadius,opts),'apollonianCert:Geometry');
expect_failure_local(@() geometry_local(P,[T;T(1,:)],intval(0),intval(0), ...
    a.innerRadius,a.extensionRadius,opts),'apollonianCert:Geometry');
expect_failure_local(@() analytic_local('0.1'),'apollonianCert:Analytic');
expect_failure_local(@() certify_apollonian_intlab(struct('p',P,'tri',T), ...
    '0.5','1.4',v,v,struct('SystemMode','full','Ncut',100),opts), ...
    'apollonianCert:Parameter');
endpoint_local('1.3'); endpoint_local(1.3);
fprintf('Apollonian INTLAB self-tests passed; no dimension endpoint was certified.\n');
report=struct('selftestsPassed',true,'dimensionCertified',false);
end

function expect_failure_local(f,id)
failed=false;
try
    f();
catch ME
    if ~strcmp(ME.identifier,id), rethrow(ME); end
    failed=true;
end
assert(failed,'An invalid input was incorrectly accepted.');
end
