function cert=certify_cf2d_intlab(mesh,tLower,tUpper,vLower,vUpper,config,opts)
%CERTIFY_CF2D_INTLAB Independent INTLAB certificate for 2D continued fractions.
% Run startintlab first. mesh is a triangulation or struct with p/tri.
% cert=certify_cf2d_intlab(mesh2D,sl,su,l_vec,u_vec, ...
%   struct('SystemMode','lattice','R',50,'TailStrategy','cutoff'));
% A dimension enclosure exists ONLY if cert.certified is true.
%
% Exact maps: phi_(m,n)(x,y)=(x+m,y+n)/((x+m)^2+(y+n)^2).
% Modes: 'four', 'lattice', 'gaussian_primes'. Infinite modes retain |e|<R+2.
% R is an integer >=1; TailStrategy='cutoff' (default) or 'paper'.
% No provided alphabet, nominal h, floating cache, or eigs result is trusted.
% Mesh/vector doubles are frozen EXACT binary64 values. Endpoints may also
% be decimal strings, enclosed as exact decimals by INTLAB.
% Options: ChunkSize=4096, Verbose=true, KeepResiduals=false.
%
% The one-step operator and two-step CIFS have the same leading positive
% eigenfunction and spectral-radius-one criterion (paper Section 6.1).
% This checker uses the GLOBAL maximum triangle error epsBar in both matrix
% comparisons. Use the accompanying certified driver to generate candidates
% with that convention; old local-error candidates may be inconclusive.
% Proves M(tL)vL/(1+epsBar)>vL and
% M(tU)vU/(1-epsBar)+T(tU,R)*vU(origin)*1<vU, with outward rounding.
% The added tail column is a spectral comparison on the exact eigenfunction,
% not an upper bound for the omitted operator on arbitrary test functions.
% All interval calculations run serially; pointLocation is only a heuristic
% choice of an auxiliary convex combination, corrected by a verified global
% P1 Lipschitz bound. Gaussian-prime tests use exact uint64 arithmetic.
% Run certify_cf2d_intlab('selftest') before production use.
% Version 1.1: sharper Mobius gradient/Hessian bounds, 1/6 interpolation
% factor, and corresponding tail and self-test updates. C2 in analytic
% metadata is retained as a legacy alias for the Hessian operator bound.
% Bounds are rebuilt in interval arithmetic; saved candidate constants
% are never trusted. MATLAB/INTLAB execution was unavailable here.

try
    savedRound=getround;
    roundCleanup=onCleanup(@() setround(savedRound)); 
    setround(0); intval(1);
catch ME
    error('cf2dCert:INTLAB','Initialize INTLAB with startintlab. Original error: %s',ME.message);
end
if nargin==1 && (ischar(mesh)||isstring(mesh)) && strcmpi(mesh,'selftest')
    cert=selftest_local(); return
end
narginchk(5,7);
if nargin<6 || isempty(config), config=struct; end
if nargin<7 || isempty(opts), opts=struct; end
opts=options_local(opts); cfg=configuration_local(config);
if isa(mesh,'triangulation')
    P=mesh.Points; T=mesh.ConnectivityList;
elseif isstruct(mesh) && isscalar(mesh) && isfield(mesh,'p') && isfield(mesh,'tri')
    P=mesh.p; T=mesh.tri;
else
    error('cf2dCert:Input','Supply a triangulation or a struct with p/tri.');
end
validateattributes(P,{'double'},{'real','finite','2d'});
validateattributes(T,{'double'},{'real','finite','2d','integer','positive'});
if size(P,2)~=2 || size(T,2)~=3
    error('cf2dCert:Input','Expected two coordinates and three-node triangles.');
end
N=size(P,1);
vLower=vector_local(vLower,N,'vLower'); vUpper=vector_local(vUpper,N,'vUpper');
tL=endpoint_local(tLower); tU=endpoint_local(tUpper);
minParameter=0; if cfg.infinite, minParameter=1; end
if inf(tL)<=minParameter || sup(tL)>=inf(tU) || sup(tU)>2
    error('cf2dCert:Parameter','Require 0<tLower<tUpper<=2 (four) or 1<tLower<tUpper<=2 (infinite).');
end
a=analytic_local();
if opts.Verbose, fprintf('INTLAB: verifying mesh, including flat boundary and exact origin...\n'); end
[T,g]=geometry_local(P,T,intval(1)/2,intval(0),intval(1)/2,a.extensionRadius,opts);

epsI=interpolation_bound_local(intval(g.hUpper),a);
finite_interval_local(epsI); epsBar=sup(epsI);
if epsBar>=1, error('cf2dCert:MeshTooCoarse','Verified interpolation error must be below one.'); end
origin=find(P(:,1)==0 & P(:,2)==0);
if numel(origin)~=1, error('cf2dCert:Geometry','The frozen mesh must contain exactly one zero vertex.'); end
if opts.Verbose, fprintf('INTLAB: independently rebuilding the exact %s alphabet...\n',cfg.SystemMode); end
alphabet=alphabet_local(cfg);
DT=triangulation(T,P);
LLower=lipschitz_local(P,T,vLower,opts.ChunkSize);
LUpper=lipschitz_local(P,T,vUpper,opts.ChunkSize);
tail=tail_local(tU,cfg,a,origin);
if opts.Verbose
    fprintf('Verified hUpper=%.17g; global interpolation error upper=%.17g.\n',g.hUpper,epsBar);
    fprintf('Verified retained alphabet: %d branches. Testing lower endpoint...\n',size(alphabet,1));
end
lower=endpoint_test_local(DT,P,T,vLower,tL,epsBar,LLower,+1,alphabet,tail,opts);
if opts.Verbose, fprintf('INTLAB: testing upper endpoint with verified tail...\n'); end
upper=endpoint_test_local(DT,P,T,vUpper,tU,epsBar,LUpper,-1,alphabet,tail,opts);
publicConfig=rmfield(cfg,'infinite');
cert=struct('verifier','certify_cf2d_intlab version 1.1 (Mobius Hessian bounds)', ...
    'certified',lower.passed && upper.passed,'configuration',publicConfig, ...
    'systemMode',cfg.SystemMode,'R',cfg.R,'tLower',tL,'tUpper',tU, ...
    'geometry',g,'analytic',a,'alphabet',alphabet,'originID',origin, ...
    'interpolationConvention','global maximum triangle error', ...
    'interpolationErrorUpper',epsBar,'tail',tail,'lower',lower,'upper',upper);
cert.inputInterpretation='Coordinates/vectors/numeric endpoints are exact binary64; decimal strings denote exact decimals.';
cert.matlabVersion=version;
if cert.certified
    cert.dimension=infsup(inf(tL),sup(tU));
    if opts.Verbose, fprintf('CERTIFIED %s continued-fraction dimension enclosure:\n',cfg.SystemMode); infsup(cert.dimension); end
elseif opts.Verbose
    fprintf('NOT CERTIFIED. Inspect cert.lower/upper; widen endpoints or improve the positive vectors.\n');
end
end

function cfg=configuration_local(x)
if ~isstruct(x)||~isscalar(x), error('cf2dCert:Input','config must be a scalar struct.'); end
allowed={'SystemMode','R','TailStrategy'};
if any(~ismember(fieldnames(x),allowed)), error('cf2dCert:Input','Unknown configuration field.'); end
cfg=x;
if ~isfield(cfg,'SystemMode'), cfg.SystemMode='four'; end
if ~isfield(cfg,'R'), cfg.R=100; end
if ~isfield(cfg,'TailStrategy'), cfg.TailStrategy='cutoff'; end
cfg.SystemMode=validatestring(cfg.SystemMode,{'four','lattice','gaussian_primes'});
cfg.TailStrategy=validatestring(cfg.TailStrategy,{'cutoff','paper'});
% 2*(R+2)^2 < 2^53 ensures all candidate integer norm calculations are exact
% in binary64; uint64 division/remainder in the primality test is exact.
validateattributes(cfg.R,{'double'},{'scalar','finite','integer','>=',1,'<=',2^20-2});
cfg.infinite=~strcmp(cfg.SystemMode,'four');
end

function e=interpolation_bound_local(h,a)
% C_H is an OPERATOR-norm bound: the 2D simplex factor is 1/6, not 1/3.
h=intval(h);
finite_interval_local(h);
if inf(h)<0, error('cf2dCert:Input','Negative mesh diameter.'); end
e=(a.hessianOperatorBound/6)*exp(a.gradientBound*h)*h^2;
finite_interval_local(e);
end

function a=analytic_local()
one=intval(1); epsilon=one/100;
deltaW=intval(99)/100;
extensionRadius=one/2+epsilon;
WRadius=one/2+deltaW;
eta=WRadius-extensionRadius;
poleMargin=one-deltaW;
if inf(poleMargin)<=0 || inf(eta)<=0
    error('cf2dCert:Analytic','Conformal-neighborhood margin is unverified.');
end
% For z in W, z1>-deltaW. Thus z1+b1>poleMargin>0, phi_b(z) has
% positive first coordinate, and phi_a(phi_b(z)) lies in Int(X). Neither
% inversion meets its pole. This proves the common W for EVERY a,b in E.
% On X, |a|*|z+b+a/|a|^2| >= |a|+1/|a| >=2, hence the two-step
% derivative norm is <=1/4. Distinct integer translates of Int(X) are
% disjoint; inversion is injective. Therefore both one/two-step OSC hold.
% For x in Xh with x1>=0, |phi_e(x)-(.5,0)|^2=
% 1/4+(1-x1-e1)/|x+e|^2 <=1/4. This proves one-step mesh invariance.
% Every two-step word is Mobius and has either constant derivative weight
% or lambda^t*|x-a_word|^(-2*t), with a_word outside W. Thus |x-a_word|>=eta
% on S. Direct differentiation gives gradient/rho <= 2*t/eta and
% ||Hessian||_op/rho <= 2*t*(2*t+1)/eta^2. Positive Cesaro sums and their
% locally convergent analytic limits preserve these inequalities.
% The cap 2 covers EVERY supported trial parameter, not just the dimension.
tcap=intval(2);
grad=2*tcap/eta;
second=2*tcap*(2*tcap+1)/eta^2;
finite_interval_local(grad); finite_interval_local(second);
% Shell counts use unit squares: 2*pi*(1+sqrt(2))*(k+1) is an upper
% bound for the entire lattice shell, hence also its positive-real subset.
Clat=8*atan(intval(1))*(1+sqrt(intval(2)));
finite_interval_local(Clat);
a=struct('epsilon',epsilon,'extensionRadius',extensionRadius, ...
    'conformalRadius',WRadius,'extensionMargin',eta, ...
    'firstPoleMarginLower',inf(poleMargin),'twoStepDerivativeUpper',1/4, ...
    'gradientUpper',sup(grad),'secondDerivativeUpper',sup(second), ...
    'C0',sup(grad),'C2',sup(second),'CH',sup(second), ...
    'gradientBound',grad,'hessianOperatorBound',second, ...
    'hessianOperatorUpper',sup(second),'parameterCap',2, ...
    'derivativeBoundConvention','Mobius gradient and Hessian operator norm', ...
    'latticeShellConstant',Clat, ...
    'invariance','exact inversion disk identity; integer first coordinates >=1', ...
    'openSetCondition','disjoint integer translates of radius-1/2 open disk; inversion injectivity');
end

function A=alphabet_local(cfg)
if ~cfg.infinite, A=[1 0;1 1;1 -1;2 0]; return; end
K=cfg.R+2;
[m,n]=ndgrid(1:K,-K:K);
norm2=m.^2+n.^2;
keep=norm2<K^2;
m=m(keep); n=n(keep); norm2=norm2(keep);
if strcmp(cfg.SystemMode,'gaussian_primes')
    % Do not trust the candidate's isprime calls. Determine primality of
    % every required distinct integer by deterministic uint64 trial division.
    numbers=[norm2(n~=0);m(n==0)];
    [uniqueNumbers,~,map]=unique(numbers);
    prime=false(numel(uniqueNumbers),1);
    for j=1:numel(uniqueNumbers), prime(j)=prime_exact_local(uniqueNumbers(j)); end
    flags=prime(map);
    keep=false(size(m)); nr=sum(n~=0);
    keep(n~=0)=flags(1:nr);
    keep(n==0)=flags(nr+1:end) & mod(m(n==0),4)==3;
    m=m(keep); n=n(keep);
end
A=[m n];
if isempty(A), error('cf2dCert:Alphabet','The retained alphabet is empty.'); end
end

function yes=prime_exact_local(x)
n=uint64(x);
if n<uint64(2), yes=false; return; end
if n==uint64(2), yes=true; return; end
if mod(n,uint64(2))==0, yes=false; return; end
d=uint64(3);
while d*d<=n
    if mod(n,d)==0, yes=false; return; end
    d=d+uint64(2);
end
yes=true;
end

function tail=tail_local(t,cfg,a,origin)
tail=struct('strategy',cfg.TailStrategy,'referenceID',origin,'weightUpper',0, ...
    'coefficientUpper',0,'denominatorFraction',[],'finiteAlphabet',~cfg.infinite);
if ~cfg.infinite, return; end
R=intval(cfg.R);
if inf(t)<=1, error('cf2dCert:Parameter','The lattice tail requires t>1.'); end
if strcmp(cfg.TailStrategy,'paper'), q=intval(1)/2;
else, q=1-(1+a.epsilon)/(R+2); end
if inf(q)<=0, error('cf2dCert:Analytic','Invalid tail denominator fraction.'); end
% |x|<=1+epsilon and |e|>=R+2 imply |x+e|>=q*|e|. Integer R and
% the strict cutoff give k>=R+1 in the paper's shell/integral estimate.
logA=-2*t*log(q)+log(a.latticeShellConstant)-log(t-1)+(2-2*t)*log(R);
weight=exp(logA);
coefficient=exp(logA+a.gradientBound/(R+1-a.epsilon));
finite_interval_local(weight); finite_interval_local(coefficient);
tail.weightUpper=sup(weight); tail.coefficientUpper=sup(coefficient);
tail.denominatorFraction=q;
% This bounds the exact omitted eigenfunction, so it is added AFTER the
% retained M/(1-epsBar) product; no second interpolation denominator.
end

function result=endpoint_test_local(DT,P,T,v,t,epsBar,L,kind,A,tail,opts)
N=size(P,1); vrange=[min(v),max(v)];
minResidual=Inf; maxResidual=-Inf; minRatio=Inf; maxRatio=-Inf; badRows=[];
if opts.KeepResiduals, resLo=zeros(N,1); resHi=resLo; end
tailProduct=intval(0);
if kind==-1
    tailProduct=intval(tail.coefficientUpper)*intval(v(tail.referenceID));
end
for first=1:opts.ChunkSize:N
    ids=first:min(first+opts.ChunkSize-1,N);
    x=intval(P(ids,1)); y=intval(P(ids,2));
    product=intval(zeros(numel(ids),1));
    for j=1:size(A,1)
        [qx,qy,weight]=branch_local(x,y,A(j,:),t);
        [cellId,bc]=pointLocation(DT,[mid(qx),mid(qy)]);
        if any(~isfinite(cellId)) || any(~isfinite(bc(:))) || ...
                any(cellId<1 | cellId>size(T,1) | cellId~=fix(cellId))
            error('cf2dCert:PointLocation','Could not choose a valid auxiliary triangle.');
        end
        % T is the independently verified connectivity. Any chosen triangle
        % gives a valid auxiliary q0; the Lipschitz correction covers q-q0.
        value=p1_value_local(P,T(cellId,:),bc,v,0,qx,qy,L,vrange);
        product=product+weight.*value;
        if opts.Verbose && mod(j,500)==0
            fprintf('  rows %d:%d: verified branch %d/%d\n',first,ids(end),j,size(A,1));
        end
    end
    if kind==1
        product=product/(intval(1)+intval(epsBar));
    else
        product=product/(intval(1)-intval(epsBar))+tailProduct;
    end
    residual=product-intval(v(ids)); ratio=product./intval(v(ids));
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
    if opts.Verbose && (first==1 || first+opts.ChunkSize>N)
        fprintf('  verified rows %d:%d / %d\n',first,ids(end),N);
    end
end
if kind==1, passed=minResidual>0; else, passed=maxResidual<0; end
result=struct('passed',passed,'minimumResidualLower',minResidual, ...
    'maximumResidualUpper',maxResidual,'minimumRatioLower',minRatio, ...
    'maximumRatioUpper',maxRatio,'testFunctionLipschitzUpper',L, ...
    'firstInconclusiveRows',badRows,'tailProductUpper',sup(tailProduct));
if opts.KeepResiduals, result.residual=infsup(resLo,resHi); end
end

function [qx,qy,weight]=branch_local(x,y,e,t)
sx=x+intval(e(1)); sy=y+intval(e(2));
den=sx.^2+sy.^2;
finite_interval_local(den);
if any(inf(den)<=0), error('cf2dCert:Branch','Branch denominator may vanish.'); end
qx=sx./den; qy=sy./den; weight=exp(-t.*log(den));
finite_interval_local(qx); finite_interval_local(qy); finite_interval_local(weight);
end

function opts=options_local(opts)
if ~isstruct(opts) || ~isscalar(opts)
    error('cf2dCert:Input','opts must be a scalar struct.');
end
allowed={'ChunkSize','Verbose','KeepResiduals'};
if any(~ismember(fieldnames(opts),allowed))
    error('cf2dCert:Input','Unknown option.');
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
        error('cf2dCert:Input','An endpoint must be one decimal number.');
    end
    t=intval(x);
elseif isa(x,'double') && isscalar(x) && isreal(x) && isfinite(x)
    t=intval(x);
else
    error('cf2dCert:Input','Endpoints must be scalar doubles or decimal strings.');
end
finite_interval_local(t);
end

function [T,g]=geometry_local(P,T,cx,cy,radius,Sradius,opts)
% Positively oriented triangles form a planar 2-chain. Internal directed
% edges must cancel exactly and the remaining boundary must be one convex CCW
% cycle (collinear subdivisions permitted only on x1=0). Winding numbers then force multiplicity one inside
% that polygon and zero outside: no overlaps/gaps/crossing/hanging edges.
N=size(P,1); NT=size(T,1);
if any(P(:,1)<0)
    error('cf2dCert:Geometry','The frozen mesh must lie in x1>=0.');
end
if N<3 || NT<1 || any(T(:)>N) || ...
        any(T(:,1)==T(:,2) | T(:,2)==T(:,3) | T(:,3)==T(:,1)) || ...
        size(unique(P,'rows'),1)~=N || numel(unique(T(:)))~=N || ...
        N+3*NT>=flintmax
    error('cf2dCert:Geometry','Invalid vertex or triangle list.');
end
hBar=0; areaLower=Inf;
for first=1:opts.ChunkSize:NT
    ids=first:min(first+opts.ChunkSize-1,NT);
    [ax,ay,bx,by,detI]=triangle_data_local(P,T(ids,:));
    finite_interval_local(detI);
    pos=inf(detI)>0; neg=sup(detI)<0;
    if any(~(pos|neg))
        error('cf2dCert:Geometry','A triangle orientation is unverified.');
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
    error('cf2dCert:Geometry','Invalid/nonmanifold triangle complex.');
end
boundary=directed(counts(which)==1,:);
clear directed edges which counts signs balance
NB=size(boundary,1);
outdegree=accumarray(boundary(:,1),1,[N,1]);
indegree=accumarray(boundary(:,2),1,[N,1]);
boundaryNodes=find(outdegree|indegree);
if NB<3 || any(outdegree(boundaryNodes)~=1) || any(indegree(boundaryNodes)~=1)
    error('cf2dCert:Geometry','Boundary vertices must have degree two.');
end
successor=zeros(N,1); successor(boundary(:,1))=boundary(:,2);
cycle=zeros(NB,1); seen=false(N,1); j=boundary(1,1);
for k=1:NB
    if j==0 || seen(j)
        error('cf2dCert:Geometry','Boundary is not a single cycle.');
    end
    cycle(k)=j; seen(j)=true; j=successor(j);
end
if j~=cycle(1) || sum(seen)~=numel(boundaryNodes)
    error('cf2dCert:Geometry','Boundary is not a single closed cycle.');
end
clear successor seen outdegree indegree boundaryNodes

% Other boundary vertices must be strictly left, except exact collinear
% subdivisions of the flat x1=0 boundary. A flat CCW edge points downwards.
% Local-turn tests alone would not exclude a self-intersecting star polygon.
Q=P(cycle,:);
for k=1:NB
    next=mod(k,NB)+1;
    flat=(Q(k,1)==0 && Q(next,1)==0);
    if flat && Q(next,2)>=Q(k,2)
        error('cf2dCert:Geometry','Flat boundary orientation must point downward.');
    end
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
        if (flat && any(inf(side)<0)) || (~flat && any(inf(side)<=0))
            error('cf2dCert:Geometry','Global convexity (with exact flat boundary) unverified.');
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
        error('cf2dCert:Geometry','Could not prove X_i^h subset S_i.');
    end
    outerUpper=max(outerUpper,max(sup(sqrt(norm2))));
end

% For each directed CCW boundary edge A->B, the entire EXACT disk is in
% its left half-plane if cross(A-c_i,B-c_i)>r*|B-A|.
distanceLower=Inf;
for first=1:opts.ChunkSize:NB
    ids=first:min(first+opts.ChunkSize-1,NB);
    A=P(boundary(ids,1),:); B=P(boundary(ids,2),:);
    flat=(A(:,1)==0 & B(:,1)==0);
    if any(flat)
        % Exact identity avoids an interval subtraction at the zero margin:
        % the disk centered at (.5,0) with radius .5 is in x1>=0.
        if inf(cx)~=1/2 || sup(cx)~=1/2 || inf(cy)~=0 || sup(cy)~=0 ...
                || inf(radius)~=1/2 || sup(radius)~=1/2 || any(B(flat,2)>=A(flat,2))
            error('cf2dCert:Geometry','Invalid exact flat-boundary disk argument.');
        end
        distanceLower=min(distanceLower,1/2);
    end
    A=A(~flat,:); B=B(~flat,:);
    if ~isempty(A)
        ax=intval(A(:,1))-cx; ay=intval(A(:,2))-cy;
        bx=intval(B(:,1))-cx; by=intval(B(:,2))-cy;
        ex=intval(B(:,1))-intval(A(:,1));
        ey=intval(B(:,2))-intval(A(:,2));
        len=sqrt(ex.^2+ey.^2); cross=ax.*by-ay.*bx;
        margin=cross-radius.*len;
        finite_interval_local(margin);
        if any(inf(margin)<=0)
            error('cf2dCert:Geometry','Could not prove the disk is inside the mesh.');
        end
        distanceLower=min(distanceLower,min(inf(cross./len)));
    end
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
        error('cf2dCert:Geometry','The oriented determinant must be positive.');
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
    error('cf2dCert:PointLocation','Auxiliary weights have zero total.');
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
    error('cf2dCert:Internal','Inconsistent P1 value enclosures.');
end
value=infsup(lo,hi);
finite_interval_local(value);
end

function finite_interval_local(x)
lo=inf(x); hi=sup(x);
if ~isreal(lo) || ~isreal(hi) || any(~isfinite(lo(:))) || ...
        any(~isfinite(hi(:))) || any(lo(:)>hi(:))
    error('cf2dCert:Interval','An interval is invalid or unbounded.');
end
end

function report=selftest_local()
% Coarse fan exercises interval geometry and product logic. Its diameter is
% NOT admissible for a production dimension certificate; epsBar=0 below
% tests sign directions only, and never certifies a dimension.
opts=options_local(struct('Verbose',false)); a=analytic_local();
% Analytic regression values: eta=49/50, C0=200/49, CH=50000/2401.
assert(inf(a.gradientBound)>4.0816 && sup(a.gradientBound)<4.0817);
assert(inf(a.hessianOperatorBound)>20.8246 && sup(a.hessianOperatorBound)<20.8247);
regressionErr=interpolation_bound_local(intval(1)/100,a);
assert(inf(regressionErr)>0.00036153 && sup(regressionErr)<0.00036154);
zeroErr=interpolation_bound_local(intval(0),a);
assert(inf(zeroErr)==0 && sup(zeroErr)==0);
cfg=configuration_local(struct('SystemMode','four'));
r=203/400; top=sqrt(r^2-1/4); theta=acos(-1/(2*r));
angle=linspace(-theta,theta,65)';
Q=[1/2+r*cos(angle),r*sin(angle)]; Q([1 end],1)=0;
Q=[Q;0 top/2;0 0;0 -top/2];
NB=size(Q,1); P=[1/2 0;Q];
T=[ones(NB,1),(2:NB+1)',[3:NB+1,2]'];
T(1:2:end,[2 3])=T(1:2:end,[3 2]);
[T,g]=geometry_local(P,T,intval(1)/2,intval(0),intval(1)/2,a.extensionRadius,opts);
assert(g.verified && g.boundaryDistanceLower==1/2);
origin=find(P(:,1)==0 & P(:,2)==0); assert(numel(origin)==1);
DT=triangulation(T,P);
qx=midrad(1/2,1e-12); qy=midrad(0,1e-12);
[cellId,bc]=pointLocation(DT,[mid(qx),mid(qy)]);
v=ones(size(P,1),1);
value=p1_value_local(P,T(cellId,:),bc,v,0,qx,qy,0,[1 1]);
assert(inf(value)<=1 && sup(value)>=1);
v=3+P(:,1)-P(:,2); L=lipschitz_local(P,T,v,opts.ChunkSize);
value=p1_value_local(P,T(cellId,:),bc,v,0,qx,qy,L,[min(v) max(v)]);
target=3+qx-qy;
assert(inf(value)<=inf(target) && sup(value)>=sup(target));
value=p1_value_local(P,T(20,:),[-1 1 1],v,0,qx,qy,L,[min(v) max(v)]);
assert(inf(value)<=inf(target) && sup(value)>=sup(target));
[bx,by,w]=branch_local(intval(0),intval(0),[1 0],intval(2));
assert(inf(bx)<=1 && sup(bx)>=1 && inf(by)<=0 && sup(by)>=0 && inf(w)<=1 && sup(w)>=1);
[bx,by,w]=branch_local(intval(0),intval(0),[2 -3],intval(2));
target=intval(2)/13; assert(inf(bx)<=inf(target) && sup(bx)>=sup(target));
target=-intval(3)/13; assert(inf(by)<=inf(target) && sup(by)>=sup(target));
target=intval(1)/169; assert(inf(w)<=inf(target) && sup(w)>=sup(target));

numbers=[0 1 2 3 4 5 7 9 25 49 97 10403];
expected=logical([0 0 1 1 0 1 1 0 0 0 1 0]);
for j=1:numel(numbers), assert(prime_exact_local(numbers(j))==expected(j)); end
primeCfg=configuration_local(struct('SystemMode','gaussian_primes','R',2));
primes=alphabet_local(primeCfg);
expected=[1 1;1 -1;1 2;1 -2;2 1;2 -1;2 3;2 -3;3 2;3 -2;3 0];
assert(isequal(sortrows(primes),sortrows(expected)));
fullCfg=configuration_local(struct('SystemMode','lattice','R',2));
full=alphabet_local(fullCfg);
assert(all(sum(full.^2,2)<16) && ~ismember([4 0],full,'rows') && ismember([3 0],full,'rows'));
fullCfg.R=50; cutoff=tail_local(intval(2),fullCfg,a,origin);
fullCfg.TailStrategy='paper'; paper=tail_local(intval(2),fullCfg,a,origin);
assert(cutoff.coefficientUpper>0.00710 && cutoff.coefficientUpper<0.00712);
assert(paper.coefficientUpper>0.10516 && paper.coefficientUpper<0.10519);
assert(cutoff.coefficientUpper<paper.coefficientUpper);

A=alphabet_local(cfg); tail=tail_local(intval(2),cfg,a,origin);
v=ones(size(P,1),1);
low=endpoint_test_local(DT,P,T,v,intval(0),0,0,+1,A,tail,opts);
assert(low.passed);
v=1./(1+P(:,1)).^2; L=lipschitz_local(P,T,v,opts.ChunkSize);
up=endpoint_test_local(DT,P,T,v,intval(2),0,L,-1,A,tail,opts);
badlow=endpoint_test_local(DT,P,T,v,intval(2),0,L,+1,A,tail,opts);
badup=endpoint_test_local(DT,P,T,v,intval(0),0,L,-1,A,tail,opts);
assert(up.passed && ~badlow.passed && ~badup.passed);
small=bsxfun(@plus,bsxfun(@minus,P,[1/2 0])*.98,[1/2 0]);
large=bsxfun(@plus,bsxfun(@minus,P,[1/2 0])*1.02,[1/2 0]);
expect_failure_local(@() geometry_local(small,T,intval(1)/2,intval(0),intval(1)/2,a.extensionRadius,opts),'cf2dCert:Geometry');
expect_failure_local(@() geometry_local(large,T,intval(1)/2,intval(0),intval(1)/2,a.extensionRadius,opts),'cf2dCert:Geometry');
expect_failure_local(@() geometry_local(P,[T;T(1,:)],intval(1)/2,intval(0),intval(1)/2,a.extensionRadius,opts),'cf2dCert:Geometry');
expect_failure_local(@() configuration_local(struct('R',0)),'');
expect_failure_local(@() certify_cf2d_intlab(struct('p',P,'tri',T), ...
    1,1.9,v,v,struct('SystemMode','lattice','R',50),opts),'cf2dCert:Parameter');
fprintf('CF2D INTLAB self-tests passed; no dimension was certified by the self-test.\n');
report=struct('selftestsPassed',true,'dimensionCertified',false);
end

function expect_failure_local(f,id)
failed=false;
try
    f();
catch ME
    if ~isempty(id) && ~strcmp(ME.identifier,id), rethrow(ME); end
    failed=true;
end
assert(failed,'An invalid input was incorrectly accepted.');
end
