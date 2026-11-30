function cert = certify_schottky_intlab(mesh,tLower,tUpper,vLower,vUpper,opts)
%CERTIFY_SCHOTTKY_INTLAB Certify the paper's three-disk dimension bracket.
%
% Initialize INTLAB with startintlab, then run run_2D_Schotsky_modified.m.
% Or, given its meshes, candidate endpoints and positive test vectors, use:
%
%   cert = certify_schottky_intlab(mesh,sl,su,l_vec,u_vec);
%   assert(cert.certified,'The bracket was not certified.');
%   infsup(cert.dimension);
%
% mesh is a three-element cell array. Each mesh{i} contains p (Ni-by-2
% double coordinates) and tri (NTi-by-3 double integer-valued indices).
% Vectors use disk order 1,2,3 and the unchanged local vertex ordering.
% Numeric endpoints, mesh coordinates and vector entries denote their EXACT
% stored binary64 values. Endpoints can also be exact decimal strings.
% Require verified 0 < tLower < tUpper < 39/100.
%
% The mathematical system is fixed to the maps in Sections 5.3 and 6.4:
%   r=1/sqrt(3), c=[2/sqrt(3),-1/sqrt(3)+i,-1/sqrt(3)-i],
%   g_j(z)=c_j+phase_j/(3*(z-c_j)), j~=i on component i,
%   phase=[1,-1/2-i*sqrt(3)/2,-1/2+i*sqrt(3)/2].
% These algebraic constants are enclosed from exact integers. The ordinary
% rounded centers/phases stored by the candidate script are NOT trusted.
%
% Options (scalar struct, optional):
%   ChunkSize       positive double integer, default 4096
%   Verbose         logical scalar, default true
%   KeepResiduals   logical scalar, default false
%
% Checks include: three genuine nonoverlapping triangular meshes of convex
% polygons; B_i subset X_i^h subset S_i; true triangle diameters; conformal
% neighborhood and image bounds; C0=28, C2=478 uniformly for 0<=t<=.39;
% and the TWO strict interval residual tests
%   M(tLower)*vLower-(1+epsBar)*vLower > 0,
%   M(tUpper)*vUpper-(1-epsBar)*vUpper < 0.
% Here epsBar >= (478/3)*exp(28*hBar)*hBar^2 and epsBar<1.
%
% Like the abc verifier, this routine does not trust pointLocation to locate
% the exact image. It chooses an auxiliary point q0 in a valid triangle;
% a verified global P1 Lipschitz bound controls |v_h(q)-v_h(q0)| on each
% convex target polygon. Images on/near edges require no fragile predicates.
% No interval sparse matrix is constructed; all products are recomputed
% from the exact formulas with outward-rounded interval arithmetic.
%
% Geometry/analytic failures throw. Inconclusive endpoint tests return
% cert.certified=false and provide residual diagnostics. A dimension field
% is present ONLY if both tests pass. Use INTLAB's interval output for the
% final enclosure, rather than rounding endpoints with fprintf.
%
% Run the included MATLAB/INTLAB tests before a production computation:
%   certify_schottky_intlab('selftest');
% These tests are not a dimension certificate. This file has not been run
% in MATLAB/INTLAB in the authoring workspace; see the delivery explanation.

try
    savedRound=getround;
    roundCleanup=onCleanup(@() setround(savedRound)); %#ok<NASGU>
    setround(0);
    intval(1);
catch ME
    error('schottkyCert:INTLAB', ...
        'Initialize INTLAB with startintlab. Original error: %s',ME.message);
end

if nargin==1 && (ischar(mesh)||isstring(mesh)) && strcmpi(mesh,'selftest')
    cert=selftest_local();
    return
end
narginchk(5,6);
if nargin<6, opts=struct; end
opts=options_local(opts);
if ~iscell(mesh) || numel(mesh)~=3
    error('schottkyCert:Input','mesh must be a cell array of three components.');
end

P=cell(3,1); T=cell(3,1); N=zeros(3,1);
for i=1:3
    if ~isstruct(mesh{i}) || ~isscalar(mesh{i}) || ...
            ~isfield(mesh{i},'p') || ~isfield(mesh{i},'tri')
        error('schottkyCert:Input','Each component needs fields p and tri.');
    end
    P{i}=mesh{i}.p; T{i}=mesh{i}.tri;
    validateattributes(P{i},{'double'},{'real','finite','2d'});
    validateattributes(T{i},{'double'},{'real','finite','2d','integer','positive'});
    if size(P{i},2)~=2 || size(T{i},2)~=3
        error('schottkyCert:Input','p must have 2 columns; tri must have 3.');
    end
    N(i)=size(P{i},1);
end
offset=[0;cumsum(N)];
vLower=vector_local(vLower,offset(end),'vLower');
vUpper=vector_local(vUpper,offset(end),'vUpper');
tL=endpoint_local(tLower); tU=endpoint_local(tUpper);
analytic=analytic_local();
if inf(tL)<=0 || sup(tL)>=inf(tU) || sup(tU)>=inf(analytic.tCap)
    error('schottkyCert:Parameter','Require verified 0 < tLower < tUpper < 0.39.');
end

geometry=cell(3,1); DT=cell(3,1);
LLower=zeros(3,1); LUpper=zeros(3,1);
rangeLower=zeros(3,2); rangeUpper=zeros(3,2);
for i=1:3
    if opts.Verbose
        fprintf('Certifying mesh %d/3 and P1 Lipschitz bounds...\n',i);
    end
    [T{i},geometry{i}]=geometry_local(P{i},T{i}, ...
        analytic.centerX(i),analytic.centerY(i),analytic.radius, ...
        analytic.extensionRadius,opts);
    DT{i}=triangulation(T{i},P{i});
    ids=offset(i)+(1:N(i));
    LLower(i)=lipschitz_local(P{i},T{i},vLower(ids),opts.ChunkSize);
    LUpper(i)=lipschitz_local(P{i},T{i},vUpper(ids),opts.ChunkSize);
    rangeLower(i,:)=[min(vLower(ids)),max(vLower(ids))];
    rangeUpper(i,:)=[min(vUpper(ids)),max(vUpper(ids))];
end
hBar=max(cellfun(@(g)g.hUpper,geometry));
epsI=(intval(478)/3)*exp(28*intval(hBar))*intval(hBar)^2;
finite_interval_local(epsI);
epsBar=sup(epsI);
if ~(epsBar>=0 && epsBar<1)
    error('schottkyCert:MeshTooCoarse', ...
        'The verified interpolation error is not below one; refine the mesh.');
end
if opts.Verbose
    fprintf('Verified hUpper=%.17g, interpolation error upper=%.17g.\n',hBar,epsBar);
    fprintf('Verifying lower endpoint...\n');
end
lower=endpoint_test_local(DT,P,N,offset,vLower,tL,epsBar,LLower, ...
    rangeLower,+1,analytic,opts);
if opts.Verbose, fprintf('Verifying upper endpoint...\n'); end
upper=endpoint_test_local(DT,P,N,offset,vUpper,tU,epsBar,LUpper, ...
    rangeUpper,-1,analytic,opts);

cert=struct;
cert.verifier='certify_schottky_intlab, version 1.0';
cert.certified=lower.passed && upper.passed;
cert.tLower=tL; cert.tUpper=tU;
cert.geometry=geometry; cert.analytic=analytic;
cert.interpolationErrorUpper=epsBar;
cert.lower=lower; cert.upper=upper;
cert.inputInterpretation= ...
    'Mesh/vectors/numeric endpoints: exact binary64; map constants: exact algebraic.';
cert.matlabVersion=version;
if cert.certified
    cert.dimension=infsup(inf(tL),sup(tU));
    if opts.Verbose
        fprintf('CERTIFIED Hausdorff-dimension enclosure (INTLAB output):\n');
        infsup(cert.dimension);
    end
elseif opts.Verbose
    fprintf(['NOT CERTIFIED: at least one strict interval test is inconclusive.\n' ...
        'Widen the candidate bracket or improve the positive test vectors.\n']);
end
end

function opts=options_local(opts)
if ~isstruct(opts) || ~isscalar(opts)
    error('schottkyCert:Input','opts must be a scalar struct.');
end
allowed={'ChunkSize','Verbose','KeepResiduals'};
if any(~ismember(fieldnames(opts),allowed))
    error('schottkyCert:Input','Unknown option.');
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
        error('schottkyCert:Input','An endpoint must be one decimal number.');
    end
    t=intval(x);
elseif isa(x,'double') && isscalar(x) && isreal(x) && isfinite(x)
    t=intval(x);
else
    error('schottkyCert:Input','Endpoints must be scalar doubles or decimal strings.');
end
finite_interval_local(t);
end

function a=analytic_local()
% All non-binary constants are formed INSIDE interval arithmetic.
one=intval(1); rt3=sqrt(intval(3)); r=one/rt3;
cx=[2*r,-r,-r]; cy=intval([0,1,-1]);
phaseX=[one,-one/2,-one/2]; phaseY=[0*one,-rt3/2,rt3/2];
epsilon=one/100; enlargement=intval(2)/5;
eta=intval(39)/100; t0=intval(39)/100;
Sradius=r+epsilon; Wradius=r+enlargement;
distanceLower=Inf;
for i=1:3
    for j=i+1:3
        d=sqrt((cx(i)-cx(j))^2+(cy(i)-cy(j))^2);
        finite_interval_local(d);
        distanceLower=min(distanceLower,inf(d));
    end
end
d=intval(distanceLower);
% Disjoint extension neighborhoods, conformal poles outside them, and
% g_j(W_i) subset W_j, g_j(S_i) subset interior(B_j).
if sup(2*Wradius)>=inf(d) || inf(d-Wradius)<=0
    error('schottkyCert:Analytic','Disjoint conformal neighborhoods unverified.');
end
imageW=(one/3)/(d-Wradius);
imageS=(one/3)/(d-Sradius);
if sup(imageW)>=inf(Wradius) || sup(imageS)>=inf(r)
    error('schottkyCert:Analytic','The neighborhood/image inclusion is unverified.');
end
kappa=(one/3)/(d-r)^2;
pressureSum=2*exp(t0*log(kappa));
if sup(kappa)>=1 || sup(pressureSum)>=1
    error('schottkyCert:Analytic','The independent dimension cap is unverified.');
end
u=intval(3)/10; s=intval(31)/100;
if sup(s)>=inf(sqrt(intval(2))-1) || sup(u)>=inf(s)
    error('schottkyCert:Analytic','The derivative-bound parameters are invalid.');
end
c=one/(one-s*(2+s));
factor=exp(t0*log(c));
grad=2*factor/(u*eta);
hess=4*factor/(u*eta)^2;
if sup(grad)>=28 || sup(hess)>=478
    error('schottkyCert:Analytic','The derivative constants could not be verified.');
end
% Check the extension margin without a rounded .39 literal.
margin=enlargement-epsilon;
if inf(margin)<=0
    error('schottkyCert:Analytic','Invalid extension margin.');
end
a=struct('radius',r,'centerX',cx,'centerY',cy, ...
    'phaseX',phaseX,'phaseY',phaseY,'extensionRadius',Sradius, ...
    'conformalRadius',Wradius,'extensionMargin',eta,'tCap',t0, ...
    'centerDistanceLower',distanceLower,'gradientUpper',sup(grad), ...
    'hessianUpper',sup(hess),'pressureSumUpper',sup(pressureSum), ...
    'imageRadiusUpper',sup(imageS),'neighborhoodImageRadiusUpper',sup(imageW));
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
    error('schottkyCert:Geometry','Invalid vertex or triangle list.');
end
hBar=0; areaLower=Inf;
for first=1:opts.ChunkSize:NT
    ids=first:min(first+opts.ChunkSize-1,NT);
    [ax,ay,bx,by,detI]=triangle_data_local(P,T(ids,:));
    finite_interval_local(detI);
    pos=inf(detI)>0; neg=sup(detI)<0;
    if any(~(pos|neg))
        error('schottkyCert:Geometry','A triangle orientation is unverified.');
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
    error('schottkyCert:Geometry','Invalid/nonmanifold triangle complex.');
end
boundary=directed(counts(which)==1,:);
clear directed edges which counts signs balance
NB=size(boundary,1);
outdegree=accumarray(boundary(:,1),1,[N,1]);
indegree=accumarray(boundary(:,2),1,[N,1]);
boundaryNodes=find(outdegree|indegree);
if NB<3 || any(outdegree(boundaryNodes)~=1) || any(indegree(boundaryNodes)~=1)
    error('schottkyCert:Geometry','Boundary vertices must have degree two.');
end
successor=zeros(N,1); successor(boundary(:,1))=boundary(:,2);
cycle=zeros(NB,1); seen=false(N,1); j=boundary(1,1);
for k=1:NB
    if j==0 || seen(j)
        error('schottkyCert:Geometry','Boundary is not a single cycle.');
    end
    cycle(k)=j; seen(j)=true; j=successor(j);
end
if j~=cycle(1) || sum(seen)~=numel(boundaryNodes)
    error('schottkyCert:Geometry','Boundary is not a single closed cycle.');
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
            error('schottkyCert:Geometry','Strict global boundary convexity unverified.');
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
        error('schottkyCert:Geometry','Could not prove X_i^h subset S_i.');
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
        error('schottkyCert:Geometry','Could not prove B_i subset X_i^h.');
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
        error('schottkyCert:Geometry','The oriented determinant must be positive.');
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

function result=endpoint_test_local(DT,P,N,offset,v,t,epsBar,L,vrange,kind,a,opts)
minResidual=Inf; maxResidual=-Inf; minRatio=Inf; maxRatio=-Inf;
badRows=[];
if opts.KeepResiduals
    resLo=zeros(offset(end),1); resHi=resLo;
end
for i=1:3
    for first=1:opts.ChunkSize:N(i)
        local=first:min(first+opts.ChunkSize-1,N(i));
        globalIds=offset(i)+local;
        x=intval(P{i}(local,1)); y=intval(P{i}(local,2));
        product=intval(zeros(numel(local),1));
        for j=1:3
            if i==j, continue; end
            [qx,qy,Dphi]=branch_local(x,y,j,a);
            [cellId,bc]=pointLocation(DT{j},[mid(qx),mid(qy)]);
            if any(~isfinite(cellId)) || any(~isfinite(bc(:))) || ...
                    any(cellId<1 | cellId>size(DT{j}.ConnectivityList,1) | cellId~=fix(cellId))
                error('schottkyCert:PointLocation', ...
                    'Could not choose an auxiliary triangle on target disk %d.',j);
            end
            nodes=DT{j}.ConnectivityList(cellId,:);
            % Pass the unchanged global vector and an exact integer offset;
            % do not copy an entire target component for every chunk.
            value=p1_value_local(P{j},nodes,bc,v,offset(j), ...
                qx,qy,L(j),vrange(j,:));
            weight=exp(t.*log(Dphi));
            product=product+weight.*value;
        end
        if kind==1
            denominator=(intval(1)+intval(epsBar)).*intval(v(globalIds));
        else
            denominator=(intval(1)-intval(epsBar)).*intval(v(globalIds));
        end
        residual=product-denominator; ratio=product./denominator;
        finite_interval_local(residual); finite_interval_local(ratio);
        rlo=inf(residual); rhi=sup(residual);
        minResidual=min(minResidual,min(rlo));
        maxResidual=max(maxResidual,max(rhi));
        minRatio=min(minRatio,min(inf(ratio)));
        maxRatio=max(maxRatio,max(sup(ratio)));
        if kind==1, failed=rlo<=0; else, failed=rhi>=0; end
        if numel(badRows)<20
            more=globalIds(failed);
            badRows=[badRows,reshape(more,1,[])]; %#ok<AGROW>
            badRows=badRows(1:min(20,numel(badRows)));
        end
        if opts.KeepResiduals
            resLo(globalIds)=rlo; resHi(globalIds)=rhi;
        end
    end
end
if kind==1, passed=minResidual>0; else, passed=maxResidual<0; end
result=struct('passed',passed,'minimumResidualLower',minResidual, ...
    'maximumResidualUpper',maxResidual,'minimumRatioLower',minRatio, ...
    'maximumRatioUpper',maxRatio,'testFunctionLipschitzUpper',L, ...
    'firstInconclusiveRows',badRows);
if opts.KeepResiduals, result.residual=infsup(resLo,resHi); end
end

function [qx,qy,Dphi]=branch_local(x,y,j,a)
% Real formulas for phase/(z-c): avoid rounded exp(+/-2*pi*i/3).
u=x-a.centerX(j); v=y-a.centerY(j);
den=u.^2+v.^2;
finite_interval_local(den);
if any(inf(den)<=0)
    error('schottkyCert:Derivative','A branch denominator may vanish.');
end
A=a.phaseX(j); B=a.phaseY(j);
qx=a.centerX(j)+(A.*u+B.*v)./(3*den);
qy=a.centerY(j)+(B.*u-A.*v)./(3*den);
Dphi=(intval(1)/3)./den;
finite_interval_local(qx); finite_interval_local(qy); finite_interval_local(Dphi);
if any(inf(Dphi)<=0)
    error('schottkyCert:Derivative','Derivative positivity was not verified.');
end
end

function value=p1_value_local(P,nodes,bc,v,offset,qx,qy,L,vrange)
% bc only chooses an auxiliary exact convex combination, not coordinates
% asserted to belong to the exact image. Clipping HERE is therefore safe.
b=max(bc,0);
den=intval(b(:,1))+intval(b(:,2))+intval(b(:,3));
if any(inf(den)<=0)
    error('schottkyCert:PointLocation','Auxiliary weights have zero total.');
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
    error('schottkyCert:Internal','Inconsistent P1 value enclosures.');
end
value=infsup(lo,hi);
finite_interval_local(value);
end

function finite_interval_local(x)
lo=inf(x); hi=sup(x);
if ~isreal(lo) || ~isreal(hi) || any(~isfinite(lo(:))) || ...
        any(~isfinite(hi(:))) || any(lo(:)>hi(:))
    error('schottkyCert:Interval','An interval is invalid or unbounded.');
end
end

function report=selftest_local()
% Coarse fan meshes exercise geometry and interpolation. They deliberately
% do NOT certify a dimension interval or satisfy the production mesh error.
opts=options_local(struct('Verbose',false));
a=analytic_local(); n=32; angle=(0:n-1)'*(2*pi/n);
T=[ones(n,1),(2:n+1)',[3:n+1,2]'];
allP=cell(3,1); allDT=cell(3,1); counts=zeros(3,1);
for i=1:3
    center=[mid(a.centerX(i)),mid(a.centerY(i))];
    rho=mid(a.radius)+.006;
    P=[center;center+rho*[cos(angle),sin(angle)]];
    [Tc,g]=geometry_local(P,T,a.centerX(i),a.centerY(i), ...
        a.radius,a.extensionRadius,opts);
    assert(g.verified && g.boundaryDistanceLower>sup(a.radius));
    DT=triangulation(Tc,P);
    allP{i}=P; allDT{i}=DT; counts(i)=size(P,1);
    % A box crossing a spoke/triangle edge: pointLocation is not a proof.
    qx=intval(center(1))+midrad(.05,1e-12);
    qy=intval(center(2))+midrad(0,1e-12);
    [cellId,bc]=pointLocation(DT,[mid(qx),mid(qy)]);
    nodes=DT.ConnectivityList(cellId,:);
    v=ones(size(P,1),1);
    val=p1_value_local(P,nodes,bc,v,0,qx,qy, ...
        lipschitz_local(P,Tc,v,opts.ChunkSize),[min(v),max(v)]);
    assert(inf(val)<=1 && sup(val)>=1);
    v=P(:,1);
    val=p1_value_local(P,nodes,bc,v,0,qx,qy, ...
        lipschitz_local(P,Tc,v,opts.ChunkSize),[min(v),max(v)]);
    assert(inf(val)<=inf(qx) && sup(val)>=sup(qx));
    % Deliberately wrong nearby triangle and invalid-looking barycentric
    % coefficients are safe as auxiliary data after the Lipschitz correction.
    val=p1_value_local(P,Tc(10,:),[-1,1,1],v,0,qx,qy, ...
        lipschitz_local(P,Tc,v,opts.ChunkSize),[min(v),max(v)]);
    assert(inf(val)<=inf(qx) && sup(val)>=sup(qx));
    for j=1:3
        if i==j, continue; end
        [bx,by,d]=branch_local(a.centerX(i),a.centerY(i),j,a);
        dist=sqrt((bx-a.centerX(j)).^2+(by-a.centerY(j)).^2);
        assert(sup(dist)<inf(a.radius));
        assert(inf(d)>0 && sup(d)<1);
    end
    inner=center+(P-center)*.98;
    outer=center+(P-center)*1.02;
    expect_failure_local(@() geometry_local(inner,T,a.centerX(i), ...
        a.centerY(i),a.radius,a.extensionRadius,opts),'schottkyCert:Geometry');
    expect_failure_local(@() geometry_local(outer,T,a.centerX(i), ...
        a.centerY(i),a.radius,a.extensionRadius,opts),'schottkyCert:Geometry');
    expect_failure_local(@() geometry_local(P,[T;T(1,:)],a.centerX(i), ...
        a.centerY(i),a.radius,a.extensionRadius,opts),'schottkyCert:Geometry');
end
endpoint_local('0.2955'); endpoint_local(0.2955);
% Exercise both strict-test directions and their inconclusive outcomes.
% epsBar=0 here tests matrix-product logic ONLY; it is not a valid
% interpolation error for these coarse meshes, hence no dimension claim.
offset=[0;cumsum(counts)]; w=ones(offset(end),1);
L=zeros(3,1); vrange=ones(3,2);
low=endpoint_test_local(allDT,allP,counts,offset,w,intval(0),0,L, ...
    vrange,+1,a,opts);
up=endpoint_test_local(allDT,allP,counts,offset,w,a.tCap,0,L, ...
    vrange,-1,a,opts);
badlow=endpoint_test_local(allDT,allP,counts,offset,w,a.tCap,0,L, ...
    vrange,+1,a,opts);
badup=endpoint_test_local(allDT,allP,counts,offset,w,intval(0),0,L, ...
    vrange,-1,a,opts);
assert(low.passed && up.passed && ~badlow.passed && ~badup.passed);
fprintf('INTLAB self-tests passed; no dimension endpoint was certified.\n');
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
assert(failed,'An invalid geometry was incorrectly accepted.');
end
