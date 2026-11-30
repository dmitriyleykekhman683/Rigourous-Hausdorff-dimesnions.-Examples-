function cert = certify_abc_intlab(mesh, tLower, tUpper, vLower, vUpper, opts)
%CERTIFY_ABC_INTLAB Verify a Hausdorff-dimension bracket for the abc example.
%
% Run INTLAB's startintlab first. After running run_abc_dimension.m, call:
%
%   cert = certify_abc_intlab(mesh, sl, su, l_vec, u_vec);
%   assert(cert.certified, 'The candidate bracket was not certified.');
%   save('abc_certificate.mat', 'cert', 'mesh', 'sl', 'su', ...
%        'l_vec', 'u_vec');
%
% You can alternatively pass exact decimal endpoints as character vectors:
%   cert = certify_abc_intlab(mesh, '0.62', '0.65', l_vec, u_vec);
% These numbers are ONLY an input-format example, not a claimed bracket.
%
% Numeric inputs are interpreted as their EXACT stored binary64 values.
% Decimal strings are enclosed by INTLAB's verified conversion. Endpoints
% must satisfy 0 < tLower < tUpper < 0.693 (a conservative strict cap).
% mesh.p is N-by-2 double; mesh.tri is NT-by-3 integer-valued double.
% vLower and vUpper are finite, strictly positive double nodal vectors.
%
% Options (optional scalar struct):
%   ChunkSize     positive integer, default 4096
%   Verbose       logical scalar, default true
%   KeepResiduals logical scalar, default false
%
% The routine checks, using interval arithmetic and integer combinatorics:
%   * a nondegenerate, conforming triangulation of a convex polygon;
%   * closed B(0,1/5) subset X^h subset closed B(0,21/100);
%   * an upper bound hBar for the actual maximum triangle diameter;
%   * epsBar >= (24205/3)*exp(435*hBar)*hBar^2, with epsBar < 1;
%   * M(tLower)*vLower - (1+epsBar)*vLower > 0;
%   * M(tUpper)*vUpper - (1-epsBar)*vUpper < 0.
%
% All constants in the three maps are exact rationals, not rounded decimal
% literals. The analytical implication from these inequalities to Hausdorff
% dimension is the one proved in Sections 3--6 of the accompanying paper.
% The computable derivative constants and self-mapping bounds are rechecked.
% No claim is made that eigs, fzero, or PDE Toolbox is a verified algorithm.
%
% IMPORTANT: pointLocation is only a heuristic for choosing a nearby point
% q0 in a triangle. We do NOT trust it to locate the exact image q. A global
% verified Lipschitz bound L for the P1 test function proves
% |v_h(q)-v_h(q0)| <= L*|q-q0| on the certified convex polygon. This also
% handles images on, or very close to, mesh edges without fragile predicates.
%
% cert.certified is true ONLY after both strict interval tests pass.
% Inconclusive endpoint tests return false; invalid/unverified geometry throws.
% cert.dimension is an intval enclosure ONLY when cert.certified is true.
% Use INTLAB display, e.g. infsup(cert.dimension), not rounded fprintf bounds.
%
% Execute internal tests on your MATLAB/INTLAB installation with:
%   certify_abc_intlab('selftest');
%
% Requires MATLAB triangulation/pointLocation and an initialized, supported
% INTLAB installation. No PDE Toolbox is required by this verifier itself.

try
    savedRound = getround;
    roundCleanup = onCleanup(@() setround(savedRound)); 
    setround(0);
    intval(1);
catch ME
    error('abcCert:INTLAB', ...
        'Initialize INTLAB with startintlab first. Original error: %s', ME.message);
end

if nargin == 1 && (ischar(mesh) || isstring(mesh)) && strcmpi(mesh,'selftest')
    cert = selftest_local();
    return
end
narginchk(5,6);
if nargin < 6
    opts = struct;
end
opts = options_local(opts);

if ~isstruct(mesh) || ~isscalar(mesh) || ...
        ~isfield(mesh,'p') || ~isfield(mesh,'tri')
    error('abcCert:Input','mesh must contain fields p and tri.');
end
P = mesh.p;
T = mesh.tri;
validateattributes(P,{'double'},{'real','finite','2d'});
validateattributes(T,{'double'},{'real','finite','2d','integer','positive'});
if size(P,2)~=2 || size(T,2)~=3
    error('abcCert:Input','mesh.p must have two columns and mesh.tri three.');
end
N = size(P,1);
if N < 3 || isempty(T) || any(T(:)>N) || ...
        size(unique(P,'rows'),1) ~= N || ...
        numel(unique(T(:))) ~= N || ...
        any(T(:,1)==T(:,2) | T(:,2)==T(:,3) | T(:,3)==T(:,1))
    error('abcCert:Input','Invalid indices, repeated/unused vertices, or empty mesh.');
end
vLower = vector_local(vLower,N,'vLower');
vUpper = vector_local(vUpper,N,'vUpper');
tL = endpoint_local(tLower);
tU = endpoint_local(tUpper);
tCap = intval(693)/1000;
if inf(tL)<=0 || sup(tL)>=inf(tU) || sup(tU)>=inf(tCap)
    error('abcCert:Parameter','Require verified 0 < tLower < tUpper < 0.693.');
end

if opts.Verbose
    fprintf('Checking the analytical constants and mesh geometry...\n');
end
analytic = analytic_local();
[T,geometry] = geometry_local(P,T);
hBar = geometry.hUpper;
epsI = (intval(24205)/3)*exp(435*intval(hBar))*intval(hBar)^2;
finite_interval_local(epsI);
epsBar = sup(epsI);
if ~(epsBar>=0 && epsBar<1)
    error('abcCert:MeshTooCoarse', ...
        'The verified interpolation error is not below one; refine the mesh.');
end

DT = triangulation(T,P);
LLower = lipschitz_local(P,T,vLower);
LUpper = lipschitz_local(P,T,vUpper);
if opts.Verbose
    fprintf('Verifying the two endpoint matrix-vector inequalities...\n');
end
lower = endpoint_test_local(DT,P,vLower,tL,epsBar,LLower,+1,opts);
upper = endpoint_test_local(DT,P,vUpper,tU,epsBar,LUpper,-1,opts);

cert = struct;
cert.verifier = 'certify_abc_intlab, version 1.0';
cert.certified = lower.passed && upper.passed;
cert.tLower = tL;
cert.tUpper = tU;
cert.geometry = geometry;
cert.analytic = analytic;
cert.interpolationErrorUpper = epsBar;
cert.lower = lower;
cert.upper = upper;
cert.inputInterpretation = ...
    'Mesh and vectors: exact binary64 data; map coefficients: exact rationals.';
if cert.certified
    % Using the outside endpoints remains valid for decimal-input intervals.
    cert.dimension = infsup(inf(tL),sup(tU));
    if opts.Verbose
        fprintf('CERTIFIED Hausdorff-dimension enclosure (INTLAB output):\n');
        infsup(cert.dimension);
    end
elseif opts.Verbose
    fprintf(['NOT CERTIFIED: at least one strict residual test is inconclusive.\n' ...
        'Move the endpoints farther apart or improve the test vectors.\n']);
end
end

function opts = options_local(opts)
if ~isstruct(opts) || ~isscalar(opts)
    error('abcCert:Input','opts must be a scalar struct.');
end
allowed = {'ChunkSize','Verbose','KeepResiduals'};
if any(~ismember(fieldnames(opts),allowed))
    error('abcCert:Input','Unknown option.');
end
if ~isfield(opts,'ChunkSize'), opts.ChunkSize = 4096; end
if ~isfield(opts,'Verbose'), opts.Verbose = true; end
if ~isfield(opts,'KeepResiduals'), opts.KeepResiduals = false; end
validateattributes(opts.ChunkSize,{'double'},{'scalar','integer','positive','finite'});
validateattributes(opts.Verbose,{'logical'},{'scalar'});
validateattributes(opts.KeepResiduals,{'logical'},{'scalar'});
end

function v = vector_local(v,N,name)
validateattributes(v,{'double'},{'vector','real','finite','positive','numel',N}, ...
    mfilename,name);
v = full(v(:)); % Freeze the supplied values; do not renormalize them.
end

function t = endpoint_local(x)
if isstring(x) && isscalar(x), x = char(x); end
if ischar(x) && isrow(x)
    x = strtrim(x);
    pat = '^[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?$';
    if isempty(regexp(x,pat,'once'))
        error('abcCert:Input','An endpoint string must be a single decimal number.');
    end
    t = intval(x);
elseif isa(x,'double') && isscalar(x) && isreal(x) && isfinite(x)
    t = intval(x);
else
    error('abcCert:Input','Endpoints must be scalar doubles or decimal strings.');
end
finite_interval_local(t);
end

function a = analytic_local()
% Recheck the numerical inequalities used in the analytical paper.
one = intval(1);
radius = one/5;
Sradius = intval(21)/100;
eta = intval(99)/100;
s = intval(198)/1000;
r = intval(199)/1000;
t0 = intval(693)/1000;
CR = log((one+r)^3/(one-r)^5);
if sup(CR)>=inf(intval(83)/50)
    error('abcCert:Analytic','Could not verify the planar distortion constant.');
end
L1 = intval(471)/50;
L2 = intval(1337)/200;
C1 = L1*exp(t0*(intval(83)/50)*(L1/(L1-2))^2);
C2 = L2^2*exp(t0*(intval(83)/50)*(L2/(L2-2))^2);
grad = sqrt(intval(2))*C1/(s*eta);
hess = 2*C2/(s*eta)^2;
if sup(grad)>=435 || sup(hess)>=24205
    error('abcCert:Analytic','Could not verify the derivative constants.');
end
contractions = [intval(29)/100; intval(11)/50; intval(29)/250];
pressureSum = sum(exp(t0.*log(contractions)));
if sup(pressureSum)>=1
    error('abcCert:Analytic','Could not verify the independent dimension cap.');
end
imageRadii = [Sradius/4+one/10+Sradius^2/10; ...
    Sradius/5+sqrt(intval(2))/10+Sradius^2/20; ...
    Sradius/10+sqrt(intval(2))/10+Sradius^2/25];
if any(sup(imageRadii)>=inf(radius))
    error('abcCert:Analytic','Could not verify phi_k(S) subset X.');
end
a = struct('gradientUpper',sup(grad),'hessianUpper',sup(hess), ...
    'pressureSumUpper',sup(pressureSum),'imageRadiusUpper',sup(imageRadii));
end

function [T,g] = geometry_local(P,T)
% A positively oriented triangle chain, with every internal edge canceled
% and one strictly convex boundary cycle, has winding number one inside the
% polygon and zero outside. Since every triangle has positive orientation,
% interiors cannot overlap and cannot lie outside. The chain covers the
% polygon. The edge-incidence and unique-vertex checks exclude hanging edges.
N = size(P,1);
NT = size(T,1);
if NT<1 || N<3 || any(T(:)<1 | T(:)>N) || ...
        size(unique(P,'rows'),1)~=N || numel(unique(T(:)))~=N
    error('abcCert:Geometry','Invalid vertex or triangle list.');
end
[~,~,~,~,detI] = triangle_data_local(P,T);
finite_interval_local(detI);
pos = inf(detI)>0;
neg = sup(detI)<0;
if any(~(pos|neg))
    error('abcCert:Geometry','A triangle is degenerate or its orientation is unverified.');
end
T(neg,[2,3]) = T(neg,[3,2]);
[~,~,~,~,detI] = triangle_data_local(P,T);
if any(inf(detI)<=0)
    error('abcCert:Geometry','Could not orient every triangle positively.');
end

directed = [T(:,[1,2]); T(:,[2,3]); T(:,[3,1])];
[edges,~,which] = unique(sort(directed,2),'rows');
counts = accumarray(which,1,[size(edges,1),1]);
signs = 2*(directed(:,1)<directed(:,2))-1;
balance = accumarray(which,signs,[size(edges,1),1]);
if any(counts>2) || any(balance(counts==2)~=0) || N-size(edges,1)+NT~=1
    error('abcCert:Geometry','Nonmanifold, overlapping, or inconsistent triangle complex.');
end
boundary = directed(counts(which)==1,:);
NB = size(boundary,1);
outdegree = accumarray(boundary(:,1),1,[N,1]);
indegree = accumarray(boundary(:,2),1,[N,1]);
boundaryNodes = find(outdegree|indegree);
if NB<3 || any(outdegree(boundaryNodes)~=1) || any(indegree(boundaryNodes)~=1)
    error('abcCert:Geometry','Boundary is not a collection of simple cycles.');
end
successor = zeros(N,1);
successor(boundary(:,1)) = boundary(:,2);
cycle = zeros(NB,1);
seen = false(N,1);
j = boundary(1,1);
for k=1:NB
    if j==0 || seen(j)
        error('abcCert:Geometry','Boundary has more than one cycle.');
    end
    cycle(k)=j;
    seen(j)=true;
    j=successor(j);
end
if j~=cycle(1) || sum(seen)~=numel(boundaryNodes)
    error('abcCert:Geometry','Boundary does not close in one cycle.');
end

% Verify strict convexity globally, not just the signs of local turns.
Q = P(cycle,:);
for k=1:NB
    next=mod(k,NB)+1;
    ids=[1:k-1,k+1:NB];
    ids(ids==next)=[];
    ex=intval(Q(next,1))-intval(Q(k,1));
    ey=intval(Q(next,2))-intval(Q(k,2));
    dx=intval(Q(ids,1))-intval(Q(k,1));
    dy=intval(Q(ids,2))-intval(Q(k,2));
    side=ex.*dy-ey.*dx;
    finite_interval_local(side);
    if any(inf(side)<=0)
        error('abcCert:Geometry','Strict convexity of the boundary was not verified.');
    end
end

% Every triangle is in S because S is convex and contains all its vertices.
norm2=intval(P(:,1)).^2+intval(P(:,2)).^2;
Sradius=intval(21)/100;
outsideMargin=Sradius^2-norm2;
finite_interval_local(outsideMargin);
if any(inf(outsideMargin)<0)
    error('abcCert:Geometry','Could not prove X^h subset closed B(0,0.21).');
end
% The phase disk is inside each directed boundary half-plane.
A=P(boundary(:,1),:); B=P(boundary(:,2),:);
ex=intval(B(:,1))-intval(A(:,1));
ey=intval(B(:,2))-intval(A(:,2));
len=sqrt(ex.^2+ey.^2);
c=intval(A(:,1)).*intval(B(:,2))-intval(A(:,2)).*intval(B(:,1));
phaseMargin=c-(intval(1)/5).*len;
finite_interval_local(phaseMargin);
if any(inf(phaseMargin)<=0)
    error('abcCert:Geometry','Could not prove closed B(0,0.2) subset X^h.');
end
dx=intval(P(edges(:,1),1))-intval(P(edges(:,2),1));
dy=intval(P(edges(:,1),2))-intval(P(edges(:,2),2));
edgeLength=sqrt(dx.^2+dy.^2);
finite_interval_local(edgeLength);
g=struct('verified',true,'nodeCount',N,'triangleCount',NT, ...
    'boundaryEdgeCount',NB,'hUpper',max(sup(edgeLength)), ...
    'minimumDoubledTriangleAreaLower',min(inf(detI)), ...
    'boundaryDistanceLower',min(inf(c./len)), ...
    'outerRadiusUpper',max(sup(sqrt(norm2))));
end

function [ax,ay,bx,by,d] = triangle_data_local(P,T)
ax=intval(P(T(:,2),1))-intval(P(T(:,1),1));
ay=intval(P(T(:,2),2))-intval(P(T(:,1),2));
bx=intval(P(T(:,3),1))-intval(P(T(:,1),1));
by=intval(P(T(:,3),2))-intval(P(T(:,1),2));
d=ax.*by-ay.*bx;
end

function L = lipschitz_local(P,T,v)
[ax,ay,bx,by,d]=triangle_data_local(P,T);
dv2=intval(v(T(:,2)))-intval(v(T(:,1)));
dv3=intval(v(T(:,3)))-intval(v(T(:,1)));
gx=(dv2.*by-ay.*dv3)./d;
gy=(ax.*dv3-dv2.*bx)./d;
G=sqrt(gx.^2+gy.^2);
finite_interval_local(G);
L=max(sup(G));
end

function result = endpoint_test_local(DT,P,v,t,epsBar,L,kind,opts)
N=size(P,1);
minResidual=Inf; maxResidual=-Inf;
minRatio=Inf; maxRatio=-Inf;
badRows=[];
if opts.KeepResiduals
    resLo=zeros(N,1); resHi=zeros(N,1);
end
for first=1:opts.ChunkSize:N
    ids=first:min(first+opts.ChunkSize-1,N);
    x=intval(P(ids,1)); y=intval(P(ids,2));
    product=intval(zeros(numel(ids),1));
    for k=1:3
        [qx,qy,d2]=branch_local(x,y,k);
        [cellId,bc]=pointLocation(DT,[mid(qx),mid(qy)]);
        if any(~isfinite(cellId)) || any(~isfinite(bc(:)))
            error('abcCert:PointLocation', ...
                'Could not choose an interpolation reference triangle.');
        end
        nodes=DT.ConnectivityList(cellId,:);
        value=p1_value_local(P,nodes,bc,v,qx,qy,L);
        finite_interval_local(d2);
        if any(inf(d2)<=0)
            error('abcCert:Derivative','A derivative modulus was not bounded away from zero.');
        end
        weight=exp(t.*log(sqrt(d2)));
        product=product+weight.*value;
    end
    finite_interval_local(product);
    if kind==1
        denominator=(intval(1)+intval(epsBar)).*intval(v(ids));
    else
        denominator=(intval(1)-intval(epsBar)).*intval(v(ids));
    end
    residual=product-denominator;
    ratio=product./denominator;
    finite_interval_local(residual);
    finite_interval_local(ratio);
    rlo=inf(residual); rhi=sup(residual);
    minResidual=min(minResidual,min(rlo));
    maxResidual=max(maxResidual,max(rhi));
    minRatio=min(minRatio,min(inf(ratio)));
    maxRatio=max(maxRatio,max(sup(ratio)));
    if kind==1, failed=rlo<=0; else, failed=rhi>=0; end
    if numel(badRows)<20
        more=ids(failed);
        badRows=[badRows,reshape(more,1,[])]; %#ok<AGROW>
        badRows=badRows(1:min(20,numel(badRows)));
    end
    if opts.KeepResiduals
        resLo(ids)=rlo; resHi(ids)=rhi;
    end
end
if kind==1, passed=minResidual>0; else, passed=maxResidual<0; end
result=struct('passed',passed,'minimumResidualLower',minResidual, ...
    'maximumResidualUpper',maxResidual,'minimumRatioLower',minRatio, ...
    'maximumRatioUpper',maxRatio,'testFunctionLipschitzUpper',L, ...
    'firstInconclusiveRows',badRows);
if opts.KeepResiduals, result.residual=infsup(resLo,resHi); end
end

function [qx,qy,d2] = branch_local(x,y,k)
% Exact rational coefficients, with interval operations from the outset.
one=intval(1);
if k==1
    qx=one/10+(x.^2-y.^2)/10-y/4;
    qy=x/4+x.*y/5;
    d2=(x/5).^2+(one/4+y/5).^2;
elseif k==2
    qx=-one/10+(x.^2-y.^2)/20-y/5;
    qy=-one/10+x/5+x.*y/10;
    d2=(x/10).^2+(one/5+y/10).^2;
else
    qx=one/10+(x.^2-y.^2)/25+x/10;
    qy=-one/10+y/10+(2*x.*y)/25;
    d2=(one/10+(2*x)/25).^2+((2*y)/25).^2;
end
finite_interval_local(qx); finite_interval_local(qy);
end

function value = p1_value_local(P,nodes,bc,v,qx,qy,L)
% Clipping is safe HERE: bc merely selects an auxiliary convex combination.
% We do not claim that the clipped coordinates are barycentric coordinates
% of q. The verified Lipschitz correction bounds the entire displacement.
b=max(bc,0);
den=intval(b(:,1))+intval(b(:,2))+intval(b(:,3));
if any(inf(den)<=0)
    error('abcCert:PointLocation','Invalid auxiliary convex-combination weights.');
end
q0x=intval(zeros(size(nodes,1),1));
q0y=q0x; v0=q0x;
for k=1:3
    bk=intval(b(:,k));
    q0x=q0x+bk.*intval(P(nodes(:,k),1));
    q0y=q0y+bk.*intval(P(nodes(:,k),2));
    v0=v0+bk.*intval(v(nodes(:,k)));
end
q0x=q0x./den; q0y=q0y./den; v0=v0./den;
distance=sqrt((qx-q0x).^2+(qy-q0y).^2);
correction=intval(L).*distance;
finite_interval_local(correction);
radius=sup(correction);
value=v0+infsup(-radius,radius);
% The global nodal range is also a valid enclosure of every P1 value.
lo=max(inf(value),min(v));
hi=min(sup(value),max(v));
if any(lo>hi)
    error('abcCert:Internal','Inconsistent interpolation enclosures.');
end
value=infsup(lo,hi);
finite_interval_local(value);
end

function finite_interval_local(x)
lo=inf(x); hi=sup(x);
if ~isreal(lo) || ~isreal(hi) || any(~isfinite(lo(:))) || ...
        any(~isfinite(hi(:))) || any(lo(:)>hi(:))
    error('abcCert:Interval','An interval operation produced an invalid or unbounded result.');
end
end

function report = selftest_local()
% These tests exercise geometry rejection and interpolation near an edge.
% The coarse fan is intentionally NOT used for a dimension certificate.
n=16;
angle=(0:n-1)'*(2*pi/n);
P=[0,0; .205*cos(angle),.205*sin(angle)];
T=[ones(n,1),(2:n+1)',[3:n+1,2]'];
[T,g]=geometry_local(P,T);
assert(g.verified && g.boundaryDistanceLower>0.2);
DT=triangulation(T,P);
qx=midrad(.05,1e-12); qy=midrad(0,1e-12);
[cellId,bc]=pointLocation(DT,[mid(qx),mid(qy)]);
nodes=DT.ConnectivityList(cellId,:);
v=ones(size(P,1),1);
val=p1_value_local(P,nodes,bc,v,qx,qy,lipschitz_local(P,T,v));
assert(inf(val)<=1 && sup(val)>=1);
v=P(:,1); % Its P1 interpolant is exactly the x coordinate.
val=p1_value_local(P,nodes,bc,v,qx,qy,lipschitz_local(P,T,v));
assert(inf(val)<=inf(qx) && sup(val)>=sup(qx));
expect_failure_local(@() geometry_local(P*(.19/.205),T),'abcCert:Geometry');
expect_failure_local(@() geometry_local(P*(.22/.205),T),'abcCert:Geometry');
expect_failure_local(@() geometry_local(P,[T;T(1,:)]),'abcCert:Geometry');
analytic_local();
fprintf('INTLAB self-tests passed; no dimension endpoint was certified by this self-test.\n');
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
