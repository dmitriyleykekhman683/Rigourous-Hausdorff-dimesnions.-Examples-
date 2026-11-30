function cert=certify_schottky3d_intlab(mesh,tLower,tUpper,vLower,vUpper,opts)
%CERTIFY_SCHOTTKY3D_INTLAB Verified bracket for the paper's four-ball system.
%
% Initialize INTLAB with startintlab. Given the candidate driver's data:
%   cert=certify_schottky3d_intlab(DT,sl,su,l_vec,u_vec);
%   assert(cert.certified,'The bracket was not certified.');
%   infsup(cert.dimension)
%
% mesh is a four-element cell array, in center order
%   (3/4)*[1 1 1;1 -1 -1;-1 1 -1;-1 -1 1].
% Each item is either a MATLAB triangulation with four-node tetrahedra, or
% a scalar struct with p (Ni-by-3 double) and tet (NTi-by-4 double indices).
% Test vectors use this component order and unchanged local node ordering.
% Mesh coordinates, positive vectors and numeric endpoints are frozen as
% EXACT stored binary64 values. Endpoint strings denote exact decimals.
% Require verified 0<tLower<tUpper<47/100.
%
% Fixed system: radius 1/2 and all 12 branches, i~=j,
%   g_j(x)=c_j+(1/4)*(x-c_j)/|x-c_j|^2,
%   ||Dg_j(x)||=(1/4)/|x-c_j|^2.
% This uses the conformal operator norm, NOT the Jacobian determinant.
% Constants are rebuilt from exact integers; no approximate matrix is trusted.
%
% Options: ChunkSize (positive double integer, default 4096),
%          Verbose (logical scalar, default true),
%          KeepResiduals (logical scalar, default false).
%
% Geometry certificate (independent of PDE Toolbox): positive tetrahedron
% orientations; cancellation of internal oriented faces; one connected,
% closed, oriented boundary 2-manifold with circular vertex links and Euler
% characteristic 2; outward boundary planes beyond the phase ball; and a
% VERIFIED radial solid-angle degree equal to one. The radial boundary map
% is then a homeomorphism. The positive tetrahedron chain and boundary degree
% give a nonoverlapping, gap-free conforming mesh of its star-shaped domain.
% Convexity of the polygonal domain is NOT assumed. All vertices must lie in
% S_i=B(c_i,51/100). Actual translated coordinates are checked in each ball.
% Matching connectivity can reuse ONLY the already checked combinatorics.
%
% A verified bound on each P1 gradient supplies a Lipschitz bound on the
% convex PHASE BALL, which is contained in the certified mesh. pointLocation
% chooses an auxiliary convex combination q0, not a certified image cell.
% q0 is separately proved to lie in the target phase ball. The correction
% L*|g_j(x)-q0| encloses interpolation even on tetrahedron faces/edges.
%
% With epsBar >= (9*414/16)*exp(34*hBar)*hBar^2 < 1, certify
%   M(tLower)*vLower-(1+epsBar)*vLower > 0,
%   M(tUpper)*vUpper-(1-epsBar)*vUpper < 0.
% These strict inequalities imply tLower<dimension<tUpper by the paper.
% Products are recomputed from the original formulas with interval arithmetic.
% Neither eigs, fzero, pointLocation nor PDE mesh generation is trusted as a
% verified numerical calculation. Integer sorting/graph connectivity are
% discrete combinatorial operations; the INTLAB runtime must be supported.
%
% Invalid/unverified geometry throws; inconclusive endpoint tests return
% cert.certified=false. The dimension field exists ONLY when both pass.
% Use INTLAB interval display rather than rounding final endpoints in fprintf.
%
% Run the supplied runtime tests first:
%   certify_schottky3d_intlab('selftest');
% No numerical dimension bracket was certified in the authoring workspace:
% MATLAB/INTLAB were unavailable there. Syntax and independent interval/formula
% tests are distinct from running these MATLAB/INTLAB runtime tests.
% Geometry background: Y. Lipman, SIAM J. Imaging Sci. 7 (2014), 1263--1283,
% doi:10.1137/130939754 (positive simplices and boundary degree).
% Solid angles: Van Oosterom--Strackee, The solid angle of a plane triangle.

try
    savedRound=getround;
    roundingCleanup=onCleanup(@() setround(savedRound)); %#ok<NASGU>
    setround(0);
    intval(1);
catch ME
    error('schottky3dCert:INTLAB', ...
        'Initialize INTLAB with startintlab. Original error: %s',ME.message);
end
if nargin==1 && (ischar(mesh)||isstring(mesh)) && strcmpi(mesh,'selftest')
    cert=selftest_local();
    return
end
narginchk(5,6);
if nargin<6, opts=struct; end
opts=options_local(opts);
if ~iscell(mesh) || numel(mesh)~=4
    error('schottky3dCert:Input','Supply four component meshes in a cell array.');
end
P=cell(4,1); T=cell(4,1); N=zeros(4,1);
for i=1:4
    if isa(mesh{i},'triangulation')
        P{i}=mesh{i}.Points; T{i}=mesh{i}.ConnectivityList;
    elseif isstruct(mesh{i}) && isscalar(mesh{i}) && ...
            isfield(mesh{i},'p') && isfield(mesh{i},'tet')
        P{i}=mesh{i}.p; T{i}=mesh{i}.tet;
    else
        error('schottky3dCert:Input','Each mesh must be a triangulation or have p/tet.');
    end
    validateattributes(P{i},{'double'},{'real','finite','2d'});
    validateattributes(T{i},{'double'},{'real','finite','2d','integer','positive'});
    if size(P{i},2)~=3 || size(T{i},2)~=4
        error('schottky3dCert:Input','Expected three coordinates and four-node tetrahedra.');
    end
    N(i)=size(P{i},1);
end
offset=[0;cumsum(N)];
vLower=vector_local(vLower,offset(end),'vLower');
vUpper=vector_local(vUpper,offset(end),'vUpper');
tL=endpoint_local(tLower); tU=endpoint_local(tUpper);
analytic=analytic_local();
if inf(tL)<=0 || sup(tL)>=inf(tU) || sup(tU)>=inf(analytic.tCap)
    error('schottky3dCert:Parameter','Require verified 0<tLower<tUpper<0.47.');
end

geometry=cell(4,1); DT=cell(4,1); topology=[];
LLower=zeros(4,1); LUpper=zeros(4,1);
rangeLower=zeros(4,2); rangeUpper=zeros(4,2);
for i=1:4
    if opts.Verbose
        fprintf('Certifying tetrahedral geometry and P1 gradients: ball %d/4...\n',i);
    end
    [T{i},geometry{i},topology]=geometry_local(P{i},T{i}, ...
        analytic.centers(i,:),analytic,opts,topology);
    DT{i}=triangulation(T{i},P{i});
    LLower(i)=lipschitz_local(P{i},T{i},vLower,offset(i),opts.ChunkSize);
    LUpper(i)=lipschitz_local(P{i},T{i},vUpper,offset(i),opts.ChunkSize);
    ids=offset(i)+(1:N(i));
    rangeLower(i,:)=[min(vLower(ids)),max(vLower(ids))];
    rangeUpper(i,:)=[min(vUpper(ids)),max(vUpper(ids))];
end
clear topology
hBar=max(cellfun(@(g)g.hUpper,geometry));
epsI=(intval(9)*414/16)*exp(34*intval(hBar))*intval(hBar)^2;
finite_interval_local(epsI);
epsBar=sup(epsI);
if ~(epsBar>=0 && epsBar<1)
    error('schottky3dCert:MeshTooCoarse', ...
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
cert.verifier='certify_schottky3d_intlab, version 1.0';
cert.certified=lower.passed && upper.passed;
cert.tLower=tL; cert.tUpper=tU;
cert.geometry=geometry; cert.analytic=analytic;
cert.interpolationErrorUpper=epsBar;
cert.lower=lower; cert.upper=upper;
cert.inputInterpretation= ...
    'Mesh/vectors/numeric endpoints: exact binary64; inversion coefficients: exact rationals.';
cert.matlabVersion=version;
if cert.certified
    cert.dimension=infsup(inf(tL),sup(tU));
    if opts.Verbose
        fprintf('CERTIFIED 3D Schottky dimension enclosure (INTLAB output):\n');
        infsup(cert.dimension)
    end
elseif opts.Verbose
    fprintf(['NOT CERTIFIED: a strict interval endpoint test is inconclusive.\n' ...
        'Widen the candidate bracket or improve the positive test vectors.\n']);
end
end

function opts=options_local(opts)
if ~isstruct(opts) || ~isscalar(opts)
    error('schottky3dCert:Input','opts must be a scalar struct.');
end
allowed={'ChunkSize','Verbose','KeepResiduals'};
if any(~ismember(fieldnames(opts),allowed))
    error('schottky3dCert:Input','Unknown option.');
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
v=full(v(:));
end

function t=endpoint_local(x)
if isstring(x) && isscalar(x), x=char(x); end
if ischar(x) && isrow(x)
    x=strtrim(x);
    if isempty(regexp(x,'^[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?$','once'))
        error('schottky3dCert:Input','An endpoint must be one decimal number.');
    end
    t=intval(x);
elseif isa(x,'double') && isscalar(x) && isreal(x) && isfinite(x)
    t=intval(x);
else
    error('schottky3dCert:Input','Endpoints must be scalar doubles or decimal strings.');
end
finite_interval_local(t);
end

function a=analytic_local()
one=intval(1); r=one/2; r2=one/4;
centers=(intval(3)/4)*intval([1 1 1;1 -1 -1;-1 1 -1;-1 -1 1]);
% Pairwise squared center distances are exactly 9/2 for these rational centers.
d=sqrt(intval(9)/2);
Sradius=intval(51)/100; Wradius=intval(21)/20;
eta=intval(27)/50; t0=intval(47)/100;
if sup(2*Wradius)>=inf(d) || inf(d-Wradius)<=0
    error('schottky3dCert:Analytic','Disjoint conformal neighborhoods unverified.');
end
imageW=r2/(d-Wradius); imageS=r2/(d-Sradius);
if sup(imageW)>=inf(Wradius) || sup(imageS)>=inf(r)
    error('schottky3dCert:Analytic','The neighborhood/image inclusion is unverified.');
end
kappa=r2/(d-r)^2;
pressureSum=3*exp(t0*log(kappa));
if sup(kappa)>=1 || sup(pressureSum)>=1
    error('schottky3dCert:Analytic','The a priori dimension cap is unverified.');
end
u=intval(3)/10; s=intval(31)/100;
if sup(u)>=inf(s) || sup(s)>=inf(sqrt(intval(2))-1)
    error('schottky3dCert:Analytic','Invalid derivative-bound parameters.');
end
c=one/(one-s*(2+s)); factor=exp(t0*log(c));
grad=3*factor/(u*eta); hess=6*factor/(u*eta)^2;
if sup(grad)>=34 || sup(hess)>=414
    error('schottky3dCert:Analytic','The derivative constants are unverified.');
end
a=struct('centers',centers,'radius',r,'radiusSquared',r2, ...
    'extensionRadius',Sradius,'conformalRadius',Wradius, ...
    'extensionMargin',eta,'tCap',t0,'centerDistance',d, ...
    'gradientUpper',sup(grad),'hessianUpper',sup(hess), ...
    'pressureSumUpper',sup(pressureSum),'imageRadiusUpper',sup(imageS), ...
    'neighborhoodImageRadiusUpper',sup(imageW));
end

function C=cross3_local(A,B)
C=[A(:,2).*B(:,3)-A(:,3).*B(:,2), ...
   A(:,3).*B(:,1)-A(:,1).*B(:,3), ...
   A(:,1).*B(:,2)-A(:,2).*B(:,1)];
end

function d=dot3_local(A,B)
d=A(:,1).*B(:,1)+A(:,2).*B(:,2)+A(:,3).*B(:,3);
end

function n=norm2_local(X)
% Dependency-aware squares keep the lower bound nonnegative near zero.
% Multiplying X(:,k).*X(:,k) could produce a negative interval lower bound.
n=X(:,1).^2+X(:,2).^2+X(:,3).^2;
end

function X=relative_local(P,center)
X=intval(P);
for k=1:3, X(:,k)=X(:,k)-center(k); end
end

function [a,b,c,d]=tetra_data_local(P,T)
a=intval(P(T(:,2),:))-intval(P(T(:,1),:));
b=intval(P(T(:,3),:))-intval(P(T(:,1),:));
c=intval(P(T(:,4),:))-intval(P(T(:,1),:));
d=dot3_local(a,cross3_local(b,c));
end

function finite_interval_local(x)
lo=inf(x); hi=sup(x);
if ~isreal(lo) || ~isreal(hi) || any(~isfinite(lo(:))) || ...
        any(~isfinite(hi(:))) || any(lo(:)>hi(:))
    error('schottky3dCert:Interval','An interval is invalid or unbounded.');
end
end

function [T,g,topology]=geometry_local(P,T,center,a,opts,topology)
N=size(P,1); NT=size(T,1);
if N<4 || NT<1 || any(T(:)>N) || ...
        size(unique(P,'rows'),1)~=N || numel(unique(T(:)))~=N || ...
        N+12*NT>=flintmax/2 || ...
        any(T(:,1)==T(:,2) | T(:,1)==T(:,3) | T(:,1)==T(:,4) | ...
            T(:,2)==T(:,3) | T(:,2)==T(:,4) | T(:,3)==T(:,4))
    error('schottky3dCert:Geometry','Invalid vertex or tetrahedron list.');
end
hBar=0; volumeLower=Inf;
for first=1:opts.ChunkSize:NT
    ids=first:min(first+opts.ChunkSize-1,NT);
    [x,y,z,detI]=tetra_data_local(P,T(ids,:));
    finite_interval_local(detI);
    pos=inf(detI)>0; neg=sup(detI)<0;
    if any(~(pos|neg))
        error('schottky3dCert:Geometry','A tetrahedron orientation is unverified.');
    end
    swap=ids(neg);
    T(swap,[2,3])=T(swap,[3,2]);
    volumeLower=min(volumeLower,min(inf(abs(detI))));
    E=[x;y;z;y-x;z-x;z-y];
    lengths=sqrt(norm2_local(E));
    finite_interval_local(lengths);
    hBar=max(hBar,max(sup(lengths)));
end
reused=~isempty(topology) && topology.nodeCount==N && isequal(topology.tet,T);
if ~reused
    if opts.Verbose, fprintf('  Checking oriented face and boundary combinatorics...\n'); end
    topology=topology_local(T,N);
end

% Every tetrahedron lies in S_i if all its vertices do, since S_i is convex.
outerUpper=0;
for first=1:opts.ChunkSize:N
    ids=first:min(first+opts.ChunkSize-1,N);
    X=relative_local(P(ids,:),center);
    norm2=norm2_local(X);
    margin=a.extensionRadius^2-norm2;
    finite_interval_local(margin);
    if any(inf(margin)<0)
        error('schottky3dCert:Geometry','Could not prove X_i^h subset S_i.');
    end
    outerUpper=max(outerUpper,max(sup(sqrt(norm2))));
end
if opts.Verbose, fprintf('  Verifying outward planes and radial boundary degree...\n'); end
b=boundary_geometry_local(P,topology.boundary,center,a.radius,opts.ChunkSize);
g=struct('verified',true,'nodeCount',N,'tetrahedronCount',NT, ...
    'boundaryFaceCount',size(topology.boundary,1), ...
    'boundaryVertexCount',topology.boundaryVertexCount, ...
    'boundaryEulerCharacteristic',topology.boundaryEulerCharacteristic, ...
    'topologyReused',reused,'hUpper',hBar, ...
    'minimumSixfoldTetrahedronVolumeLower',volumeLower, ...
    'boundaryPlaneDistanceLower',b.planeDistanceLower, ...
    'radialBoundaryDegree',b.degree,'solidAngleSum',b.solidAngleSum, ...
    'outerRadiusUpper',outerUpper);
end

function topology=topology_local(T,N)
% Boundary of a positively oriented [1,2,3,4] tetrahedron:
% [2,3,4] - [1,3,4] + [1,2,4] - [1,2,3].
F=[T(:,[2,3,4]);T(:,[1,4,3]);T(:,[1,2,4]);T(:,[1,3,2])];
[uniqueF,~,which]=unique(sort(F,2),'rows');
counts=accumarray(which,1,[size(uniqueF,1),1]);
inversions=double(F(:,1)>F(:,2))+double(F(:,1)>F(:,3))+double(F(:,2)>F(:,3));
signs=1-2*mod(inversions,2);
balance=accumarray(which,signs,[size(uniqueF,1),1]);
if any(counts>2) || any(balance(counts==2)~=0)
    error('schottky3dCert:Geometry','Tetrahedron faces do not cancel consistently.');
end
B=F(counts(which)==1,:);
clear F uniqueF which counts inversions signs balance
NF=size(B,1);
if NF<4
    error('schottky3dCert:Geometry','The boundary must be a closed surface.');
end

% Validate a connected, closed, oriented triangular boundary 2-manifold.
directed=[B(:,[1,2]);B(:,[2,3]);B(:,[3,1])];
[edges,~,which]=unique(sort(directed,2),'rows');
counts=accumarray(which,1,[size(edges,1),1]);
signs=2*(directed(:,1)<directed(:,2))-1;
balance=accumarray(which,signs,[size(edges,1),1]);
if any(counts~=2) || any(balance~=0)
    error('schottky3dCert:Geometry','Boundary edges must occur twice with opposite directions.');
end
vertices=unique(B(:));
chi=numel(vertices)-size(edges,1)+NF;
if chi~=2
    error('schottky3dCert:Geometry','Boundary Euler characteristic must be two.');
end

% Corner graph: face corners at a fixed mesh vertex are connected across
% their two incident edges. One component per mesh vertex means that every
% vertex link is a single cycle, excluding pinched/nonmanifold vertices.
corners=reshape(1:3*NF,NF,3);
endpointCorners=[corners(:,[1,2]);corners(:,[2,3]);corners(:,[3,1])];
swap=directed(:,1)>directed(:,2);
endpointCorners(swap,:)=endpointCorners(swap,[2,1]);
[~,order]=sort(which);
first=order(1:2:end); second=order(2:2:end);
S=[endpointCorners(first,1);endpointCorners(first,2)];
U=[endpointCorners(second,1);endpointCorners(second,2)];
cornerGraph=graph(S,U,[],3*NF);
labels=conncomp(cornerGraph); labels=labels(:);
small=accumarray(B(:),labels,[N,1],@min,0);
large=accumarray(B(:),labels,[N,1],@max,0);
if any(small(vertices)~=large(vertices))
    error('schottky3dCert:Geometry','A boundary vertex link is not a single cycle.');
end
clear cornerGraph labels small large corners endpointCorners S U
faceGraph=graph(mod(first-1,NF)+1,mod(second-1,NF)+1,[],NF);
labels=conncomp(faceGraph);
if any(labels~=labels(1))
    error('schottky3dCert:Geometry','The boundary surface is disconnected.');
end
topology=struct('tet',T,'nodeCount',N,'boundary',B, ...
    'boundaryVertexCount',numel(vertices),'boundaryEulerCharacteristic',chi);
end

function g=boundary_geometry_local(P,F,center,radius,chunk)
% The radial projection of the oriented boundary to the unit sphere is
% continuous. Positive outward face determinants give positive local degrees
% (also across edges and at vertices, using the checked manifold links).
% The sum of oriented solid angles is 4*pi*integer_degree. Isolating integer
% 1 proves radial injectivity and thus an embedded star-shaped boundary.
% The positive tetrahedron chain then has winding/multiplicity 1 inside and
% 0 outside. Internal face cancellation excludes gaps or extra interfaces.
% This is why determinant positivity alone is NOT used as a mesh certificate.

omegaSum=intval(0); distanceLower=Inf;
for first=1:chunk:size(F,1)
    ids=first:min(first+chunk-1,size(F,1));
    f=F(ids,:);
    A=relative_local(P(f(:,1),:),center);
    B=relative_local(P(f(:,2),:),center);
    C=relative_local(P(f(:,3),:),center);
    normal=cross3_local(B-A,C-A);
    normalLength=sqrt(norm2_local(normal));
    signed=dot3_local(A,normal);
    finite_interval_local(normalLength); finite_interval_local(signed);
    if any(inf(normalLength)<=0)
        error('schottky3dCert:Geometry','A boundary face is degenerate.');
    end
    margin=signed-radius.*normalLength;
    finite_interval_local(margin);
    if any(inf(margin)<=0)
        error('schottky3dCert:Geometry', ...
            'An outward face plane was not verified beyond the phase ball.');
    end
    distanceLower=min(distanceLower,min(inf(signed./normalLength)));
    na=sqrt(norm2_local(A)); nb=sqrt(norm2_local(B)); nc=sqrt(norm2_local(C));
    denominator=na.*nb.*nc+dot3_local(A,B).*nc+ ...
        dot3_local(B,C).*na+dot3_local(C,A).*nb;
    finite_interval_local(denominator);
    if any(inf(denominator)<=0)
        error('schottky3dCert:Geometry', ...
            'A boundary triangle is too large for the verified solid-angle formula.');
    end
    % Van Oosterom--Strackee formula; positive denominator fixes atan branch.
    omega=2*atan(signed./denominator);
    finite_interval_local(omega);
    if any(inf(omega)<=0)
        error('schottky3dCert:Geometry','Positive solid angles were not verified.');
    end
    omegaSum=omegaSum+sum(omega);
end
degree=omegaSum/(4*intval('pi'));
finite_interval_local(degree);
if inf(degree)<=0.5 || sup(degree)>=1.5
    error('schottky3dCert:Geometry','The radial boundary degree could not be certified as one.');
end
g=struct('planeDistanceLower',distanceLower,'degree',degree,'solidAngleSum',omegaSum);
end

function L=lipschitz_local(P,T,v,offset,chunk)
L=0;
for first=1:chunk:size(T,1)
    ids=first:min(first+chunk-1,size(T,1)); S=T(ids,:);
    [a,b,c,d]=tetra_data_local(P,S);
    if any(inf(d)<=0)
        error('schottky3dCert:Geometry','The oriented determinant must be positive.');
    end
    dv2=intval(v(offset+S(:,2)))-intval(v(offset+S(:,1)));
    dv3=intval(v(offset+S(:,3)))-intval(v(offset+S(:,1)));
    dv4=intval(v(offset+S(:,4)))-intval(v(offset+S(:,1)));
    bc=cross3_local(b,c); ca=cross3_local(c,a); ab=cross3_local(a,b);
    G=intval(zeros(numel(ids),3));
    for k=1:3
        G(:,k)=(dv2.*bc(:,k)+dv3.*ca(:,k)+dv4.*ab(:,k))./d;
    end
    normG=sqrt(norm2_local(G));
    finite_interval_local(normG);
    L=max(L,max(sup(normG)));
end
end

function result=endpoint_test_local(DT,P,N,offset,v,t,epsBar,L,vrange,kind,a,opts)
minResidual=Inf; maxResidual=-Inf; minRatio=Inf; maxRatio=-Inf;
badRows=[];
if opts.KeepResiduals
    resLo=zeros(offset(end),1); resHi=resLo;
end
for i=1:4
    for first=1:opts.ChunkSize:N(i)
        local=first:min(first+opts.ChunkSize-1,N(i));
        globalIds=offset(i)+local;
        X=intval(P{i}(local,:));
        product=intval(zeros(numel(local),1));
        for j=1:4
            if i==j, continue; end
            [Q,Dphi]=branch_local(X,j,a);
            [cellId,bc]=pointLocation(DT{j},mid(Q));
            if any(~isfinite(cellId)) || any(~isfinite(bc(:))) || ...
                    any(cellId<1 | cellId>size(DT{j}.ConnectivityList,1) | cellId~=fix(cellId))
                error('schottky3dCert:PointLocation', ...
                    'Could not choose an auxiliary tetrahedron on target ball %d.',j);
            end
            nodes=DT{j}.ConnectivityList(cellId,:);
            value=p1_value_local(P{j},nodes,bc,v,offset(j),Q, ...
                L(j),vrange(j,:),a.centers(j,:),a.radiusSquared);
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

function [Q,Dphi]=branch_local(X,j,a)
V=relative_local(X,a.centers(j,:));
den=norm2_local(V);
finite_interval_local(den);
if any(inf(den)<=0)
    error('schottky3dCert:Derivative','A branch denominator may vanish.');
end
Dphi=a.radiusSquared./den;
Q=intval(zeros(size(X)));
for k=1:3, Q(:,k)=a.centers(j,k)+Dphi.*V(:,k); end
finite_interval_local(Q); finite_interval_local(Dphi);
if any(inf(Dphi)<=0)
    error('schottky3dCert:Derivative','Derivative positivity is unverified.');
end
end

function value=p1_value_local(P,nodes,bc,v,offset,Q,L,vrange,center,r2)
% Clip/normalize auxiliary weights only to select an exact convex combination
% q0 inside the chosen valid tetrahedron. No exact image location is assumed.
b=max(bc,0);
den=intval(b(:,1))+intval(b(:,2))+intval(b(:,3))+intval(b(:,4));
if any(inf(den)<=0)
    error('schottky3dCert:PointLocation','Auxiliary weights have zero total.');
end
q0=intval(zeros(size(nodes,1),3)); v0=intval(zeros(size(nodes,1),1));
for k=1:4
    bk=intval(b(:,k));
    for dim=1:3
        q0(:,dim)=q0(:,dim)+bk.*intval(P(nodes(:,k),dim));
    end
    v0=v0+bk.*intval(v(offset+nodes(:,k)));
end
for dim=1:3, q0(:,dim)=q0(:,dim)./den; end
v0=v0./den;
% Both the true branch image and q0 must lie in the convex phase ball.
% The former follows from the analytic S_i->B_j inclusion; verify the latter.
V=relative_local(q0,center);
margin=r2-norm2_local(V);
finite_interval_local(margin);
if any(inf(margin)<=0)
    error('schottky3dCert:ReferencePoint', ...
        'The auxiliary point is not verified inside the target phase ball.');
end
delta=Q-q0;
distance=sqrt(norm2_local(delta));
correction=intval(L).*distance;
finite_interval_local(correction);
radius=sup(correction);
value=v0+infsup(-radius,radius);
% The independent global nodal range is also valid for any P1 value.
lo=max(inf(value),vrange(1)); hi=min(sup(value),vrange(2));
if any(lo>hi)
    error('schottky3dCert:Internal','Inconsistent P1 value enclosures.');
end
value=infsup(lo,hi);
finite_interval_local(value);
end

function report=selftest_local()
% A fine spherical surface with a COARSE radial tetrahedral fan validates
% topology/geometry/interpolation, without claiming a dimension certificate.
% Fan element diameters are ~.505 and do not meet the production error bound.
opts=options_local(struct('Verbose',false)); a=analytic_local();
zeroBox=[midrad(0,1e-12),midrad(0,1e-12),midrad(0,1e-12)];
assert(inf(norm2_local(zeroBox))>=0);
[V,F]=sphere_surface_local(4);
template=[zeros(1,3); .505*V];
T=[ones(size(F,1),1),F+1];
% Explicitly exercise normalization of mixed tetrahedron orientations.
T(1:2:end,[2,3])=T(1:2:end,[3,2]);
allP=cell(4,1); allDT=cell(4,1); counts=zeros(4,1); topology=[];
for i=1:4
    center=mid(a.centers(i,:)); P=template+center;
    [Tc,g,topology]=geometry_local(P,T,a.centers(i,:),a,opts,topology);
    assert(g.verified && g.boundaryPlaneDistanceLower>0.5);
    assert(inf(g.radialBoundaryDegree)<=1 && sup(g.radialBoundaryDegree)>=1);
    DT=triangulation(Tc,P);
    allP{i}=P; allDT{i}=DT; counts(i)=size(P,1);
    Q=intval(center)+[midrad(.05,1e-12),midrad(0,1e-12),midrad(0,1e-12)];
    [cellId,bc]=pointLocation(DT,mid(Q));
    nodes=DT.ConnectivityList(cellId,:);
    v=ones(size(P,1),1);
    val=p1_value_local(P,nodes,bc,v,0,Q, ...
        lipschitz_local(P,Tc,v,0,opts.ChunkSize),[min(v),max(v)], ...
        a.centers(i,:),a.radiusSquared);
    assert(inf(val)<=1 && sup(val)>=1);
    v=P(:,1);
    L=lipschitz_local(P,Tc,v,0,opts.ChunkSize);
    val=p1_value_local(P,nodes,bc,v,0,Q,L,[min(v),max(v)], ...
        a.centers(i,:),a.radiusSquared);
    assert(inf(val)<=inf(Q(1)) && sup(val)>=sup(Q(1)));
    % Deliberately wrong tetrahedron: the auxiliary point remains in B_i.
    val=p1_value_local(P,Tc(10,:),[1,-1,1,1],v,0,Q,L, ...
        [min(v),max(v)],a.centers(i,:),a.radiusSquared);
    assert(inf(val)<=inf(Q(1)) && sup(val)>=sup(Q(1)));
    % An auxiliary point on a boundary face is outside B_i: require rejection.
    expect_failure_local(@() p1_value_local(P,Tc(10,:),[0,1,1,1],v,0,Q,L, ...
        [min(v),max(v)],a.centers(i,:),a.radiusSquared), ...
        'schottky3dCert:ReferencePoint');
    inner=center+.98*(P-center); outer=center+1.02*(P-center);
    expect_failure_local(@() geometry_local(inner,T,a.centers(i,:),a,opts,[]), ...
        'schottky3dCert:Geometry');
    expect_failure_local(@() geometry_local(outer,T,a.centers(i,:),a,opts,[]), ...
        'schottky3dCert:Geometry');
    expect_failure_local(@() geometry_local(P,[T;T(1,:)],a.centers(i,:),a,opts,[]), ...
        'schottky3dCert:Geometry');
    expect_failure_local(@() boundary_geometry_local(P, ...
        [topology.boundary;topology.boundary],a.centers(i,:),a.radius,opts.ChunkSize), ...
        'schottky3dCert:Geometry');
end
% Synthetic epsBar=0 tests exercise signs and inconclusive outcomes ONLY.
% Zero is NOT a valid interpolation error for these coarse fan meshes.
offset=[0;cumsum(counts)]; v=ones(offset(end),1);
L=zeros(4,1); range=ones(4,2);
low=endpoint_test_local(allDT,allP,counts,offset,v,intval(0),0,L,range,+1,a,opts);
up=endpoint_test_local(allDT,allP,counts,offset,v,a.tCap,0,L,range,-1,a,opts);
badlow=endpoint_test_local(allDT,allP,counts,offset,v,a.tCap,0,L,range,+1,a,opts);
badup=endpoint_test_local(allDT,allP,counts,offset,v,intval(0),0,L,range,-1,a,opts);
assert(low.passed && up.passed && ~badlow.passed && ~badup.passed);
endpoint_local('0.38'); endpoint_local(0.38);
fprintf('3D INTLAB self-tests passed; no dimension endpoint was certified.\n');
report=struct('selftestsPassed',true,'dimensionCertified',false);
end

function [V,F]=sphere_surface_local(level)
% Octahedral spherical refinement. Used ONLY for self-tests, never as trusted
% geometry: the normal production checker validates every generated datum.
V=[1 0 0;-1 0 0;0 1 0;0 -1 0;0 0 1;0 0 -1];
F=zeros(8,3); n=0;
for i=1:2
    for j=3:4
        for k=5:6
            n=n+1; f=[i,j,k];
            if det(V(f,:))<0, f=f([1,3,2]); end
            F(n,:)=f;
        end
    end
end
for it=1:level
    nf=size(F,1); nv=size(V,1);
    directed=[F(:,[1,2]);F(:,[2,3]);F(:,[3,1])];
    [E,~,which]=unique(sort(directed,2),'rows');
    midpoints=V(E(:,1),:)+V(E(:,2),:);
    midpoints=midpoints./sqrt(sum(midpoints.^2,2));
    V=[V;midpoints]; %#ok<AGROW>
    ab=nv+which(1:nf); bc=nv+which(nf+1:2*nf); ca=nv+which(2*nf+1:3*nf);
    F=[F(:,1),ab,ca;ab,F(:,2),bc;ca,bc,F(:,3);ab,bc,ca];
end
end

function expect_failure_local(f,id)
failed=false;
try
    f();
catch ME
    if ~strcmp(ME.identifier,id), rethrow(ME); end
    failed=true;
end
assert(failed,'An invalid geometry/reference was incorrectly accepted.');
end
