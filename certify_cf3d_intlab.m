function cert=certify_cf3d_intlab(mesh,tLower,tUpper,vLower,vUpper,config,opts)
%CERTIFY_CF3D_INTLAB Independent 3D continued-fraction dimension certificate.
% startintlab
% cert=certify_cf3d_intlab(mesh3D,sl,su,l_vec,u_vec, ...
%       struct('SystemMode','five','R',40,'TailStrategy','cutoff'));
% A dimension enclosure exists ONLY if cert.certified is true.
%
% Exact maps phi_e(x)=(x+e)/|x+e|^2; weights |x+e|^(-2*t), not determinant
% weights. 'five' is the paper's five-generator example; 'lattice' retains
% e in {1,2,...} x Z^2 with |e|<R+2 and bounds the infinite remainder.
% Mesh doubles, positive vectors and numeric endpoints are exact binary64;
% decimal endpoint strings are exact decimals enclosed by INTLAB.
% Geometry is verified independently using positive tetrahedron chains,
% an oriented boundary sphere and radial solid-angle degree one. Flat
% x1=0 faces use an exact supporting-halfspace argument. No mesh convexity
% is assumed. Auxiliary P1 evaluation points are separately proved to lie
% in the convex PHASE BALL, where verified gradient bounds imply Lipschitz
% continuity. Slight inward nudging of heuristic points handles images on
% the phase-ball boundary; its full displacement is included in the error.
% Mobius bounds uniform for 0<=t<=3, eta=49/50:
% C0=6/eta, CH=42/eta^2, where CH bounds the Hessian OPERATOR norm.
% Global epsBar >=(3*CH/16)*exp(C0*hUpper)*hUpper^2, hUpper<=1/100.
% Version 1.1 independently rebuilds these sharper interval bounds and
% the matching tail factor. C2 in metadata is a legacy alias for CH.
% MATLAB/INTLAB execution was unavailable in the authoring environment.
% Upper tail bounds the exact omitted eigenfunction and is added after the
% retained interpolation correction. No eigs or floating cache is trusted.
% Config: SystemMode='five'|'lattice'|'box', R=40, TailStrategy='cutoff'|'paper'.
% 'box' reproduces the original finite rectangular alphabet, without a tail.
% Options: ChunkSize=4096, Verbose=true, KeepResiduals=false,
% AuxiliaryShrink=2^-36 (heuristic only; inclusion is independently checked).
% All interval calculations are serial. Run certify_cf3d_intlab('selftest').
% MATLAB/INTLAB execution was unavailable in the authoring environment.
try
    savedRound=getround;roundCleanup=onCleanup(@() setround(savedRound)); %#ok<NASGU>
    setround(0);intval(1);
catch ME,error('cf3dCert:INTLAB','Initialize INTLAB with startintlab. Original error: %s',ME.message);end
if nargin==1&&(ischar(mesh)||isstring(mesh))&&strcmpi(mesh,'selftest'),cert=selftest_local();return;end
narginchk(5,7);
if nargin<6||isempty(config),config=struct;end
if nargin<7||isempty(opts),opts=struct;end
cfg=configuration_local(config);opts=options_local(opts);
if isa(mesh,'triangulation'),P=mesh.Points;T=mesh.ConnectivityList;
elseif isstruct(mesh)&&isscalar(mesh)&&isfield(mesh,'p')&&isfield(mesh,'tet'),P=mesh.p;T=mesh.tet;
else,error('cf3dCert:Input','Supply a triangulation or scalar struct with p/tet.');end
validateattributes(P,{'double'},{'real','finite','2d'});
validateattributes(T,{'double'},{'real','finite','integer','positive','2d'});
if size(P,2)~=3||size(T,2)~=4,error('cf3dCert:Input','Expected 3 coordinates and 4-node tetrahedra.');end
N=size(P,1);vLower=vector_local(vLower,N,'vLower');vUpper=vector_local(vUpper,N,'vUpper');
tL=endpoint_local(tLower);tU=endpoint_local(tUpper);minimum=0;if cfg.infinite,minimum=1.5;end
if inf(tL)<=minimum||sup(tL)>=inf(tU)||sup(tU)>3
    error('cf3dCert:Parameter','Require 0<tLower<tUpper<=3; infinite lattice requires tLower>3/2.');
end
a=analytic_local();
if opts.Verbose,fprintf('INTLAB: verifying all tetrahedra, flat cap and radial boundary degree...\n');end
[T,geometry,topology]=geometry_local(P,T,a.center,a,opts,[]);clear topology
if geometry.hUpper>inf(a.epsilon),error('cf3dCert:MeshTooCoarse','Verified hUpper must be <= exact 0.01.');end
epsI=interpolation_bound_local(intval(geometry.hUpper),a);
finite_interval_local(epsI);epsBar=sup(epsI);
if epsBar>=1,error('cf3dCert:MeshTooCoarse','Interpolation error must be below one.');end
origin=find(all(P==0,2));if numel(origin)~=1,error('cf3dCert:Geometry','An exact zero vertex is required.');end
alphabet=alphabet_local(cfg);
DT=triangulation(T,P);
LL=lipschitz_local(P,T,vLower,0,opts.ChunkSize);LU=lipschitz_local(P,T,vUpper,0,opts.ChunkSize);
tail=tail_local(tU,cfg,a,origin);
if opts.Verbose
    fprintf('Verified hUpper=%.17g; interpolation error upper=%.17g.\n',geometry.hUpper,epsBar);
    fprintf('Verifying lower endpoint using %d branches...\n',size(alphabet,1));
end
lower=endpoint_test_local(DT,P,T,vLower,tL,epsBar,LL,+1,alphabet,tail,a,opts);
if opts.Verbose,fprintf('Verifying upper endpoint including the verified tail...\n');end
upper=endpoint_test_local(DT,P,T,vUpper,tU,epsBar,LU,-1,alphabet,tail,a,opts);
cert=struct('verifier','certify_cf3d_intlab version 1.1 (Mobius Hessian bounds)','certified',lower.passed&&upper.passed, ...
    'configuration',rmfield(cfg,'infinite'),'tLower',tL,'tUpper',tU, ...
    'geometry',geometry,'analytic',a,'alphabet',alphabet,'originID',origin, ...
    'interpolationConvention','global maximum tetrahedron error', ...
    'interpolationFormula','3*CH/16*exp(C0*hUpper)*hUpper^2', ...
    'interpolationErrorUpper',epsBar,'tail',tail,'lower',lower,'upper',upper);
cert.inputInterpretation='Mesh/vectors/numeric endpoints exact binary64; strings exact decimals; translations exact integers.';
cert.matlabVersion=version;
if cert.certified
    cert.dimension=infsup(inf(tL),sup(tU));
    if opts.Verbose,fprintf('CERTIFIED 3D continued-fraction dimension enclosure:\n');infsup(cert.dimension);end
elseif opts.Verbose,fprintf('NOT CERTIFIED. Inspect endpoint residuals; widen the bracket or improve vectors.\n');end
end

function cfg=configuration_local(x)
if ~isstruct(x)||~isscalar(x),error('cf3dCert:Input','Configuration must be a scalar struct.');end
if any(~ismember(fieldnames(x),{'SystemMode','R','TailStrategy'})),error('cf3dCert:Input','Unknown configuration field.');end
cfg=x;
if ~isfield(cfg,'SystemMode'),cfg.SystemMode='five';end
if ~isfield(cfg,'R'),cfg.R=40;end
if ~isfield(cfg,'TailStrategy'),cfg.TailStrategy='cutoff';end
cfg.SystemMode=char(validatestring(cfg.SystemMode,{'five','lattice','box'}));
cfg.TailStrategy=char(validatestring(cfg.TailStrategy,{'cutoff','paper'}));
validateattributes(cfg.R,{'double'},{'scalar','finite','integer','>=',1,'<=',2^20-2});
cfg.infinite=strcmp(cfg.SystemMode,'lattice');
end

function e=interpolation_bound_local(h,a)
% Direct Hessian operator bound: tetrahedral simplex factor is 3/16.
h=intval(h);finite_interval_local(h);
if inf(h)<0,error('cf3dCert:Input','Negative mesh diameter.');end
e=(intval(3)/16)*a.hessianOperatorBound*exp(a.gradientBound*h)*h^2;
finite_interval_local(e);
end

function a=analytic_local()
one=intval(1);epsilon=one/100;deltaW=intval(99)/100;eta=deltaW-epsilon;
if inf(one-deltaW)<=0||inf(eta)<=0
    error('cf3dCert:Analytic','Invalid common-neighborhood margin.');
end
% In W, x1>-99/100 so phi_b(x) has positive first coordinate. The
% second inversion maps into Int(X), with no poles. On X the two-step
% derivative is <=1/4 by |a|+1/|a|>=2. Disjoint integer translates of
% Int(X) and inversion injectivity give OSC, inherited by paired branches.
% The same positive eigenfunction belongs to F_t and F_t^2. On Xh, x1>=0
% implies |phi_e(x)-(.5,0,0)|^2=.25+(1-x1-e1)/|x+e|^2<=.25.
% Every admissible paired word is Mobius, with constant weight or
% lambda^t*|x-a_word|^(-2*t). Its pole is outside W, so |x-a_word|>=eta
% on S. Differentiating gives |grad w|/w<=2*t/eta and
% ||Hessian w||_op/w<=2*t*(2*t+1)/eta^2. Positive Cesaro averages and
% their locally convergent analytic limits preserve these inequalities.
% The cap 3 covers every supported trial parameter, not just the dimension.
tcap=intval(3);
grad=2*tcap/eta;
second=2*tcap*(2*tcap+1)/eta^2;
finite_interval_local(grad);finite_interval_local(second);
root3=sqrt(intval(3));piI=4*atan(one);
Clat=4*piI*(1+root3)*(1+root3/4)^2;
a=struct('center',intval([.5 0 0]),'radius',one/2,'radiusSquared',one/4, ...
    'epsilon',epsilon,'extensionRadius',one/2+epsilon,'conformalRadius',one/2+deltaW, ...
    'extensionMargin',eta,'gradientUpper',sup(grad),'secondDerivativeUpper',sup(second), ...
    'C0',sup(grad),'C2',sup(second),'CH',sup(second), ...
    'gradientBound',grad,'hessianOperatorBound',second, ...
    'hessianOperatorUpper',sup(second),'parameterCap',3, ...
    'derivativeBoundConvention','Mobius gradient and Hessian operator norm', ...
    'latticeShellConstant',Clat,'twoStepDerivativeUpper',1/4);
end

function A=alphabet_local(cfg)
if strcmp(cfg.SystemMode,'five'),A=[1 0 0;1 1 0;1 -1 0;1 0 1;1 0 -1];return;end
if strcmp(cfg.SystemMode,'box')
    [m,n,p]=ndgrid(1:cfg.R,-cfg.R:cfg.R,-cfg.R:cfg.R);A=[m(:),n(:),p(:)];return
end
% 3*(R+2)^2<2^53 under the configuration bound, so all integer norms and
% the strict cutoff comparison are exact in binary64.
K=cfg.R+2;[m,n,p]=ndgrid(1:K,-K:K,-K:K);keep=m.^2+n.^2+p.^2<K^2;
A=[m(keep),n(keep),p(keep)];
end

function tail=tail_local(t,cfg,a,origin)
tail=struct('strategy',cfg.TailStrategy,'referenceID',origin,'weightUpper',0,'coefficientUpper',0);
if ~cfg.infinite,return;end
if inf(t)<=1.5,error('cf3dCert:Parameter','The 3D tail requires t>3/2.');end
R=intval(cfg.R);q=intval(1)/2;
if strcmp(cfg.TailStrategy,'cutoff'),q=1-(1+a.epsilon)/(R+2);end
% The paper's shell count (k+1)^2<=4*k^2 and integral test yield this
% bound. q=1/2 recovers 2^(2*t+2); cutoff uses the sharper same-proof q.
logA=log(4*a.latticeShellConstant)-2*t*log(q)-log(2*t-3)+(3-2*t)*log(R);
weight=exp(logA);coefficient=exp(logA+a.gradientBound/(R+1-a.epsilon));
finite_interval_local(weight);finite_interval_local(coefficient);
tail.weightUpper=sup(weight);tail.coefficientUpper=sup(coefficient);tail.denominatorFraction=q;
end

function result=endpoint_test_local(DT,P,T,v,t,epsBar,L,kind,A,tail,a,opts)
N=size(P,1);vrange=[min(v),max(v)];minRes=Inf;maxRes=-Inf;minRatio=Inf;maxRatio=-Inf;badRows=[];
if opts.KeepResiduals,resLo=zeros(N,1);resHi=resLo;end
tailProduct=intval(0);if kind==-1,tailProduct=intval(tail.coefficientUpper)*intval(v(tail.referenceID));end
for first=1:opts.ChunkSize:N
    ids=first:min(first+opts.ChunkSize-1,N);X=intval(P(ids,:));product=intval(zeros(numel(ids),1));
    for j=1:size(A,1)
        [Q,weight]=branch_local(X,A(j,:),t);
        auxiliary=mid(Q);
        for k=1:3,auxiliary(:,k)=(1-opts.AuxiliaryShrink)*auxiliary(:,k)+opts.AuxiliaryShrink*mid(a.center(k));end
        [cellId,bc]=pointLocation(DT,auxiliary);
        if any(~isfinite(cellId))||any(~isfinite(bc(:)))||any(cellId<1|cellId>size(T,1)|cellId~=fix(cellId))
            error('cf3dCert:PointLocation','Could not choose a valid auxiliary tetrahedron.');
        end
        value=p1_value_local(P,T(cellId,:),bc,v,0,Q,L,vrange,a.center,a.radiusSquared);
        product=product+weight.*value;
        if opts.Verbose&&mod(j,500)==0,fprintf('  rows %d:%d: branch %d/%d\n',first,ids(end),j,size(A,1));end
    end
    if kind==1,product=product/(intval(1)+intval(epsBar));
    else,product=product/(intval(1)-intval(epsBar))+tailProduct;end
    residual=product-intval(v(ids));ratio=product./intval(v(ids));
    finite_interval_local(residual);finite_interval_local(ratio);
    low=inf(residual);high=sup(residual);minRes=min(minRes,min(low));maxRes=max(maxRes,max(high));
    minRatio=min(minRatio,min(inf(ratio)));maxRatio=max(maxRatio,max(sup(ratio)));
    if kind==1,bad=low<=0;else,bad=high>=0;end
    if numel(badRows)<20,more=ids(bad);badRows=[badRows,reshape(more,1,[])];badRows=badRows(1:min(20,end));end %#ok<AGROW>
    if opts.KeepResiduals,resLo(ids)=low;resHi(ids)=high;end
end
if kind==1,passed=minRes>0;else,passed=maxRes<0;end
result=struct('passed',passed,'minimumResidualLower',minRes,'maximumResidualUpper',maxRes, ...
    'minimumRatioLower',minRatio,'maximumRatioUpper',maxRatio,'firstInconclusiveRows',badRows, ...
    'testFunctionLipschitzUpper',L,'tailProductUpper',sup(tailProduct));
if opts.KeepResiduals,result.residual=infsup(resLo,resHi);end
end

function [Q,weight]=branch_local(X,e,t)
Y=intval(zeros(size(X)));for k=1:3,Y(:,k)=X(:,k)+intval(e(k));end
den=norm2_local(Y);finite_interval_local(den);
if any(inf(den)<=0),error('cf3dCert:Branch','An inversion denominator may vanish.');end
Q=Y;for k=1:3,Q(:,k)=Y(:,k)./den;end
weight=exp(-t.*log(den));finite_interval_local(Q);finite_interval_local(weight);
end

function opts=options_local(opts)
if ~isstruct(opts) || ~isscalar(opts)
    error('cf3dCert:Input','opts must be a scalar struct.');
end
allowed={'ChunkSize','Verbose','KeepResiduals','AuxiliaryShrink'};
if any(~ismember(fieldnames(opts),allowed))
    error('cf3dCert:Input','Unknown option.');
end
if ~isfield(opts,'AuxiliaryShrink'), opts.AuxiliaryShrink=2^-36; end
validateattributes(opts.AuxiliaryShrink,{'double'},{'scalar','finite','positive','<',1/4});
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
        error('cf3dCert:Input','An endpoint must be one decimal number.');
    end
    t=intval(x);
elseif isa(x,'double') && isscalar(x) && isreal(x) && isfinite(x)
    t=intval(x);
else
    error('cf3dCert:Input','Endpoints must be scalar doubles or decimal strings.');
end
finite_interval_local(t);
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
    error('cf3dCert:Interval','An interval is invalid or unbounded.');
end
end

function [T,g,topology]=geometry_local(P,T,center,a,opts,topology)
N=size(P,1); NT=size(T,1);
if any(P(:,1)<0), error('cf3dCert:Geometry','The frozen mesh must have x1>=0.'); end
if N<4 || NT<1 || any(T(:)>N) || ...
        size(unique(P,'rows'),1)~=N || numel(unique(T(:)))~=N || ...
        N+12*NT>=flintmax/2 || ...
        any(T(:,1)==T(:,2) | T(:,1)==T(:,3) | T(:,1)==T(:,4) | ...
            T(:,2)==T(:,3) | T(:,2)==T(:,4) | T(:,3)==T(:,4))
    error('cf3dCert:Geometry','Invalid vertex or tetrahedron list.');
end
hBar=0; volumeLower=Inf;
for first=1:opts.ChunkSize:NT
    ids=first:min(first+opts.ChunkSize-1,NT);
    [x,y,z,detI]=tetra_data_local(P,T(ids,:));
    finite_interval_local(detI);
    pos=inf(detI)>0; neg=sup(detI)<0;
    if any(~(pos|neg))
        error('cf3dCert:Geometry','A tetrahedron orientation is unverified.');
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
        error('cf3dCert:Geometry','Could not prove X_i^h subset S_i.');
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
    error('cf3dCert:Geometry','Tetrahedron faces do not cancel consistently.');
end
B=F(counts(which)==1,:);
clear F uniqueF which counts inversions signs balance
NF=size(B,1);
if NF<4
    error('cf3dCert:Geometry','The boundary must be a closed surface.');
end

% Validate a connected, closed, oriented triangular boundary 2-manifold.
directed=[B(:,[1,2]);B(:,[2,3]);B(:,[3,1])];
[edges,~,which]=unique(sort(directed,2),'rows');
counts=accumarray(which,1,[size(edges,1),1]);
signs=2*(directed(:,1)<directed(:,2))-1;
balance=accumarray(which,signs,[size(edges,1),1]);
if any(counts~=2) || any(balance~=0)
    error('cf3dCert:Geometry','Boundary edges must occur twice with opposite directions.');
end
vertices=unique(B(:));
chi=numel(vertices)-size(edges,1)+NF;
if chi~=2
    error('cf3dCert:Geometry','Boundary Euler characteristic must be two.');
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
    error('cf3dCert:Geometry','A boundary vertex link is not a single cycle.');
end
clear cornerGraph labels small large corners endpointCorners S U
faceGraph=graph(mod(first-1,NF)+1,mod(second-1,NF)+1,[],NF);
labels=conncomp(faceGraph);
if any(labels~=labels(1))
    error('cf3dCert:Geometry','The boundary surface is disconnected.');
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
        error('cf3dCert:Geometry','A boundary face is degenerate.');
    end
    flat=P(f(:,1),1)==0 & P(f(:,2),1)==0 & P(f(:,3),1)==0;
    margin=signed-radius.*normalLength;
    finite_interval_local(margin);
    if any(inf(margin(~flat))<=0)
        error('cf3dCert:Geometry','An outward face plane cuts the phase ball.');
    end
    if any(flat)
        % Exact tangent-plane identity: X subset {x1>=0}. Do not subtract
        % two equal interval enclosures to verify this zero-margin condition.
        if inf(center(1))~=1/2 || sup(center(1))~=1/2 || ...
                any(inf(center(2:3))~=0) || any(sup(center(2:3))~=0) || ...
                inf(radius)~=1/2 || sup(radius)~=1/2 || any(sup(normal(flat,1))>=0)
            error('cf3dCert:Geometry','Flat cap outward orientation is unverified.');
        end
        distanceLower=min(distanceLower,1/2);
    end
    if any(~flat)
        distanceLower=min(distanceLower,min(inf(signed(~flat)./normalLength(~flat))));
    end
    if any(inf(signed)<=0)
        error('cf3dCert:Geometry','Positive radial face orientation unverified.');
    end
    na=sqrt(norm2_local(A)); nb=sqrt(norm2_local(B)); nc=sqrt(norm2_local(C));
    denominator=na.*nb.*nc+dot3_local(A,B).*nc+ ...
        dot3_local(B,C).*na+dot3_local(C,A).*nb;
    finite_interval_local(denominator);
    if any(inf(denominator)<=0)
        error('cf3dCert:Geometry', ...
            'A boundary triangle is too large for the verified solid-angle formula.');
    end
    % Van Oosterom--Strackee formula; positive denominator fixes atan branch.
    omega=2*atan(signed./denominator);
    finite_interval_local(omega);
    if any(inf(omega)<=0)
        error('cf3dCert:Geometry','Positive solid angles were not verified.');
    end
    omegaSum=omegaSum+sum(omega);
end
degree=omegaSum/(16*atan(intval(1)));
finite_interval_local(degree);
if inf(degree)<=0.5 || sup(degree)>=1.5
    error('cf3dCert:Geometry','The radial boundary degree could not be certified as one.');
end
g=struct('planeDistanceLower',distanceLower,'degree',degree,'solidAngleSum',omegaSum);
end

function L=lipschitz_local(P,T,v,offset,chunk)
L=0;
for first=1:chunk:size(T,1)
    ids=first:min(first+chunk-1,size(T,1)); S=T(ids,:);
    [a,b,c,d]=tetra_data_local(P,S);
    if any(inf(d)<=0)
        error('cf3dCert:Geometry','The oriented determinant must be positive.');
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

function value=p1_value_local(P,nodes,bc,v,offset,Q,L,vrange,center,r2)
% Clip/normalize auxiliary weights only to select an exact convex combination
% q0 inside the chosen valid tetrahedron. No exact image location is assumed.
b=max(bc,0);
den=intval(b(:,1))+intval(b(:,2))+intval(b(:,3))+intval(b(:,4));
if any(inf(den)<=0)
    error('cf3dCert:PointLocation','Auxiliary weights have zero total.');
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
    error('cf3dCert:ReferencePoint', ...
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
    error('cf3dCert:Internal','Inconsistent P1 value enclosures.');
end
value=infsup(lo,hi);
finite_interval_local(value);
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

function report=selftest_local()
% Coarse meshes below exercise runtime geometry and product logic only.
% Their h~.5 is NOT a production mesh, and epsBar=0 is NOT a valid error
% bound for a dimension certificate. These tests never certify a dimension.
opts=options_local(struct('Verbose',false));a=analytic_local();
% Regression values independently evaluated for eta=49/50 and tcap=3.
assert(inf(a.gradientBound)>6.1224 && sup(a.gradientBound)<6.1225);
assert(inf(a.hessianOperatorBound)>43.7317 && sup(a.hessianOperatorBound)<43.7319);
regressionErr=interpolation_bound_local(intval(1)/100,a);
assert(inf(regressionErr)>0.00087174 && sup(regressionErr)<0.00087175);
regressionErr=interpolation_bound_local(intval(1)/200,a);
assert(inf(regressionErr)>0.00021136 && sup(regressionErr)<0.00021137);
zeroErr=interpolation_bound_local(intval(0),a);
assert(inf(zeroErr)==0 && sup(zeroErr)==0);
[V,F]=sphere_surface_local(4);P=[.5 0 0;bsxfun(@plus,.5075*V,[.5 0 0])];
T=[ones(size(F,1),1),F+1];
[P,T]=clip_tetra_mesh_x1(P,T);
used=unique(T(:));map=zeros(size(P,1),1);map(used)=1:numel(used);P=P(used,:);T=reshape(map(T),size(T));
T(1:2:end,[2 3])=T(1:2:end,[3 2]);
[T,g,topology]=geometry_local(P,T,a.center,a,opts,[]);
assert(g.verified && g.boundaryPlaneDistanceLower==.5);
assert(inf(g.radialBoundaryDegree)<=1 && sup(g.radialBoundaryDegree)>=1);
origin=find(all(P==0,2));assert(numel(origin)==1);DT=triangulation(T,P);
Q=[midrad(.55,1e-12),midrad(0,1e-12),midrad(0,1e-12)];
q=mid(Q);[id,bc]=pointLocation(DT,q);v=ones(size(P,1),1);
val=p1_value_local(P,T(id,:),bc,v,0,Q,0,[1 1],a.center,a.radiusSquared);
assert(inf(val)<=1 && sup(val)>=1);
v=3+P(:,1);L=lipschitz_local(P,T,v,0,opts.ChunkSize);
val=p1_value_local(P,T(id,:),bc,v,0,Q,L,[min(v),max(v)],a.center,a.radiusSquared);
assert(inf(val)<=inf(3+Q(1)) && sup(val)>=sup(3+Q(1)));
center=find(all(bsxfun(@eq,P,[.5 0 0]),2));
[row,col]=find(T==center,1);weights=zeros(1,4);weights(col)=1;
val=p1_value_local(P,T(row,:),weights,v,0,Q,L,[min(v),max(v)],a.center,a.radiusSquared);
assert(inf(val)<=inf(3+Q(1)) && sup(val)>=sup(3+Q(1)));
outer=find(sum(bsxfun(@minus,P,[.5 0 0]).^2,2)>.25,1);
[row,col]=find(T==outer,1);weights=zeros(1,4);weights(col)=1;
expect_failure_local(@() p1_value_local(P,T(row,:),weights,v,0,Q,L,[min(v),max(v)], ...
    a.center,a.radiusSquared),'cf3dCert:ReferencePoint');
[image,weight]=branch_local(intval([0 0 0]),[1 0 0],intval(3));
assert(inf(image(1))<=1 && sup(image(1))>=1 && inf(weight)<=1 && sup(weight)>=1);
cfg=configuration_local(struct('SystemMode','five'));A=alphabet_local(cfg);
assert(size(A,1)==5);tail=tail_local(intval(3),cfg,a,origin);
boxCfg=configuration_local(struct('SystemMode','box','R',2));
assert(size(alphabet_local(boxCfg),1)==50 && ~boxCfg.infinite);
v=ones(size(P,1),1);
low=endpoint_test_local(DT,P,T,v,intval(0),0,0,+1,A,tail,a,opts);assert(low.passed);
v=1./(1+P(:,1)).^3;L=lipschitz_local(P,T,v,0,opts.ChunkSize);
up=endpoint_test_local(DT,P,T,v,intval(3),0,L,-1,A,tail,a,opts);
badlow=endpoint_test_local(DT,P,T,v,intval(3),0,L,+1,A,tail,a,opts);
badup=endpoint_test_local(DT,P,T,v,intval(0),0,L,-1,A,tail,a,opts);
assert(up.passed && ~badlow.passed && ~badup.passed);
cfg=configuration_local(struct('SystemMode','lattice','R',40));
cutoff=tail_local(intval(3),cfg,a,origin);cfg.TailStrategy='paper';paper=tail_local(intval(3),cfg,a,origin);
assert(cutoff.coefficientUpper>0.0019735 && cutoff.coefficientUpper<0.0019737);
assert(paper.coefficientUpper>0.10914 && paper.coefficientUpper<0.10916);
assert(cutoff.coefficientUpper<paper.coefficientUpper);
expect_failure_local(@() geometry_local(P,[T;T(1,:)],a.center,a,opts,[]),'cf3dCert:Geometry');
expect_failure_local(@() boundary_geometry_local(P,[topology.boundary;topology.boundary], ...
    a.center,a.radius,opts.ChunkSize),'cf3dCert:Geometry');
expect_failure_local(@() certify_cf3d_intlab(struct('p',P,'tet',T),1.5,2.8,v,v, ...
    struct('SystemMode','lattice'),opts),'cf3dCert:Parameter');
fprintf('3D continued-fraction INTLAB self-tests passed; no dimension was certified.\n');
report=struct('selftestsPassed',true,'dimensionCertified',false);
end

function expect_failure_local(f,id)
failed=false;
try,f();catch ME,if ~strcmp(ME.identifier,id),rethrow(ME);end;failed=true;end
assert(failed,'An invalid input was incorrectly accepted.');
end

