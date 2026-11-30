%% Apollonian dimensions: P1 candidates followed by independent INTLAB checks.
% A dimension interval is certified ONLY when cert.certified is true.
% Initialize INTLAB with startintlab before running this script.
% Keep certify_apollonian_intlab.m and the disk mesher on the MATLAB path.
% Requires MATLAB with PDE Toolbox, triangulation, eigs, fzero, and
% make_P1_mesh_disk_pdetool.m (the same helper as the abc/2D Schottky codes).
% Local functions require MATLAB R2016b or newer.
%
% full: all six infinite branch families, truncated at n=Ncut.
% finite12: exactly k=1:6, n=1:2; no omitted branches and no tail correction.
% odd: the three infinite families k=1,3,5, truncated at n=Ncut.
% All rows are evaluation nodes; columns correspond to nodal function values.

cert = struct('certified',false);
certified = false;          % invalidate any earlier workspace certification flag
try
    intval(1);
    assert(getround==0,'Set nearest rounding with setround(0) first.');
catch ME
    error('Apollonian:INTLAB','Initialize INTLAB with startintlab. Original error: %s',ME.message);
end
assert(exist('certify_apollonian_intlab','file')==2, ...
    'Put certify_apollonian_intlab.m on the MATLAB path.');
runCertificationSelftest = true;
if runCertificationSelftest
    certify_apollonian_intlab('selftest');
end
certOpts = struct('ChunkSize',4096,'Verbose',true,'KeepResiduals',false);
numericalChecksPassed = false;
%systemMode = 'full';
systemMode = 'finite12';
%systemMode = 'odd';
M = 50;                  % initial PDE Toolbox Hmax = 2/M (nominal size)
Ncut = 50;               % retain n=1:Ncut, not the number of fixed-point iterates
meshDelta = 0.01;          % X_h lies inside D_delta, delta <= 0.01
% 'cusps': localized comparison derived in the accompanying notes.
% 'global': the paper's displayed zero-column bound exp(49*(1+delta)).
% For a mesh without an exact origin node, its nearest-node offset is
% included in the global comparison. It is usually too pessimistic at Ncut=100.
tailStrategy = 'cusps';
endpointPadding = 1e-6;     % widen approximate roots before strict numerical tests
computeUncorrectedRoot = false;
rootOptions = optimset('TolX',1e-8,'Display','off');
eigOptions = struct('tol',1e-11,'maxit',1500,'disp',0);

C0 = 49;
C2 = 186;
validateattributes(M,{'double'},{'scalar','integer','finite','positive'});
validateattributes(Ncut,{'double'},{'scalar','integer','finite','positive'});
validateattributes(meshDelta,{'double'},{'scalar','finite','positive','<=',0.01});
validateattributes(endpointPadding,{'double'},{'scalar','finite','positive'});
systemMode = validatestring(systemMode,{'full','finite12','odd'});
tailStrategy = validatestring(tailStrategy,{'cusps','global'});
switch systemMode
    case 'full'
        familyIDs = 1:6; infiniteAlphabet = true;
    case 'finite12'
        familyIDs = 1:6; Ncut = 2; infiniteAlphabet = false;
    case 'odd'
        familyIDs = [1 3 5]; infiniteAlphabet = true;
end
if infiniteAlphabet, parameterMin = 0.5001; else, parameterMin = 0; end
parameterMax = 2;

%% PDE disk mesh: D_(1+delta/2) subset X_h subset D_delta.
% The paper proves ||phi'|| < 1/2 on D_delta for delta<=0.01, hence
% phi(D_delta) subset D_(1+delta/2). These inclusions ensure invariance of
% X_h for ALL branches, including the omitted infinite tail.
[DT,meshInfo,reference] = apollonian_mesh(M,meshDelta);
Ndof = size(DT.Points,1);
h = meshInfo.hmax;          % measured maximum of all triangle diameters
interpErr = (C2/3)*exp(C0*h)*h^2; % =62*exp(49*h)*h^2
assert(h <= meshDelta && meshDelta <= 0.01, ...
    'The paper requires h <= delta <= 0.01.');
assert(isfinite(interpErr) && interpErr < 1,'Interpolation error must be below one.');
fprintf('Mode=%s; retained branches=%d; nodes=%d; triangles=%d\n', ...
    systemMode,numel(familyIDs)*Ncut,Ndof,size(DT.ConnectivityList,1));
fprintf('Actual hmax=%.12g; delta=%.12g; interpolation error=%.12g\n', ...
    h,meshDelta,interpErr);

ctx = struct('DT',DT,'N',Ndof,'Ncut',Ncut,'families',familyIDs, ...
    'infinite',infiniteAlphabet,'tailStrategy',tailStrategy, ...
    'delta',meshDelta,'h',h,'err',interpErr,'C0',C0,'reference',reference);
lambda = sqrt(3);
z = complex(DT.Points(:,1),DT.Points(:,2));
den = lambda+1-z;
ctx.fz = ((lambda-1)*z+1)./den;
ctx.logD1 = log(3)-2*log(abs(den));
eigOptions.v0 = ones(Ndof,1)/sqrt(Ndof);
if infiniteAlphabet
    endpointTail = tail_coefficients(ctx,parameterMax,1);
    % This nonnegative rank-one tail matrix alone has spectral radius equal
    % to the sum of its reference-column coefficients. A sum >=1 already
    % rules out a negative upper pressure test at this search endpoint.
    assert(sum(endpointTail.coefficients)<1, ...
        ['The upper-tail correction alone has spectral radius >=1 at t=2. ' ...
         'Use the justified cusp comparison or increase Ncut. The global ' ...
         'zero-node comparison is extremely conservative.']);
end

%% Root searches use the SAME comparison matrices as the endpoint tests.
% A_t=M_t/(1+err); B_t=M_t/(1-err)+the upper-tail correction.
% No tail is added to A_t. Finite12 has zero tail in both matrices.
tic
sa = NaN;
if computeUncorrectedRoot
    sa = comparison_root(ctx,0,[parameterMin parameterMax],rootOptions,eigOptions);
end
sl_root = comparison_root(ctx,-1,[parameterMin parameterMax],rootOptions,eigOptions);
su_root = comparison_root(ctx, 1,[parameterMin parameterMax],rootOptions,eigOptions);
sl = sl_root-endpointPadding;
su = su_root+endpointPadding;
assert(sl > parameterMin && su <= parameterMax && sl < su, ...
    'Endpoint padding left the valid parameter range; adjust Ncut/mesh/padding.');

%% Strict componentwise NUMERICAL checks with positive test vectors.
% These double-precision checks are useful diagnostics. Outward rounding is
% still required before describing the endpoints as rigorous certificates.
[Al,lowerTail] = Perron_Assemble_Apollon(ctx,sl,-1);
[l_vec,l_eig] = positive_perron_vector(Al,eigOptions);
lowerProduct = Al*l_vec;
checkl = min(lowerProduct-l_vec);  % correct lower condition: every entry > 0
lowerRatio = min(lowerProduct./l_vec);
l_eig1 = l_eig-1;
clear Al lowerProduct
[Au,upperTail] = Perron_Assemble_Apollon(ctx,su,1);
[u_vec,u_eig] = positive_perron_vector(Au,eigOptions);
upperProduct = Au*u_vec;
checku = max(upperProduct-u_vec);  % correct upper condition: every entry < 0
upperRatio = max(upperProduct./u_vec);
u_eig1 = u_eig-1;
clear Au upperProduct
elapsed = toc;

halfwidth = (su-sl)/2;
average = (su+sl)/2;
numericalChecksPassed = checkl>0 && checku<0 && lowerRatio>1 && upperRatio<1;
certified = false;         % candidate stage; updated only after interval verification
mesh2D = struct('p',DT.Points,'tri',DT.ConnectivityList);
settings = struct('systemMode',systemMode,'M',M,'Ncut',Ncut, ...
    'familyIDs',familyIDs,'meshDelta',meshDelta,'tailStrategy',tailStrategy, ...
    'C0',C0,'C2',C2,'endpointPadding',endpointPadding);
outputFile = ['Apollonian_data_' systemMode '.mat'];
save(outputFile,'settings','mesh2D','meshInfo','reference','h','interpErr', ...
    'sa','sl_root','su_root','sl','su','l_vec','u_vec','l_eig1','u_eig1', ...
    'checkl','checku','lowerRatio','upperRatio','lowerTail','upperTail', ...
    'halfwidth','average','numericalChecksPassed','certified','elapsed','-v7.3');
assert(numericalChecksPassed, ...
    ['A strict floating-point endpoint test failed. Inspect saved diagnostics; ' ...
     'increase endpointPadding or improve eigenvector convergence.']);
fprintf('Floating-point dimension bracket candidate: [%.12f, %.12f]\n',sl,su);
fprintf('Midpoint=%.12f; half-width=%.12g\n',average,halfwidth);
fprintf('Lower ratio=%.12g (>1); upper ratio=%.12g (<1)\n',lowerRatio,upperRatio);
fprintf('Candidate data saved to %s. Starting independent INTLAB checks.\n',outputFile);

%% Independently certify the exact algebraic system and the frozen mesh.
verification = struct('SystemMode',systemMode,'Ncut',Ncut, ...
    'Delta',sprintf('%.15g',meshDelta),'TailStrategy',tailStrategy, ...
    'ReferenceIDs',[]);
if infiniteAlphabet
    if strcmp(tailStrategy,'cusps')
        verification.ReferenceIDs = reference.cuspIDs;
    else
        verification.ReferenceIDs = reference.originID;
    end
end
% The exact mesh, test vectors and endpoint values are sufficient. Release
% the candidate-only location tree, map arrays and eigensolver work vector.
clear ctx DT z den eigOptions endpointTail
cert = certify_apollonian_intlab(mesh2D,sl,su,l_vec,u_vec,verification,certOpts);
certified = cert.certified;
certificateFile = ['Apollonian_certificate_' systemMode '.mat'];
save(certificateFile,'cert','verification','certOpts','settings','mesh2D', ...
    'reference','sl','su','l_vec','u_vec','-v7.3');
save(outputFile,'cert','certified','verification','certOpts','-append');
assert(cert.certified, ...
    ['INTLAB did not certify this bracket. Inspect cert.lower and cert.upper; ' ...
     'increase endpointPadding, refine the mesh, or improve the test vectors.']);
fprintf('Certified enclosure and reproducible inputs saved to %s\n',certificateFile);
% Display certified endpoints with INTLAB, rather than rounded fprintf:
infsup(cert.dimension)

%% Local functions
function [DT,info,reference] = apollonian_mesh(M,delta)
% Reuse the abc and 2D Schottky disk mesher unchanged. Keep its triangles;
% choose existing reference nodes and account for their actual offsets.
assert(exist('make_P1_mesh_disk_pdetool','file')==2, ...
    'Put make_P1_mesh_disk_pdetool.m in this folder or on the MATLAB path.');
scale = 2^20;
q = round(sqrt(3)*scale/2);
assert(4*(q-1)^2 < 3*scale^2 && 3*scale^2 < 4*(q+1)^2, ...
    'The dyadic cusp-reference bound failed.');
dyadicTargets = [1 0;-0.5 q/scale;-0.5 -q/scale];
dyadicSlack = [0;1/scale;1/scale];
outerRadius = 1+0.75*delta;
hNominal = 2/M;
for attempt = 1:5
    mesh = make_P1_mesh_disk_pdetool(hNominal,outerRadius,[0 0]);
    DT = triangulation(mesh.tri,mesh.p);
    p = DT.Points; T = DT.ConnectivityList;
    hmax = mesh.h;                  % actual, not requested, edge maximum
    bf = freeBoundary(DT);
    assert(isequal(sortrows(sort(bf,2)),sortrows(sort(mesh.boundaryEdges,2))), ...
        'Mesher boundary and triangulation boundary disagree.');
    A = p(bf(:,1),:); B = p(bf(:,2),:);
    edgeLength = hypot(B(:,1)-A(:,1),B(:,2)-A(:,2));
    assert(all(edgeLength>0),'Degenerate boundary edge detected.');
    crossAB = A(:,1).*B(:,2)-A(:,2).*B(:,1);
    minPlane = min(abs(crossAB)./edgeLength);
    maxRadius = max(hypot(p(:,1),p(:,2)));
    assert(isfinite(pointLocation(DT,[0 0])),'Mesh does not contain the origin.');
    assert(maxRadius<=1+delta,'Mesh extends outside D_delta.');
    % No convexity assumption on the polygon is needed here. A line segment
    % from the origin to a point in D_(1+delta/2) cannot leave the mesh without
    % crossing a boundary edge; every such edge lies outside that disk.
    if hmax<=delta && minPlane>=1+delta/2
        area2 = abs((p(T(:,2),1)-p(T(:,1),1)).*(p(T(:,3),2)-p(T(:,1),2)) ...
            -(p(T(:,2),2)-p(T(:,1),2)).*(p(T(:,3),1)-p(T(:,1),1)));
        assert(all(area2>0),'Degenerate triangle detected.');
        [originDistance,originID] = min(hypot(p(:,1),p(:,2)));
        cuspIDs = zeros(3,1); cuspDistances = zeros(3,1);
        for j = 1:3
            distance = hypot(p(:,1)-dyadicTargets(j,1),p(:,2)-dyadicTargets(j,2));
            [distanceToDyadic,cuspIDs(j)] = min(distance);
            cuspDistances(j) = distanceToDyadic+dyadicSlack(j);
        end
        assert(numel(unique(cuspIDs))==3,'Cusp reference nodes must be distinct.');
        % Hypot/geometry values are ordinary floating-point candidates; an
        % interval checker must recompute these bounds with outward rounding.
        info = struct('hmax',hmax,'initialM',M,'requestedHmax',hNominal, ...
            'boundaryPlaneMin',minPlane,'maxRadius',maxRadius, ...
            'nodeCount',size(p,1),'triangleCount',size(T,1), ...
            'mesher','make_P1_mesh_disk_pdetool (PDE Toolbox)');
        reference = struct('originID',originID,'originNode',p(originID,:), ...
            'originDistanceBound',originDistance,'cuspIDs',cuspIDs, ...
            'cuspNodes',p(cuspIDs,:),'cuspDistanceBounds',cuspDistances, ...
            'dyadicTargets',dyadicTargets,'dyadicTargetSlack',dyadicSlack);
        return
    end
    fprintf('Refining PDE mesh: actual hmax=%.8g; supporting radius=%.8g\n',hmax,minPlane);
    hNominal = hNominal/2;
end
error('Apollonian:Mesh','Could not meet h<=delta and disk-inclusion requirements.');
end

function [L,tail] = Perron_Assemble_Apollon(ctx,t,side)
% side=-1: lower comparison; +1: upper comparison; 0: truncated base matrix.
assert(t>=0 && t<=2,'Derivative bounds require 0 <= t <= 2.');
if ctx.infinite, assert(t>0.5,'Infinite systems require t>1/2.'); end
N = ctx.N;
families = ctx.families;
nf = numel(families);
rows = repmat((1:N).',1,3*nf);
cols = zeros(N,3*nf);
values = zeros(N,3*nf);
L = sparse(N,N);
lambda = sqrt(3);
outerRotations = [complex(1,0),complex(-0.5,lambda/2),complex(-0.5,-lambda/2)];
for n = 1:ctx.Ncut
    % Reuse f^n and derivative weights for families with the same inner sign.
    for signInner = [-1 1]
        members = find((-1).^families==signInner);
        if isempty(members), continue; end
        w = complex(-0.5,signInner*lambda/2)*ctx.fz;
        den = lambda+n*(1-w);
        % Stable form of f^n(w); avoids cancellation in its real numerator.
        baseImage = 1-lambda*(1-w)./den;
        logD = ctx.logD1+log(3)-2*log(abs(den));
        weights = exp(t*logD);
        assert(all(isfinite(weights)) && all(weights>0),'Invalid derivative weights.');
        for slot = members(:).'
            k = families(slot);
            image = outerRotations(mod(k,3)+1)*baseImage;
            [ID,BC] = pointLocation(ctx.DT,[real(image),imag(image)]);
            assert(all(isfinite(ID)) && all(isfinite(BC(:))), ...
                'A retained image is outside the computational mesh.');
            assert(min(BC(:))>=-1e-10 && max(abs(sum(BC,2)-1))<=1e-10, ...
                'Materially invalid barycentric coordinates.');
            % Remove only roundoff-sized negativity for the candidate matrix.
            % A future interval checker must enclose the actual interpolation.
            BC = max(BC,0); BC = BC./sum(BC,2);
            loc = (slot-1)*3+(1:3);
            cols(:,loc) = ctx.DT.ConnectivityList(ID,:);
            values(:,loc) = BC.*weights;
        end
    end
    L = L+sparse(rows(:),cols(:),values(:),N,N);
end
if side == -1
    L = L/(1+ctx.err);
elseif side == 1
    L = L/(1-ctx.err);
end
tail = tail_coefficients(ctx,t,side);
for j = 1:numel(tail.columnIDs)
    col = tail.columnIDs(j);
    % Every evaluation row receives this coefficient in the reference column.
    L(:,col) = L(:,col)+tail.coefficients(j);
end
end

function tail = tail_coefficients(ctx,t,side)
tail = struct('strategy',ctx.tailStrategy,'columnIDs',[], ...
    'coefficients',[],'betaWeight',0);
if side~=1 || ~ctx.infinite, return; end
betaOne = 4^t/(2*t-1)*ctx.Ncut^(1-2*t);
tail.betaWeight = numel(ctx.families)*betaOne;
if strcmp(ctx.tailStrategy,'global')
    % The displayed zero-column comparison when the origin is a mesh node.
    % Otherwise compare via the nearest existing node, including its offset.
    tail.columnIDs = ctx.reference.originID;
    tail.coefficients = tail.betaWeight*exp(ctx.C0*(1+ctx.delta ...
        +ctx.reference.originDistanceBound))/(1-ctx.err);
else
    % |phi_(k,n)(x)-exp(2*pi*i*k/3)| <= sqrt(3)/n on D_delta.
    % Every interpolation vertex is within h of the image. The log-gradient
    % bound 49 therefore compares its eigenfunction value with a reference
    % node near that cusp using exp(49*(h+sqrt(3)/(Ncut+1)+referenceSlack)).
    counts = accumarray(mod(ctx.families(:),3)+1,1,[3 1]);
    factors = exp(ctx.C0*(ctx.h+sqrt(3)/(ctx.Ncut+1) ...
        +ctx.reference.cuspDistanceBounds));
    ids = find(counts>0);
    tail.columnIDs = ctx.reference.cuspIDs(ids);
    tail.coefficients = counts(ids).*betaOne.*factors(ids)/(1-ctx.err);
end
assert(all(isfinite(tail.coefficients)) && all(tail.coefficients>=0), ...
    'Invalid upper-tail coefficient.');
end

function root = comparison_root(ctx,side,bracket,rootOptions,eigOptions)
fun = @(t) comparison_logrho(ctx,t,side,eigOptions);
fa = fun(bracket(1)); fb = fun(bracket(2));
assert(isfinite(fa) && isfinite(fb) && fa>0 && fb<0, ...
    ['No pressure sign change in the allowed interval. For an infinite system ' ...
     'increase Ncut, refine the mesh, or use the justified cusp tail instead ' ...
     'of the very conservative global comparison.']);
root = fzero(fun,bracket,rootOptions);
end

function value = comparison_logrho(ctx,t,side,eigOptions)
L = Perron_Assemble_Apollon(ctx,t,side);
[~,D,flag] = eigs(L,1,'largestreal',eigOptions);
rho = D(1,1);
assert(flag==0 && isfinite(rho) && abs(imag(rho))<=1e-10*max(1,abs(rho)) ...
    && real(rho)>0,'Dominant eigenvalue computation failed.');
value = log(real(rho));
end

function [v,rho] = positive_perron_vector(L,eigOptions)
[v,D,flag] = eigs(L,1,'largestreal',eigOptions);
assert(flag==0 && isreal(v),'Perron eigenvector computation failed.');
if sum(v)<0, v = -v; end
assert(all(isfinite(v)) && all(v>0),'Test vector must be strictly positive.');
v = v/max(v);
rho = real(D(1,1));
end
