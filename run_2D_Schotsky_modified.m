%% Hausdorff dimension: three-disk Schottky-type system (Section 6.4)
% Requires MATLAB with PDE Toolbox, initialized INTLAB (startintlab), and
% certify_schottky_intlab.m in the same folder or on the MATLAB path.
% eigs/fzero provide FLOATING-POINT candidates; a separate interval verifier
% certifies the exact paper system and the final endpoint inequalities.
% No dimension enclosure is claimed unless cert.certified is true.
%
% Evaluation rows belong to disk i; columns store nodal values on disk j.
% Admissible branches are g_j restricted to disk i, with j ~= i.
% Geometry and interpolation data are cached because they do not depend on t.

%addpath ../../Intlab_V10.2/ 

cert = struct('certified',false); % Do not retain a certificate from an earlier run.
try
    intval(1);
    assert(getround==0, 'Set nearest rounding with setround(0) first.');
catch ME
    error('schottkyRun:INTLAB', ...
        'Initialize INTLAB with startintlab first. Original error: %s', ME.message);
end
assert(exist('certify_schottky_intlab','file')==2, ...
    'Put certify_schottky_intlab.m on the MATLAB path.');
runCertificationSelftest = true; % Fails early before generating a large mesh
if runCertificationSelftest
    certify_schottky_intlab('selftest');
end
certificateFile = 'schottky_certificate.mat';
certOpts = struct('ChunkSize',4096,'Verbose',true,'KeepResiduals',false);

h = 1e-3;                   % Initial target edge length; reduce to refine
endpointPadding = 1e-7;     % Increase and rerun if an endpoint test fails
initialGuess = 0.30;

r = 1/sqrt(3);
centers = [2/sqrt(3), -1/sqrt(3)+1i, -1/sqrt(3)-1i];
q = numel(centers);
epsilon = 0.01;
a = 0.40;
t0 = 0.39;
C0 = 28;
C2 = 478;
% X_i = closed B(c_i,r), S_i = closed B(c_i,r+epsilon),
% W_i = B(c_i,r+a); dist(S_i, boundary W_i) = 0.39.
assert(r+a < 1, 'The chosen conformal neighborhoods must be disjoint.');
assert(abs((a-epsilon)-0.39) < 1e-14, 'Unexpected extension margin.');
assert(2*h <= epsilon, 'Reduce h so the generating disks lie in S_i.');

mesh = cell(q,1);
DT = cell(q,1);
Ndof = zeros(q,1);
hmax_i = zeros(q,1);
boundaryDistance = zeros(q,1);


for i = 1:q
    center = [real(centers(i)), imag(centers(i))];
    mesh{i} = make_P1_mesh_disk_pdetool(h, r+2*h, center);
    DT{i} = triangulation(mesh{i}.tri, mesh{i}.p);
    Ndof(i) = size(mesh{i}.p,1);
    hmax_i(i) = mesh{i}.h;

    % Verify B_i subset X_{h,i} subset S_i in floating-point arithmetic.
    shifted = mesh{i}.p-center;
    assert(max(hypot(shifted(:,1),shifted(:,2))) <= r+epsilon, ...
        'A component mesh extends outside its extension set S_i.');
    assert(~isnan(pointLocation(DT{i},center)), ...
        'A component mesh does not contain its center.');

    be = mesh{i}.boundaryEdges;
    A = shifted(be(:,1),:);
    B = shifted(be(:,2),:);
    V = B-A;
    tseg = -sum(A.*V,2)./sum(V.^2,2);
    tseg = max(0,min(1,tseg));
    closest = A+tseg.*V;
    boundaryDistance(i) = min(hypot(closest(:,1),closest(:,2)));
    assert(boundaryDistance(i) >= r, ...
        'A polygonal mesh does not contain its entire phase disk.');
end

hmax = max(hmax_i);
err = (C2/3)*hmax^2*exp(C0*hmax);
assert(isfinite(err) && err < 1, ...
    'The interpolation error bound must be less than one.');

% Independent dimension upper bound for the phase disks (center distance 2).
kappa = r^2/(2-r)^2;
assert(2*kappa^t0 < 1, 'The a priori parameter upper bound failed.');

fprintf('Total ndof=%d, hmax=%.12g, interpolation error=%.12g\n', ...
    sum(Ndof),hmax,err);
for i = 1:q
    fprintf('Disk %d: ndof=%d, hmax=%.12g, boundary distance=%.12g\n', ...
        i,Ndof(i),hmax_i(i),boundaryDistance(i));
end

% Precompute the six branch images and barycentric interpolation data.
branches = prepare_schottky_branches(DT,Ndof,centers,r);
N = sum(Ndof);

%% Upper endpoint: root -> outward shift -> assembly -> test
 tic
funa = @(t) log(eigs(Perron_Assemble_Schottky(branches,N,t,1,err), ...
    1,'largestreal'));
su_root = fzero(funa,initialGuess);
su = su_root+endpointPadding;
toc
assert(su > 0 && su <= t0, ...
    'Upper endpoint is outside the range of the derivative bounds.');

Bu = Perron_Assemble_Schottky(branches,N,su,1,err);
[u_vec,~,flagu] = eigs(Bu,1,'largestreal');
assert(flagu == 0, 'Upper eigenvector computation did not converge.');
assert(isreal(u_vec), 'Upper test vector must be real.');
if sum(u_vec) < 0
    u_vec = -u_vec;
end
assert(all(u_vec > 0), 'Upper test vector must be strictly positive.');
u_vec = u_vec/max(u_vec);
upperRatio = max((Bu*u_vec)./u_vec);
upperPassed = upperRatio < 1;
assert(upperPassed, ...
    'Upper test failed; increase endpointPadding and rerun.');

%% Lower endpoint: root -> outward shift -> assembly -> test
 tic
funa = @(t) log(eigs(Perron_Assemble_Schottky(branches,N,t,-1,err), ...
    1,'largestreal'));
sl_root = fzero(funa,initialGuess);
sl = sl_root-endpointPadding;
toc
assert(sl > 0 && sl <= t0, ...
    'Lower endpoint is outside the range of the derivative bounds.');

Bl = Perron_Assemble_Schottky(branches,N,sl,-1,err);
[l_vec,~,flagl] = eigs(Bl,1,'largestreal');
assert(flagl == 0, 'Lower eigenvector computation did not converge.');
assert(isreal(l_vec), 'Lower test vector must be real.');
if sum(l_vec) < 0
    l_vec = -l_vec;
end
assert(all(l_vec > 0), 'Lower test vector must be strictly positive.');
l_vec = l_vec/max(l_vec);
lowerRatio = min((Bl*l_vec)./l_vec);
lowerPassed = lowerRatio > 1;
assert(lowerPassed, ...
    'Lower test failed; increase endpointPadding and rerun.');
assert(sl < su, 'The dimension endpoints are not ordered.');

midwidth = (su-sl)/2;
midvalue = (su+sl)/2;
fprintf('Floating-point enclosure candidate: [%.12f, %.12f]\n',sl,su);
fprintf('Midpoint: %.12f; half-width: %.12g\n',midvalue,midwidth);
fprintf('Upper ratio: %.12g; lower ratio: %.12g\n',upperRatio,lowerRatio);

%% Independent INTLAB certification of the exact mathematical system
% Frozen binary64 mesh coordinates and positive vectors are valid exact input
% data. The verifier independently reconstructs the exact algebraic maps,
% checks geometry/analytic constants and encloses the original matrix products.
% Release large candidate-only matrices and caches before verification.
clear funa Bu Bl branches DT
cert = certify_schottky_intlab(mesh,sl,su,l_vec,u_vec,certOpts);
% Save inputs and diagnostic results even when an endpoint is inconclusive.
% v7.3 accommodates the very large meshes generated with h=5e-4.
save(certificateFile,'cert','mesh','sl','su','l_vec','u_vec', ...
    'certOpts','-v7.3');
assert(cert.certified, ...
    ['INTLAB did not certify this bracket. Inspect cert.lower and cert.upper; ' ...
     'increase endpointPadding or improve the test vectors.']);
fprintf('Certificate and reproducible input data saved to %s\n',certificateFile);
% The verified enclosure was printed by INTLAB; use infsup(cert.dimension).

%% Local functions
function branches = prepare_schottky_branches(DT,Ndof,centers,r)
% g_j(z) = c_j + r^2*phase_j/(z-c_j).
% These are precisely the Section 5.3/6.4 maps:
% g_1(z) = 2/sqrt(3) + 1/(3*z-2*sqrt(3));
% g_2(z) = -1/sqrt(3)+1i + exp(-2*pi*1i/3)/(3*z+sqrt(3)-3*1i);
% g_3(z) = -1/sqrt(3)-1i + exp( 2*pi*1i/3)/(3*z+sqrt(3)+3*1i).
% The derivative norm is r^2/abs(z-c_j)^2.

q = numel(centers);
phase = [1,exp(-2*pi*1i/3),exp(2*pi*1i/3)];
offset = [0;cumsum(Ndof)];
branches = cell(q*(q-1),1);
b = 0;
for i = 1:q
    z = DT{i}.Points(:,1)+1i*DT{i}.Points(:,2);
    for j = 1:q
        if i == j
            continue
        end
        phi = centers(j)+r^2*phase(j)./(z-centers(j));
        Dphi = r^2./abs(z-centers(j)).^2;

        % Locate images in the TARGET disk's triangulation.
        [ID,BC] = pointLocation(DT{j},[real(phi(:)),imag(phi(:))]);
        assert(all(isfinite(ID)) && all(isfinite(BC(:))), ...
            'A candidate branch image could not be located in its target mesh.');
        jj = DT{j}.ConnectivityList(ID,:);

        b = b+1;
        rows = repmat(offset(i)+(1:Ndof(i)).',1,3);
        cols = offset(j)+jj;
        branches{b}.rows = rows(:);
        branches{b}.cols = cols(:);
        branches{b}.BC = BC;
        branches{b}.Dphi = Dphi;
    end
end
end

function L = Perron_Assemble_Schottky(branches,N,t,type,err)
% Rows: source/evaluation disk i. Columns: target/function disk j.
% (F_t f)_i(z) = sum_{j ~= i} |g_j'(z)|^t f_j(g_j(z)).
% Diagonal blocks are zero. Meshes may have different vertex counts.
L = sparse(N,N);
for b = 1:numel(branches)
    data = branches{b};
    values = data.BC.*(data.Dphi.^t);
    L = L+sparse(data.rows,data.cols,values(:),N,N);
end
if type == 1
    L = L/(1-err);
elseif type == -1
    L = L/(1+err);
end
end

function mesh = make_P1_mesh_disk_pdetool(h,radius,center)
% P1 triangular mesh of a disk; actual edge lengths are measured below.
validateattributes(h,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(radius,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(center,{'numeric'},{'real','finite','vector','numel',2});
center = double(center(:).');
h = double(h);
radius = double(radius);
model = createpde();
gdm = [1;center(1);center(2);radius];
g = decsg(gdm,'C1',('C1')');
geometryFromEdges(model,g);
msh = generateMesh(model,'Hmax',h,'GeometricOrder','linear');
p = msh.Nodes.';
tri = msh.Elements.';
E = [tri(:,[1 2]);tri(:,[2 3]);tri(:,[3 1])];
E = sort(E,2);
[ue,~,ic] = unique(E,'rows');
edgeCount = accumarray(ic,1,[size(ue,1),1]);
mesh.boundaryEdges = ue(edgeCount == 1,:);
mesh.p = p;
mesh.tri = tri;
mesh.elem2dof = tri;
mesh.ue = ue;
mesh.center = center;
mesh.radius = radius;
edgeVectors = p(ue(:,1),:)-p(ue(:,2),:);
mesh.h = max(hypot(edgeVectors(:,1),edgeVectors(:,2)));
end
