%% Hausdorff dimension: four-ball Schottky-type system (Section 6.4)
% Requires MATLAB with PDE Toolbox, initialized INTLAB (startintlab), and
% certify_schottky3d_intlab.m in the same folder or on the MATLAB path.
% eigs/fzero generate candidates; an independent interval checker verifies
% geometry, exact inversion formulas, interpolation and endpoint inequalities.
% A verified dimension enclosure is reported ONLY if cert.certified is true.
% All twelve branches g_j|_{B_i}, i ~= j, are retained; no tail correction.
% A single P1 tetrahedral mesh is translated to the four ball centers.

cert = struct('certified',false); % Invalidate any earlier workspace certificate.
try
    intval(1);
    assert(getround==0, 'Set nearest rounding with setround(0) first.');
catch ME
    error('schottky3dRun:INTLAB', ...
        'Initialize INTLAB with startintlab. Original error: %s',ME.message);
end
assert(exist('certify_schottky3d_intlab','file')==2, ...
    'Put certify_schottky3d_intlab.m on the MATLAB path.');
runCertificationSelftest = true; % Detect runtime issues before a large 3D mesh
if runCertificationSelftest
    certify_schottky3d_intlab('selftest');
end
certificateFile = 'schottky3d_certificate.mat';
certOpts = struct('ChunkSize',4096,'Verbose',true,'KeepResiduals',false);

h = 0.01                 % Initial target edge length; 3D refinement is costly
meshPadding = 0.005;       % Independent of h; must be <= epsilon
endpointPadding = 1e-7;    % Increase and rerun if a strict endpoint test fails
initialGuess = 0.38;

r = 0.5;
alpha = 0.75;
centers = alpha*[1 1 1; 1 -1 -1; -1 1 -1; -1 -1 1];
q = size(centers,1);
d = 3*sqrt(2)/2;
epsilon = 0.01;
a = 0.55;
t0 = 0.47;
C0 = 34;
C2 = 414;
% B_i = closed B(c_i,r), S_i = closed B(c_i,r+0.01),
% W_i = B(c_i,r+0.55); extension margin = 0.54.
assert(r+a < d/2, 'The conformal neighborhoods must be disjoint.');
assert(meshPadding > 0 && meshPadding <= epsilon, ...
    'meshPadding must lie in (0,epsilon].');
kappa = r^2/(d-r)^2;
assert(3*kappa^t0 < 1, 'The a priori dimension upper bound failed.');
assert(r^2/(d-r-epsilon) < r, 'Extended branches must map S_i into B_j.');

% Generate once at the origin, then translate the same mesh to each center.
assert(exist('make_P1_mesh_ball','file') == 2, ...
    'Put make_P1_mesh_ball.m in this folder or add it to the MATLAB path.');
meshOpts = struct('InnerRadius',r,'OuterRadius',r+epsilon, ...
    'MinQuality',0.25,'MinDihedralDeg',5,'ReturnEdges',true, ...
    'MaxTetrahedra',2e8);
template = make_P1_mesh_ball(h,r+meshPadding,[0,0,0],meshOpts);
assert(template.h <= h, 'The template exceeds the requested diameter cap.');
templateErr = (9*C2/16)*template.h^2*exp(C0*template.h);
assert(isfinite(templateErr) && templateErr < 1, ...
    'Actual template diameter %.8g gives err=%.8g; reduce h.', ...
    template.h,templateErr);
fprintf('Template: hmax=%.12g, quality minimum=%.6g, minimum angle=%.6g degrees\n', ...
    template.h,template.quality.minMeanRatio,template.quality.minDihedralDeg);
DT = cell(q,1);
Ndof = repmat(size(template.p,1),q,1);
hmax_i = zeros(q,1);
boundaryPlaneDistance = zeros(q,1);

for i = 1:q
    p = template.p+centers(i,:);
    DT{i} = triangulation(template.tet,p);
    shifted = p-centers(i,:);
    assert(max(sqrt(sum(shifted.^2,2))) <= r+epsilon, ...
        'A component mesh extends outside its extension set S_i.');
    assert(~isnan(pointLocation(DT{i},centers(i,:))), ...
        'A component mesh does not contain its center.');

    % A sufficient containment check: every boundary TRIANGLE lies in a
    % plane whose distance from the center is at least r. Thus every boundary
    % point is at distance >= r; together with center inclusion, this ensures
    % that the entire phase ball is contained in the tetrahedral domain.
    bf = template.boundaryFaces;
    A = shifted(bf(:,1),:);
    B = shifted(bf(:,2),:);
    C = shifted(bf(:,3),:);
    normal = cross(B-A,C-A,2);
    normalLength = sqrt(sum(normal.^2,2));
    assert(all(normalLength > 0), 'Degenerate boundary triangle detected.');
    planeDistance = abs(sum(normal.*A,2))./normalLength;
    boundaryPlaneDistance(i) = min(planeDistance);
    assert(boundaryPlaneDistance(i) >= r, ...
        'Ball containment check failed; refine h or increase meshPadding.');

    % A tetrahedron's diameter is its longest edge; use translated vertices.
    ev = p(template.ue(:,1),:)-p(template.ue(:,2),:);
    hmax_i(i) = max(sqrt(sum(ev.^2,2)));
end
hmax = max(hmax_i)
err = (9*C2/16)*hmax^2*exp(C0*hmax)
assert(isfinite(err) && err < 1, ...
    'The interpolation error bound must be less than one; reduce h.');
fprintf('Total ndof=%d, tetrahedra per ball=%d, hmax=%.12g, err=%.12g\n', ...
    sum(Ndof),size(template.tet,1),hmax,err);
for i = 1:q
    fprintf('Ball %d: ndof=%d, boundary plane distance=%.12g\n', ...
        i,Ndof(i),boundaryPlaneDistance(i));
end

% Cache branch images, four barycentric weights, and derivative magnitudes.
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
    'Upper endpoint is outside (0,0.47]; reduce h and rerun.');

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

%% Independent INTLAB verification of the exact four-ball system
% Freeze each actual translated mesh, rather than assuming translation was exact.
mesh3D = cell(q,1);
for i = 1:q
    mesh3D{i} = struct('p',DT{i}.Points,'tet',DT{i}.ConnectivityList);
end
% Release candidate-only matrices, location trees and large cached buffers.
clear funa Bu Bl branches DT template p ev A B C normal normalLength shifted
cert = certify_schottky3d_intlab(mesh3D,sl,su,l_vec,u_vec,certOpts);
% Save inputs and diagnostics even when a strict endpoint test is inconclusive.
save(certificateFile,'cert','mesh3D','sl','su','l_vec','u_vec', ...
    'certOpts','-v7.3');
assert(cert.certified, ...
    ['INTLAB did not certify this bracket. Inspect cert.lower and cert.upper; ' ...
     'increase endpointPadding or improve the positive test vectors.']);
fprintf('3D certificate and reproducible inputs saved to %s\n',certificateFile);
% To display the enclosure again, use: infsup(cert.dimension)

%% Local functions
function branches = prepare_schottky_branches(DT,Ndof,centers,r)
% Sphere inversions: g_j(x) = c_j + r^2*(x-c_j)/|x-c_j|^2.
% Their derivative OPERATOR NORM is r^2/|x-c_j|^2, not its cube.
q = size(centers,1);
offset = [0;cumsum(Ndof)];
branches = cell(q*(q-1),1);
b = 0;
for i = 1:q
    x = DT{i}.Points;
    for j = 1:q
        if i == j
            continue
        end
        v = x-centers(j,:);
        distanceSquared = sum(v.^2,2);
        Dphi = r^2./distanceSquared;
        phi = centers(j,:)+Dphi.*v;

        % Locate images in the TARGET ball's tetrahedral mesh.
        [ID,BC] = pointLocation(DT{j},phi);
        assert(all(isfinite(ID)) && all(isfinite(BC(:))), ...
            'A candidate branch image could not be located in its target mesh.');
        jj = DT{j}.ConnectivityList(ID,:);

        b = b+1;
        rows = repmat(offset(i)+(1:Ndof(i)).',1,4);
        cols = offset(j)+jj;
        branches{b}.rows = rows(:);
        branches{b}.cols = cols(:);
        branches{b}.BC = BC;
        branches{b}.Dphi = Dphi;
    end
end
end

function L = Perron_Assemble_Schottky(branches,N,t,type,err)
% (F_t f)_i(x) = sum_{j ~= i} ||Dg_j(x)||^t f_j(g_j(x)).
% Rows are evaluation nodes; columns are function-value nodes.
% type = 1: upper; -1: lower; 0: uncorrected.
% The four diagonal blocks are zero.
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

function mesh = make_P1_mesh_ball_pdetool(h,radius,center)
% P1 tetrahedral mesh of a ball, with complete boundary-face connectivity.
validateattributes(h,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(radius,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(center,{'numeric'},{'real','finite','vector','numel',3});
h = double(h);
radius = double(radius);
center = double(center(:).');
model = createpde();
model.Geometry = multisphere(radius);
msh = generateMesh(model,'Hmax',h,'GeometricOrder','linear');
p = msh.Nodes.'+center;
tet = msh.Elements.';
assert(size(tet,2) == 4, 'Expected four-node P1 tetrahedra.');
TR = triangulation(tet,p);
mesh.boundaryFaces = freeBoundary(TR);
mesh.ue = edges(TR);
mesh.p = p;
mesh.tet = tet;
mesh.elem2dof = tet;
mesh.center = center;
mesh.radius = radius;
ev = p(mesh.ue(:,1),:)-p(mesh.ue(:,2),:);
mesh.h = max(sqrt(sum(ev.^2,2)));
end
