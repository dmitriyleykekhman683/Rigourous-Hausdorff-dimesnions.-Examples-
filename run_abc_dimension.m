%% Hausdorff dimension estimates for the quadratic abc example (Section 6.3)
% Requires MATLAB with PDE Toolbox. Local functions are included below.
% Produces FLOATING-POINT enclosure candidates. Rigorous certification needs
% interval bounds for geometry, matrix assembly, and endpoint inequalities.
% The pointLocation calls follow the original implementation.

h = 1e-3;                    % Target edge length; mesh.h is the measured size
endpointPadding = 1e-7;     % Increase and rerun if an endpoint test fails

mesh = make_P1_mesh_disk_pdetool(h, 0.2+2*h, [0,0]);
DT = triangulation(mesh.tri, mesh.p);

% Optional display:
% figure; triplot(mesh.tri, mesh.p(:,1), mesh.p(:,2)); axis equal tight;

% Verify X = closed B(0,0.2) is contained in X_h, and X_h in S = closed B(0,0.21).
assert(max(hypot(mesh.p(:,1), mesh.p(:,2))) <= 0.21, ...
    'The computational mesh extends outside S.');
assert(~isnan(pointLocation(DT, [0,0])), ...
    'The computational mesh does not contain the origin.');

be = mesh.boundaryEdges;
A = mesh.p(be(:,1),:);
B = mesh.p(be(:,2),:);
V = B - A;
tseg = -sum(A.*V,2)./sum(V.^2,2);
tseg = max(0, min(1, tseg));
closest = A + tseg.*V;
boundaryDistance = min(hypot(closest(:,1), closest(:,2)));
assert(boundaryDistance >= 0.2, ...
    'The polygonal mesh does not contain the entire phase disk.');

hmax = mesh.h;
err = (24205/3)*hmax^2*exp(435*hmax);
assert(isfinite(err) && err < 1, ...
    'The interpolation error bound must be less than one.');
Ndof = size(mesh.p,1);
fprintf('ndof=%d, hmax=%.12g, interpolation error=%.12g\n', ...
    Ndof, hmax, err);

% Optional uncorrected computation:
% funa = @(s) log(eigs(Perron_Assemble_abs(Ndof, DT, s, 0, 0), ...
%     1, 'largestreal'));
% sa = fzero(funa, 0.63);

%% Upper endpoint: root -> outward shift -> assembly -> test
 tic
funa = @(s) log(eigs(Perron_Assemble_abs(Ndof, DT, s, 1, err), ...
    1, 'largestreal'));
su_root = fzero(funa, 0.63);
su = su_root + endpointPadding;
toc
assert(su > 0 && su <= 0.693, ...
    'Upper endpoint is outside the range of the derivative bounds.');

Bu = Perron_Assemble_abs(Ndof, DT, su, 1, err);
[u_vec, ~, flagu] = eigs(Bu, 1, 'largestreal');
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
funa = @(s) log(eigs(Perron_Assemble_abs(Ndof, DT, s, -1, err), ...
    1, 'largestreal'));
sl_root = fzero(funa, 0.63);
sl = sl_root - endpointPadding;
toc
assert(sl > 0 && sl <= 0.693, ...
    'Lower endpoint is outside the range of the derivative bounds.');

Bl = Perron_Assemble_abs(Ndof, DT, sl, -1, err);
[l_vec, ~, flagl] = eigs(Bl, 1, 'largestreal');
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
fprintf('Floating-point enclosure candidate: [%.12f, %.12f]\n', sl, su);
fprintf('Midpoint: %.12f; half-width: %.12g\n', midvalue, midwidth);
fprintf('Upper ratio: %.12g; lower ratio: %.12g\n', upperRatio, lowerRatio);

%% Local functions
function L = Perron_Assemble_abs(Ndof, DT, s, type, err)
% Assemble the P1 approximation of the one-step transfer operator.
% type = 1: upper matrix; -1: lower matrix; 0: uncorrected matrix.
% Rows represent evaluation points; columns represent nodal values.

L = sparse(Ndof,Ndof);
ii = repmat(1:Ndof,[1 3]);
x = DT.Points(:,1);
y = DT.Points(:,2);

Re_phi = zeros(Ndof,3);
Im_phi = zeros(Ndof,3);

% phi_1(z) = 0.25i*z + 0.1 + 0.1*z^2
Re_phi(:,1) = 0.1 + 0.1*(x.^2-y.^2) - 0.25*y;
Im_phi(:,1) = 0.25*x + 0.2*x.*y;

% phi_2(z) = 0.2i*z - 0.1 - 0.1i + 0.05*z^2
Re_phi(:,2) = -0.1 + 0.05*(x.^2-y.^2) - 0.2*y;
Im_phi(:,2) = -0.1 + 0.2*x + 0.1*x.*y;

% phi_3(z) = 0.1*z + 0.1 - 0.1i + 0.04*z^2
Re_phi(:,3) = 0.1 + 0.04*(x.^2-y.^2) + 0.1*x;
Im_phi(:,3) = -0.1 + 0.1*y + 0.08*x.*y;

Dphi = zeros(Ndof,3);
Dphi(:,1) = sqrt((0.2*x).^2 + (0.25+0.2*y).^2);
Dphi(:,2) = sqrt((0.1*x).^2 + (0.2+0.1*y).^2);
Dphi(:,3) = sqrt((0.1+0.08*x).^2 + (0.08*y).^2);

for k = 1:3
    [ID, BC] = pointLocation(DT,[Re_phi(:,k) Im_phi(:,k)]);
    jj = DT.ConnectivityList(ID,:);
    value = BC.*(Dphi(:,k).^s);
    if type == 1
        L = L + sparse(ii(:),jj(:),value(:),Ndof,Ndof)/(1-err);
    elseif type == -1
        L = L + sparse(ii(:),jj(:),value(:),Ndof,Ndof)/(1+err);
    else
        L = L + sparse(ii(:),jj(:),value(:),Ndof,Ndof);
    end
end
end

function mesh = make_P1_mesh_disk_pdetool(h, radius, center)
% Linear triangular mesh of a disk; requires PDE Toolbox.
% The polygonal mesh approximates the requested circle. The caller checks
% containment of the smaller phase disk and inclusion in the extension set.
validateattributes(h, {'numeric'}, {'real','finite','scalar','positive'});
validateattributes(radius, {'numeric'}, {'real','finite','scalar','positive'});
validateattributes(center, {'numeric'}, {'real','finite','vector','numel',2});
center = double(center(:).');
h = double(h);
radius = double(radius);

model = createpde();
gdm = [1; center(1); center(2); radius];
g = decsg(gdm, 'C1', ('C1')');
geometryFromEdges(model,g);
msh = generateMesh(model,'Hmax',h,'GeometricOrder','linear');
p = msh.Nodes.';
tri = msh.Elements.';

E = [tri(:,[1 2]); tri(:,[2 3]); tri(:,[3 1])];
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
edgeVectors = p(ue(:,1),:) - p(ue(:,2),:);
edgeLens = hypot(edgeVectors(:,1),edgeVectors(:,2));
mesh.h = max(edgeLens);
end