function mesh = make_P1_mesh_ball(hcap,R,center,opts)
%MAKE_P1_MESH_BALL Economical, checked P1 tetrahedral mesh of a padded ball.
% mesh = make_P1_mesh_ball(hcap,R,center,opts)
% MATLAB R2016b or newer; no Gmsh, DistMesh, PDE or Optimization Toolbox.
%
% Drop-in replacement for the earlier six-tetrahedra-per-cell version.
% Example for either Schottky driver:
%   opts = struct('InnerRadius',0.5,'OuterRadius',0.51);
%   template = make_P1_mesh_ball(0.01,0.505,[0 0 0],opts);
%
% The Cartesian core and six surrounding blocks use equiangular coordinates.
% Cell centers and common face edges form body-centered tetrahedra, avoiding
% the long body diagonals of the previous pulling triangulation. Interior
% faces that would produce flat/inverted or poor tetrahedra are repaired
% locally by adding one shared face center and splitting into two pyramids.
% Outer face centers are projected to the meshing sphere of radius R.
%
% hcap bounds the MEASURED diameter, not nominal spacing. Every returned
% tetrahedron meets the requested mean-ratio and minimum dihedral thresholds.
% The domain is polyhedral, not an exact curved-boundary ball. Specify
% InnerRadius < R to require containment of the physical ball, e.g. 0.5.
%
% Options (all optional; previous option names remain supported):
% InnerRadius=0, OuterRadius=Inf, MinQuality=0.25, MinDihedralDeg=5,
% MaxRefinements=3, MaxTetrahedra=2e7, ReturnEdges=true,
% StoreQuality=false, ChunkSize=100000, Verbose=true.
%
% Outputs compatible with both existing Schottky drivers:
% p, tet, ue, boundaryFaces, h (actual maximum edge length), quality,
% boundaryPlaneDistance, maxRadius, subdivisions, radialLayers, center,
% radius, requestedH, method. constructionStats describes local repairs.
% A tetrahedron's diameter is the longest of its six edges.
% Q=12*(3*volume)^(2/3)/sum(six squared edges): regular tetrahedron Q=1.
%
% All checks use ordinary doubles. This GENERATES candidate meshes; it does
% not replace the independent INTLAB geometry/operator/endpoint certificate.

if nargin < 3 || isempty(center), center = [0 0 0]; end
if nargin < 4 || isempty(opts), opts = struct(); end
validateattributes(hcap,{'double'},{'scalar','real','finite','positive'});
validateattributes(R,{'double'},{'scalar','real','finite','positive'});
validateattributes(center,{'double'},{'vector','numel',3,'real','finite'});
center = reshape(center,1,3);
o = defaults(opts);
assert(o.InnerRadius >= 0 && o.InnerRadius < R, ...
    'InnerRadius must satisfy 0 <= InnerRadius < R.');
assert(o.OuterRadius >= R,'OuterRadius must be at least R.');

% Independent angular/radial resolutions. These are starting estimates only;
% acceptance always uses all actual tetrahedron edges and boundary planes.
% 0.5 percent headroom is ample for translating the Schottky balls.
acceptedCap = 0.995*hcap;
n = max(4,2*ceil((pi*R/(2*acceptedCap))/2));
k = max(2,ceil(0.5*R/acceptedCap));
for attempt = 0:o.MaxRefinements
    H = n^3+6*k*n^2;
    Fb = 6*n^2;
    minimumTets = 12*H+2*Fb;
    assert(isfinite(minimumTets) && minimumTets <= o.MaxTetrahedra, ...
        ['Initial mesh needs at least %.0f tetrahedra per ball before local ' ...
         'repairs. Use a larger hcap or increase opts.MaxTetrahedra.'],minimumTets);
    if o.Verbose
        fprintf('Ball mesh attempt %d: angular n=%d, radial layers=%d\n',attempt+1,n,k);
    end
    [p,tet,outerFaces,stats] = build_centered_blocks(n,k,R,o);
    p = p+center;
    [tet,quality,hactual,qvalues] = measure_tets(p,tet,o);
    assert(quality.minMeanRatio >= o.MinQuality, ...
        'Mean-ratio quality %.8g is below the requested %.8g.', ...
        quality.minMeanRatio,o.MinQuality);
    assert(quality.minDihedralDeg >= o.MinDihedralDeg, ...
        'Minimum dihedral %.8g degrees is below the requested %.8g.', ...
        quality.minDihedralDeg,o.MinDihedralDeg);

    shifted = p-center;
    A = shifted(outerFaces(:,1),:);
    B = shifted(outerFaces(:,2),:);
    C = shifted(outerFaces(:,3),:);
    normal = cross(B-A,C-A,2);
    normalLength = sqrt(sum(normal.^2,2));
    assert(all(normalLength > 0),'Degenerate boundary face.');
    planeMin = min(abs(sum(A.*normal,2))./normalLength);
    maxRadius = max(sqrt(sum(shifted.^2,2)));
    roundoff = 128*eps(max([R,abs(center)]));
    assert(maxRadius <= R+roundoff,'A vertex lies outside the meshing sphere.');
    assert(maxRadius <= o.OuterRadius+roundoff, ...
        'A vertex lies outside the permitted extension region.');
    sizeOK = hactual <= acceptedCap;
    containsOK = planeMin >= o.InnerRadius;
    if sizeOK && containsOK, break; end
    reason = sprintf('hmax=%.12g (cap %.12g), boundary plane=%.12g (need %.12g)', ...
        hactual,acceptedCap,planeMin,o.InnerRadius);
    if attempt == o.MaxRefinements
        error('BallMesh:AcceptanceFailed','No accepted mesh: %s.',reason);
    end
    if o.Verbose, fprintf('Refining: %s\n',reason); end
    factor = 1.02;
    if ~sizeOK, factor = max(factor,1.01*hactual/acceptedCap); end
    if ~containsOK, factor = max(factor,1.2); end
    n = 2*ceil(factor*n/2);
    k = ceil(factor*k);
    clear p tet outerFaces qvalues
end

TR = triangulation(tet,p);
bf = freeBoundary(TR);
assert(size(bf,1) == 24*n^2 && ...
    isequal(sortrows(sort(bf,2)),sortrows(sort(outerFaces,2))), ...
    'Unexpected boundary: mesh has a crack, hole, or inconsistent interface.');
assert(isfinite(pointLocation(TR,center)), ...
    'The tetrahedral domain does not contain its center.');

% Construction is a topological ball. Center inclusion and boundary planes
% at least InnerRadius away imply containment of that entire inner ball.
% Convexity of the outer spherical container gives the outer radius bound
% throughout each straight tetrahedron, not only at the vertices.
mesh.p = p;
mesh.tet = tet;
mesh.elem2dof = tet;
mesh.boundaryFaces = bf;
if o.ReturnEdges
    mesh.ue = edges(TR);
    hedge = 0;
    for first = 1:o.ChunkSize:size(mesh.ue,1)
        ix = first:min(first+o.ChunkSize-1,size(mesh.ue,1));
        ev = p(mesh.ue(ix,1),:)-p(mesh.ue(ix,2),:);
        hedge = max(hedge,max(sqrt(sum(ev.^2,2))));
    end
    assert(abs(hedge-hactual) <= 64*eps(max(hedge,hactual)), ...
        'Independent diameter checks disagree.');
else
    mesh.ue = zeros(0,2);
end
mesh.h = hactual;
mesh.quality = quality;
if o.StoreQuality, mesh.meanRatio = qvalues; end
mesh.boundaryPlaneDistance = planeMin;
mesh.maxRadius = maxRadius;
mesh.subdivisions = n;
mesh.radialLayers = k;
mesh.center = center;
mesh.radius = R;
mesh.requestedH = hcap;
mesh.constructionStats = stats;
mesh.method = 'equiangular blocks with body-centered tetrahedra and local face repairs';
if o.Verbose
    fprintf('Accepted: vertices=%d, tetrahedra=%d, repaired faces=%d\n', ...
        size(p,1),size(tet,1),stats.repairedFaces);
    fprintf('hmax=%.12g <= %.12g, Qmin=%.6f, dihedral=[%.4f, %.4f] deg\n', ...
        hactual,hcap,quality.minMeanRatio,quality.minDihedralDeg,quality.maxDihedralDeg);
    fprintf('Boundary plane minimum=%.12g; maximum radius=%.12g\n',planeMin,maxRadius);
end
end

function [p,tet,bf,stats] = build_centered_blocks(n,k,R,o)
% Logical vertices are shared across blocks before geometric mapping.
a = 0.5*R;
[X,Y,Z] = ndgrid(tan((pi/4)*linspace(-1,1,n+1)));
w = [X(:),Y(:),Z(:)];
nc = size(w,1);
% tan(pi/4) may differ from 1 by an ulp on some platforms. Determine the
% boundary from logical indices, not from that floating-point equality.
[I,J,K] = ndgrid(0:n);
boundary = find(I(:)==0 | I(:)==n | J(:)==0 | J(:)==n | K(:)==0 | K(:)==n);
clear X Y Z I J K
wb = w(boundary,:);
Nb = 6*n^2+2;
assert(numel(boundary)==Nb,'Incorrect cube boundary count.');
H = n^3+6*k*n^2;
assert(nc+k*Nb+7*H+6*n^2 < double(intmax('uint32')), ...
    'Mesh index count exceeds the internal uint32 range.');
p = zeros(nc+k*Nb,3);
p(1:nc,:) = a*w;
clear w
normw = sqrt(sum(wb.^2,2));

[U,V] = ndgrid(0:n-1);
uv = [U(:),V(:)];
quad = zeros(6*n^2,4,'uint32');
pos = 0;
for axis = 1:3
    other = setdiff(1:3,axis);
    for side = [0 n]
        ijk = zeros(n^2,3); ijk(:,axis) = side; ijk(:,other) = uv;
        du = zeros(1,3); du(other(1)) = 1;
        dv = zeros(1,3); dv(other(2)) = 1;
        quad(pos+(1:n^2),:) = uint32([cube_id(ijk,n),cube_id(ijk+du,n), ...
            cube_id(ijk+du+dv,n),cube_id(ijk+dv,n)]);
        pos = pos+n^2;
    end
end
[I,J,K] = ndgrid(0:n-1);
base = 1+I(:)+(n+1)*J(:)+(n+1)^2*K(:);
clear I J K
offset = [0,1,n+2,n+1,(n+1)^2,(n+1)^2+1, ...
    (n+1)^2+n+2,(n+1)^2+n+1];
hex = zeros(H,8,'uint32');
hex(1:n^3,:) = uint32(base+offset);
clear base
prev = uint32((1:nc).');
for layer = 1:k
    t = layer/k;
    ids = nc+(layer-1)*Nb+(1:Nb);
    p(ids,:) = ((1-t)*a+t*R./normw).*wb;
    cur = zeros(nc,1,'uint32'); cur(boundary) = uint32(ids);
    rows = n^3+(layer-1)*size(quad,1)+(1:size(quad,1));
    hex(rows,:) = [prev(quad),cur(quad)];
    prev = cur;
end
clear prev cur quad wb uv U V boundary normw
nv = size(p,1);
cellCenter = zeros(H,3);
for j = 1:8, cellCenter = cellCenter+p(hex(:,j),:)/8; end

% Unique quadrilateral faces and their one or two owning cells. Integer
% connectivity halves the storage needed for the large construction arrays.
faces = [1 2 3 4;5 6 7 8;1 2 6 5;2 3 7 6;3 4 8 7;4 1 5 8];
Q = zeros(6*H,4,'uint32');
for f = 1:6, Q((f-1)*H+(1:H),:) = hex(:,faces(f,:)); end
clear hex
owner = repmat(uint32((1:H).'),6,1);
[~,ia,ic] = unique(sort(Q,2),'rows');
counts = accumarray(ic,1);
assert(all(counts==1 | counts==2),'Nonmanifold block face.');
owner1 = owner(ia);
owner2 = uint32(accumarray(ic,double(owner))-double(owner1));
q = Q(ia,:);
isBoundary = counts==1;
assert(sum(isBoundary)==6*n^2,'Unexpected block boundary.');
clear Q owner ia ic counts

qb = q(isBoundary,:);
surfaceCenter = zeros(size(qb,1),3);
for j = 1:4, surfaceCenter = surfaceCenter+p(qb(:,j),:)/4; end
surfaceCenter = R*surfaceCenter./sqrt(sum(surfaceCenter.^2,2));
p = [p;cellCenter;surfaceCenter];
clear cellCenter surfaceCenter
c1 = uint32(nv)+owner1;
c2 = uint32(nv)+owner2;
c2(isBoundary) = uint32(nv+H+(1:sum(isBoundary)));
clear owner1 owner2

repair = choose_repairs(p,q,c1,c2,isBoundary,o);
nr = sum(repair);
nt = 4*size(q,1)+4*nr;
assert(nt <= o.MaxTetrahedra, ...
    ['Mesh including local repairs needs %.0f tetrahedra per ball; ' ...
     'use a larger hcap or increase opts.MaxTetrahedra.'],nt);
if o.Verbose
    fprintf('Local repairs: %d faces; final tetrahedra: %d\n',nr,nt);
end
repairCenter = zeros(nr,3);
qr = q(repair,:);
for j = 1:4, repairCenter = repairCenter+p(qr(:,j),:)/4; end
faceCenterID = zeros(size(q,1),1,'uint32');
faceCenterID(repair) = uint32(size(p,1)+(1:nr));
p = [p;repairCenter];
clear repairCenter qr

% Four tetrahedra across a sound interior face; eight for a repaired face.
% Four tetrahedra connect each outer quadrilateral to its projected center.
tet = zeros(nt,4,'uint32');
bf = zeros(4*sum(isBoundary),3);
good = ~repair;
pos = 0;
Fb = sum(isBoundary);
for j = 1:4
    jj = mod(j,4)+1;
    rows = pos+(1:sum(good));
    tet(rows,:) = [c1(good),c2(good),q(good,j),q(good,jj)];
    pos = pos+numel(rows);
    rows = pos+(1:nr);
    tet(rows,:) = [c1(repair),faceCenterID(repair),q(repair,j),q(repair,jj)];
    pos = pos+nr;
    rows = pos+(1:nr);
    tet(rows,:) = [c2(repair),faceCenterID(repair),q(repair,j),q(repair,jj)];
    pos = pos+nr;
    bf((j-1)*Fb+(1:Fb),:) = double([c2(isBoundary),q(isBoundary,j),q(isBoundary,jj)]);
end
assert(pos==nt,'Incorrect centered tetrahedron count.');
stats = struct('hexahedralCells',H,'quadrilateralFaces',size(q,1), ...
    'boundaryQuadrilaterals',Fb,'repairedFaces',nr);
% Return standard double connectivity for triangulation and INTLAB clients.
clear q c1 c2 faceCenterID qb repair good
tet = double(tet);
end

function id = cube_id(x,n)
id = 1+x(:,1)+(n+1)*x(:,2)+(n+1)^2*x(:,3);
end

function repair = choose_repairs(p,q,c1,c2,isBoundary,o)
% Four tetrahedra across a nonplanar face can be inverted or very flat.
% Check against the orientation of the two constituent cell pyramids and
% repair locally. This does not change the triangulation of neighboring faces.
repair = false(size(q,1),1);
repairQuality = max(0.30,o.MinQuality);
pair = nchoosek(1:4,2);
for first = 1:o.ChunkSize:size(q,1)
    ix = first:min(first+o.ChunkSize-1,size(q,1));
    qq = q(ix,:);
    A = p(c1(ix),:); B = p(c2(ix),:);
    fc = zeros(numel(ix),3);
    for j = 1:4, fc = fc+p(qq(:,j),:)/4; end
    ref = sign(sum((fc-A).*cross(p(qq(:,1),:)-A,p(qq(:,2),:)-A,2),2));
    assert(all(ref~=0),'Degenerate block face pyramid.');
    bad = false(numel(ix),1);
    outer = isBoundary(ix);
    for j = 1:4
        C = p(qq(:,j),:); D = p(qq(:,mod(j,4)+1),:);
        left = sum((fc-A).*cross(C-A,D-A,2),2);
        right = sum((fc-B).*cross(C-B,D-B,2),2);
        assert(all(left.*ref>0) && all(right(~outer).*ref(~outer)<0), ...
            'A block is not star-shaped about its cell center.');
        determinant = sum((B-A).*cross(C-A,D-A,2),2);
        P = {A,B,C,D};
        sumEdge2 = zeros(numel(ix),1);
        for e = 1:6
            sumEdge2 = sumEdge2+sum((P{pair(e,1)}-P{pair(e,2)}).^2,2);
        end
        quality = 12*(abs(determinant)/2).^(2/3)./sumEdge2;
        assert(all(determinant(outer).*ref(outer)>0), ...
            'An outer boundary pyramid is inverted.');
        bad = bad | determinant.*ref<=0 | quality<repairQuality | ~isfinite(quality);
    end
    repair(ix) = bad & ~outer;
end
end

function o = defaults(opts)
assert(isstruct(opts) && isscalar(opts),'opts must be a scalar struct.');
o = struct('InnerRadius',0,'OuterRadius',Inf,'MinQuality',0.25, ...
    'MinDihedralDeg',5,'MaxRefinements',3,'MaxTetrahedra',2e7, ...
    'ReturnEdges',true,'StoreQuality',false,'ChunkSize',100000,'Verbose',true);
names = fieldnames(opts);
for j = 1:numel(names)
    assert(isfield(o,names{j}),'Unknown option: %s.',names{j});
    o.(names{j}) = opts.(names{j});
end
validateattributes(o.InnerRadius,{'numeric'},{'real','scalar','finite','nonnegative'});
validateattributes(o.OuterRadius,{'numeric'},{'real','scalar','positive','nonnan'});
validateattributes(o.MinQuality,{'numeric'},{'real','scalar','finite','>',0,'<=',1});
validateattributes(o.MinDihedralDeg,{'numeric'},{'real','scalar','finite','>=',0,'<',90});
validateattributes(o.MaxRefinements,{'numeric'},{'real','scalar','finite','integer','>=',0});
validateattributes(o.MaxTetrahedra,{'numeric'},{'real','scalar','finite','integer','positive'});
validateattributes(o.ChunkSize,{'numeric'},{'real','scalar','finite','integer','positive'});
for name = {'ReturnEdges','StoreQuality','Verbose'}
    x = o.(name{1});
    assert(isscalar(x) && (islogical(x) || isnumeric(x)) && (x==0 || x==1), ...
        '%s must be true or false.',name{1});
end
end


function [tet,s,hmax,qvalues] = measure_tets(p,tet,o)
s = struct('minMeanRatio',Inf,'minDihedralDeg',Inf,'maxDihedralDeg',0, ...
    'minVolume',Inf,'maxVolume',0,'minEdge',Inf,'minDiameter',Inf, ...
    'totalVolume',0,'tetrahedronCount',size(tet,1),'vertexCount',size(p,1));
hmax = 0;
if o.StoreQuality, qvalues = zeros(size(tet,1),1); else, qvalues = []; end
pair = nchoosek(1:4,2);
for first = 1:o.ChunkSize:size(tet,1)
    ix = first:min(first+o.ChunkSize-1,size(tet,1));
    tt = tet(ix,:);
    A = p(tt(:,1),:); B = p(tt(:,2),:);
    C = p(tt(:,3),:); D = p(tt(:,4),:);
    determinant = sum((B-A).*cross(C-A,D-A,2),2);
    assert(all(isfinite(determinant)) && all(determinant~=0), ...
        'Zero-volume or nonfinite tetrahedron; coordinates may be underresolved.');
    neg = determinant < 0;
    tt(neg,[2 3]) = tt(neg,[3 2]);
    tet(ix,:) = tt;
    % Absolute determinants and angles do not depend on orientation.
    P = {A,B,C,D};
    sumEdge2 = zeros(numel(ix),1);
    maxEdge2 = zeros(numel(ix),1);
    for j = 1:6
        ell2 = sum((P{pair(j,1)}-P{pair(j,2)}).^2,2);
        sumEdge2 = sumEdge2+ell2;
        maxEdge2 = max(maxEdge2,ell2);
        s.minEdge = min(s.minEdge,sqrt(min(ell2)));
    end
    vol = abs(determinant)/6;
    q = 12*(3*vol).^(2/3)./sumEdge2;
    assert(all(isfinite(q)) && all(q>0),'Invalid tetrahedral quality.');
    s.minMeanRatio = min(s.minMeanRatio,min(q));
    if o.StoreQuality, qvalues(ix) = q; end
    s.minVolume = min(s.minVolume,min(vol));
    s.maxVolume = max(s.maxVolume,max(vol));
    s.totalVolume = s.totalVolume+sum(vol);
    hmax = max(hmax,sqrt(max(maxEdge2)));
    s.minDiameter = min(s.minDiameter,sqrt(min(maxEdge2)));

    % Outward normals to the four faces, opposite vertices 1,...,4.
    face = [2 3 4;1 3 4;1 2 4;1 2 3];
    normals = cell(4,1);
    for j = 1:4
        O = P{face(j,1)};
        nn = cross(P{face(j,2)}-O,P{face(j,3)}-O,2);
        flip = sum(nn.*(P{j}-O),2)>0;
        nn(flip,:) = -nn(flip,:);
        norms = sqrt(sum(nn.^2,2));
        assert(all(norms>0),'Degenerate tetrahedron face.');
        normals{j} = nn./norms;
    end
    for j = 1:6
        cosine = -sum(normals{pair(j,1)}.*normals{pair(j,2)},2);
        theta = acosd(max(-1,min(1,cosine)));
        s.minDihedralDeg = min(s.minDihedralDeg,min(theta));
        s.maxDihedralDeg = max(s.maxDihedralDeg,max(theta));
    end
end
end
