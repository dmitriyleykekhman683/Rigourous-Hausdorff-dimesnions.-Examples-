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
