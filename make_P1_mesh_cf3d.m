function mesh=make_P1_mesh_cf3d(hcap,opts)
%MAKE_P1_MESH_CF3D Schottky ball mesher plus conforming x1>=0 clipping.
% mesh=make_P1_mesh_cf3d(0.01,opts). Requires make_P1_mesh_ball.m supplied
% with this package (the user's unchanged Schottky mesher).
% Produces a candidate mesh for X=Bbar((.5,0,0),.5), in the extension ball
% S=Bbar((.5,0,0),.51), with measured tetrahedron diameter <= hcap.
% opts are forwarded to make_P1_mesh_ball; InnerRadius=.5, OuterRadius=.51,
% ReturnEdges=false are fixed for this problem. No Gmsh or PDE Toolbox.
%
% Each cut source edge gets ONE globally shared plane-intersection vertex.
% Shared clipped face polygons use the same minimum-index fan diagonal.
% Four-vertex clipped cells stay single tetrahedra; other clipped cells are
% coned from their centroids to these face triangulations. The cap is x1=0.
% Cut-cell tetrahedra can have lower quality than the source ball mesh;
% actual post-clipping quality is reported rather than claimed unchanged.
% All generation checks use doubles; certification verifies independently.
if nargin<2 || isempty(opts)
    opts = struct;
end
validateattributes(hcap,{'double'},{'scalar','real','finite','positive'});
assert(exist('make_P1_mesh_ball','file')==2,'Put make_P1_mesh_ball.m on the MATLAB path.');
opts.InnerRadius=.5; opts.OuterRadius=.51; opts.ReturnEdges=false;
base=make_P1_mesh_ball(hcap,.5075,[.5 0 0],opts);
P=base.p; T=base.tet; baseQuality=base.quality;
baseCounts=[size(P,1),size(T,1)];
clear base
% Snapping only a very thin candidate layer makes near-coincident plane
% intersections robust. The final mesh is measured/certified after snapping.
snapTolerance=1e-10*hcap;
P(abs(P(:,1))<=snapTolerance,1)=0;
[P,T,clipping]=clip_tetra_mesh_x1(P,T);
used=unique(T(:)); remap=zeros(size(P,1),1); remap(used)=1:numel(used);
P=P(used,:); T=reshape(remap(T),size(T));
origin=find(all(P==0,2));
assert(numel(origin)==1, ...
    'Expected the ball mesher''s central radial edge to supply the exact origin.');
[T,quality,hactual]=measure_local(P,T);
assert(hactual<=hcap,'Post-clipping diameter exceeds hcap; reduce the source mesh cap.');
assert(all(P(:,1)>=0),'A clipped vertex lies in x1<0.');
maxRadius=max(sqrt(sum(bsxfun(@minus,P,[.5 0 0]).^2,2)));
assert(maxRadius<=.51,'Clipped mesh leaves the extension ball.');
DT=triangulation(T,P); F=freeBoundary(DT);
center=[.5 0 0]; A=bsxfun(@minus,P(F(:,1),:),center);
B=bsxfun(@minus,P(F(:,2),:),center); C=bsxfun(@minus,P(F(:,3),:),center);
normal=cross(B-A,C-A,2); len=sqrt(sum(normal.^2,2));
assert(all(len>0),'Degenerate boundary face after clipping.');
distance=abs(sum(A.*normal,2))./len;
flat=all(reshape(P(F(:),1)==0,size(F)),2);
distance(flat)=.5; % exact flat-plane distance, not an approximate zero-margin test
assert(min(distance)>=.5,'Clipped mesh does not pass the phase-ball supporting-plane check.');
assert(isfinite(pointLocation(DT,center)),'Clipped mesh does not contain the phase center.');
mesh=struct('p',P,'tet',T,'elem2dof',T,'boundaryFaces',F,'h',hactual, ...
    'originID',origin,'quality',quality,'baseQuality',baseQuality, ...
    'baseCounts',baseCounts,'boundaryPlaneDistance',min(distance),'maxRadius',maxRadius, ...
    'requestedH',hcap,'clipping',clipping,'center',center,'radius',.5075, ...
    'method','make_P1_mesh_ball followed by shared-edge half-space clipping');
fprintf('Clipped ball: %d vertices, %d tetrahedra; hmax=%.12g; Qmin=%.6g\n', ...
    size(P,1),size(T,1),hactual,quality.minMeanRatio);
end

function [T,q,h]=measure_local(P,T)
h=0;q=struct('minMeanRatio',Inf,'minVolume',Inf,'tetrahedronCount',size(T,1));
pairs=nchoosek(1:4,2);
for first=1:100000:size(T,1)
    ids=first:min(first+99999,size(T,1));S=T(ids,:);
    A=P(S(:,1),:); B=P(S(:,2),:); C=P(S(:,3),:);D=P(S(:,4),:);
    detT=sum((B-A).*cross(C-A,D-A,2),2);
    assert(all(isfinite(detT)) && all(detT~=0),'A clipped tetrahedron is degenerate.');
    negative=detT<0;S(negative,[2 3])=S(negative,[3 2]);T(ids,:)=S;
    V={A,B,C,D}; edgeSum=zeros(numel(ids),1);
    for e=1:6
        ell2=sum((V{pairs(e,1)}-V{pairs(e,2)}).^2,2);
        edgeSum=edgeSum+ell2;h=max(h,sqrt(max(ell2)));
    end
    quality=12*(abs(detT)/2).^(2/3)./edgeSum;
    q.minMeanRatio=min(q.minMeanRatio,min(quality));q.minVolume=min(q.minVolume,min(abs(detT))/6);
end
end
