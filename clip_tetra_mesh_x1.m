function [P,T,stats]=clip_tetra_mesh_x1(P,T)
% Conforming candidate clipping at x1=0; all geometric checks are separate.
NT=size(T,1); inside=true(NT,1); outside=true(NT,1);
for j=1:4
    x=P(T(:,j),1); inside=inside & x>=0; outside=outside & x<=0;
end
cut=find(~inside & ~outside); C=T(cut,:);
kept=T(inside & ~outside,:); removed=sum(outside);
clear T inside outside x
NC=size(C,1); originalVertices=size(P,1);
if NC==0
    T=kept; stats=struct('cutSourceTetrahedra',0,'removedTetrahedra',removed,'intersectionVertices',0);
    return
end
pairs=nchoosek(1:4,2); E=zeros(6*NC,2);
for e=1:6, E((e-1)*NC+(1:NC),:)=sort(C(:,pairs(e,:)),2); end
[UE,~,ic]=unique(E,'rows'); clear E
x=P(UE(:,1),1); y=P(UE(:,2),1);
crossing=(x<0 & y>0)|(x>0 & y<0);
ids=zeros(size(UE,1),1);
U=UE(crossing,:);
t=-P(U(:,1),1)./(P(U(:,2),1)-P(U(:,1),1));
V=P(U(:,1),:)+bsxfun(@times,t,P(U(:,2),:)-P(U(:,1),:)); V(:,1)=0;
ids(crossing)=originalVertices+(1:size(V,1));
intersectionCount=size(V,1);P=[P;V];
edgeIDs=reshape(ids(ic),NC,6); clear UE ic x y crossing ids U V t
pairIndex=[0 1 2 3;1 0 4 5;2 4 0 6;3 5 6 0];
faces=[2 3 4;1 4 3;1 2 4;1 3 2];
newT=zeros(12*NC,4); pos=0;
for k=1:NC
    cell=C(k,:); x=P(cell,1); eid=edgeIDs(k,:);
    v=unique([cell(x>=0),eid(eid>0)]);
    if numel(v)==4
        pos=pos+1; newT(pos,:)=v; continue
    end
    assert(numel(v)>=5 && numel(v)<=6,'Unexpected clipped tetrahedron vertex count.');
    triangles=zeros(12,3); nf=0;
    for f=1:4
        face=faces(f,:); polygon=[];
        for j=1:3
            a=face(j); b=face(mod(j,3)+1);
            if x(a)>=0 && x(b)>=0
                polygon(end+1)=cell(b); %#ok<AGROW>
            elseif x(a)>=0 && x(b)<0
                polygon(end+1)=intersection_local(a,b,cell,x,eid,pairIndex); %#ok<AGROW>
            elseif x(a)<0 && x(b)>=0
                polygon(end+1)=intersection_local(a,b,cell,x,eid,pairIndex); %#ok<AGROW>
                polygon(end+1)=cell(b); %#ok<AGROW>
            end
        end
        polygon=unique(polygon,'stable');
        fan=fan_local(polygon); count=size(fan,1);
        triangles(nf+(1:count),:)=fan; nf=nf+count;
    end
    cap=v(P(v,1)==0);
    yz=P(cap,2:3); m=mean(yz,1);
    [~,order]=sort(atan2(yz(:,2)-m(2),yz(:,1)-m(1)));
    cap=cap(order(end:-1:1));
    fan=fan_local(cap); count=size(fan,1);
    triangles(nf+(1:count),:)=fan; nf=nf+count;
    center=size(P,1)+1; P(center,:)=mean(P(v,:),1);
    rows=pos+(1:nf);newT(rows,:)=[repmat(center,nf,1),triangles(1:nf,:)];pos=pos+nf;
end
T=[kept;newT(1:pos,:)];
stats=struct('cutSourceTetrahedra',NC,'removedTetrahedra',removed, ...
    'intersectionVertices',intersectionCount,'centroidVertices',size(P,1)-originalVertices-intersectionCount,'newTetrahedra',pos);
end

function id=intersection_local(a,b,cell,x,eid,pairIndex)
if x(a)==0, id=cell(a); elseif x(b)==0, id=cell(b);
else, id=eid(pairIndex(a,b)); end
assert(id>0,'A cut face is missing its shared edge intersection.');
end

function triangles=fan_local(v)
if numel(v)<3, triangles=zeros(0,3);return;end
v=reshape(v,1,[]);[~,first]=min(v);v=v([first:end,1:first-1]);
triangles=[repmat(v(1),numel(v)-2,1),v(2:end-1)',v(3:end)'];
end

