function tube = tits_tube(m,S,pr,t,lead,old)
% Common physical tube for all legal plans in the committed window.
p=m.p; T=p.T; H=p.Hor; N=size(S.x,1);
assert(H*T<=p.tauMin+1e-12 && H<=min(p.d));
Z=m.point(S);
prev=[old==1,old==2];
tube.state=cell(1,H+1);
tube.mode=tube.state;
tube.edge=cell(1,H);
tube.state{1}=Z;
tube.mode{1}=prev;
tube.guard=true(N,1);
tube.flow=zeros(N,H);
tube.energy=zeros(N,H);
tube.portRadius=zeros(N,4,H);
normW=@(x)sqrt(max(0,sum((x*p.W).*x,2)));
for j=1:H
    B=m.enclose(p,Z,pr,m.grade(t+(j-1)*T,pr),-.015,.015,false);
    [lo,hi]=m.ports(B,pr,lead,j-1,p);
    edge=false(N,2,2);
    edge(:,1,1)=prev(:,1) & Z.thL<125;
    edge(:,1,2)=prev(:,1) & Z.thU>=125;
    edge(:,2,1)=prev(:,2) & Z.thL<=122;
    edge(:,2,2)=prev(:,2) & Z.thU>122;
    tube.edge{j}=edge;
    dest=reshape(any(edge,2),N,2);
    yc=(lo+hi)/2;
    yr=(hi-lo)/2+2e-12;
    tube.portRadius(:,:,j)=yr;
    [B.x,Y]=m.advance(p,Z.x,yc,Z.x(:,3));
    B.rad=[Z.rad(:,1)+T*Z.rad(:,2),Z.rad(:,2)]+yr*abs(p.portMap);
    ry=[Z.rad(:,1),T*(Z.rad(:,2)+p.h*yr(:,3)), ...
        T^2/2*(yr(:,1)+yr(:,3))+p.h*T/2*(yr(:,3)+yr(:,4)),T^2/6*sum(yr,2)];
    E=sum((Y*p.H).*Y,2)+2*sum(abs(Y*p.H).*ry,2)+sum((ry*abs(p.H)).*ry,2);
    supply=inf(N,1);
    for c=1:2
        taps=m.taps(Z.x,p,c*ones(N,1));
        a=yc(:,3:4);
        g=min(p.g(c,2),max(p.g(c,1), ...
            sum((taps*p.W).*a,2)./max(realmin,sum((taps*p.W).*taps,2))));
        s=m.cert.gp*max(0,normW(yc(:,1:2))-normW(yr(:,1:2))).^2 ...
            +m.cert.gw*max(0,normW(a-g.*taps)-normW(yr(:,3:4))).^2;
        ix=dest(:,c);
        supply(ix)=min(supply(ix),s(ix));
    end
    maxRel=max(abs(lo(:,1:2)-hi(:,3:4)),abs(hi(:,1:2)-lo(:,3:4)));
    clear=p.h*Z.vL+Z.x(:,1)-Z.rad(:,1)-T*(abs(Z.x(:,2))+Z.rad(:,2)) ...
        -.5*T^2*max(maxRel,[],2);
    tube.guard=tube.guard & B.ok & clear>=0;
    tube.energy(:,j)=E;
    tube.flow(:,j)=E-supply+1e-10;
    tube.state{j+1}=B;
    tube.mode{j+1}=dest;
    Z=B;
    prev=dest;
end
end
