function out = tits_receipt(m,tube,U,ids)
% Evaluate legal sequences in parallel, with one row for each local account.
p=m.p; [N,H,K]=size(U);
if nargin<4,ids=1:N;end
assert(numel(ids)==N && H==p.Hor);
q=tube.state{1}.x(ids,3);
legal=reshape(all(abs(U)<=p.qmax+1e-10,2) ...
    & all(abs(diff(cat(2,repmat(q,1,1,K),U),1,2))<=p.T*p.rate+1e-10,2),N,K);
out.guard=tube.guard(ids)&legal;
Vlo=zeros(N,K,H+1); Vhi=Vlo;
for j=0:H
    Z=tube.state{j+1};
    x=repmat(Z.x(ids,:),K,1);
    if j>0,x(:,3:2+j)=reshape(permute(U(:,j:-1:1,:),[1 3 2]),N*K,j);end
    rad=repmat(Z.rad(ids,:),K,1);
    vl=inf(N*K,1); vu=-vl;
    for c=1:2
        mask=repmat(tube.mode{j+1}(ids,c),K,1);
        P=m.cert.P(:,:,c);
        center=x*P;
        nominal=sum(center.*x,2);
        linear=2*sum(abs(center(:,1:2)).*rad,2);
        quadratic=sum((rad*abs(P(1:2,1:2))).*rad,2);
        vl(mask)=min(vl(mask),nominal(mask)-linear(mask));
        vu(mask)=max(vu(mask),nominal(mask)+linear(mask)+quadratic(mask));
    end
    Vlo(:,:,j+1)=reshape(max(0,vl),N,K);
    Vhi(:,:,j+1)=reshape(vu,N,K);
end
flow=[zeros(N,1),cumsum(tube.flow(ids,:),2)];
stage=Vhi(:,:,2:end)-Vlo(:,:,1:end-1)+permute(tube.flow(ids,:),[1 3 2]);
stage=stage+1e-8*(1+abs(stage));
sums=cat(3,zeros(N,K),cumsum(stage,3));
out.interval=zeros(N,K,H+1,H+1); out.book=out.interval;
for r=1:H
    for l=r+1:H+1
        raw=Vhi(:,:,l)-Vlo(:,:,r)+(flow(:,l)-flow(:,r));
        raw=raw+1e-8*(1+abs(raw)+abs(Vhi(:,:,l))+abs(Vlo(:,:,r)));
        booked=sums(:,:,l)-sums(:,:,r);
        out.book(:,:,r,l)=booked;
        out.interval(:,:,r,l)=min(raw,booked);
    end
end
[out.B,out.C]=requirements(out.interval);
[out.Bbook,out.Cbook]=requirements(out.book);
end

function [B,C]=requirements(A)
B=max(A(:,:,1,:),[],4);
C=max(A,[],[3 4]);
end
