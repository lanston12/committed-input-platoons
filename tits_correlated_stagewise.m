function [A,modeBound,weights]=tits_correlated_stagewise(m,tube,U,book)
% A sum of single-segment upper bounds with the same incident endpoint error.
% Rows of E0 and E1 map a common six-coordinate box to storage perturbations.
[N,H]=size(U);E0=zeros(6,12);E0(1:2,1:2)=eye(2);
E1=zeros(6,12);E1(1:2,1:2)=[1 0;m.p.T 1];E1(3:6,1:2)=m.p.portMap;
weights=-inf(N,2,2,H);
stages=zeros(N,H);x0=tube.state{1}.x;Pm=m.cert.P;
for j=1:H
    x1=tube.state{j+1}.x;x1(:,3:2+j)=U(:,j:-1:1);
    rho=[tube.state{j}.rad,tube.portRadius(:,:,j)];
    upper=-inf(N,1);
    for c=1:2
        for v=1:2
            mask=tube.mode{j}(:,c)&tube.mode{j+1}(:,v);
            if ~any(mask),continue;end
            p0=Pm(:,:,c);p1=Pm(:,:,v);g0=x0*p0;g1=x1*p1;
            v0=sum(g0.*x0,2);v1=sum(g1.*x1,2);
            g=2*(g1*E1'-g0*E0');Q=E1*p1*E1'-E0*p0*E0';
            val=v1-v0+sum(abs(g).*rho,2)+sum((rho*abs(Q)).*rho,2)+tube.flow(:,j);
            val=val+1e-8*(1+abs(v0)+abs(v1)+abs(val));
            upper(mask)=max(upper(mask),val(mask));
            if nargout>1
                legal=tube.edge{j}(:,c,v);
                weights(legal,c,v,j)=min(val(legal),book(legal,j,j+1));
            end
        end
    end
    stages(:,j)=min(book(:,j,j+1),upper);
    x0=x1;
end
A=zeros(N,H+1,H+1);cum=[zeros(N,1),cumsum(stages,2)];
for l=2:H+1
    for r=1:l-1,A(:,r,l)=min(book(:,r,l),cum(:,l)-cum(:,r));end
end
if nargout>1
    modeBound=tits_mode_path_bounds(tube.mode,weights,A);
end
end
