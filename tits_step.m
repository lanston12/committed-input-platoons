function [S,c,F] = tits_step(m,S,old,pr,t,u,leader)
% Step the original thermal-pneumatic model and evaluate a common exact debit.
p=m.p;
c=old;
c(old==1 & S.th>=125)=2;
c(old==2 & S.th<=122)=1;
q=S.x(:,3);
assert(all(abs(u)<=p.qmax+1e-9 & abs(u-q)<=p.T*p.rate+1e-9),'Illegal issued knot');
[y,~,V]=m.step(p,S,pr,m.grade(t,pr),t,c);
y(pr.first,1:2)=repmat(leader,nnz(pr.first),1);
[xn,Y]=m.advance(p,S.x,y,u);
E=sum((Y*p.H).*Y,2);
pre=sum((y(:,1:2)*p.W).*y(:,1:2),2);
stored=m.stor(m.cert,xn,c)-m.stor(m.cert,S.x,old);
h=m.taps(S.x,p,c);
res=y(:,3:4)-reshape(p.gnom(c),[],1).*h;
Snom=m.cert.gp*pre+m.cert.gw*sum((res*p.W).*res,2);
gl=p.g(c,1);
gu=p.g(c,2);
gain=min(gu,max(gl,sum((h*p.W).*y(:,3:4),2)./max(realmin,sum((h*p.W).*h,2))));
w=y(:,3:4)-gain.*h;
Slo=m.cert.gp*pre+m.cert.gw*sum((w*p.W).*w,2);
wL=y(:,3:4)-gl.*h; wU=y(:,3:4)-gu.*h;
Shi=m.cert.gp*pre+m.cert.gw*max(sum((wL*p.W).*wL,2),sum((wU*p.W).*wU,2));
gap=8+p.h*S.v+S.x(:,1)-p.T*abs(S.x(:,2)) ...
    -.5*p.T^2*max(abs(y(:,1:2)-y(:,3:4)),[],2);
ok=min([S.v,V.v,V.vp],[],2)>=0 & max([S.v,V.v,V.vp],[],2)<=p.vlimit ...
    & min(S.th,V.th)>=32 & max(S.th,V.th)<=300 & gap>=8;
F=struct('energy',E,'flow',E-Snom,'debit',stored+E-Snom,'observed',stored+E-Slo, ...
    'observedLower',stored+E-Shi, ...
    'gap',gap,'ok',ok,'ports',y,'tau',V.tau,'fade',V.f, ...
    'limited',abs(u)>=p.qmax-1e-8 | abs(u-q)>=p.T*p.rate-1e-8);
S.x=xn;
S.v=V.v;
S.th=V.th;
S.P=V.P;
end
